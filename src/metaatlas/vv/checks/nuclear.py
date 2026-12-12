"""VV-VIZ-10: snRNA-seq against scRNA-seq deconvolution references (E2.10).

Tier S3b written with `visium.NUCLEAR`: its matched scRNA-seq sets (whole-cell RNA, as the
spots hold) and matched snRNA-seq sets whose cells hold only a known, per-type share of their
RNA. A reference is built from each, every Visium section is deconvolved against both with the
built-in nnls, and the results are compared with the spots' true compositions.

**What the bias should be.** NNLS explains a spot's counts with signatures; a type's snRNA-seq
signature is its whole-cell one × its nuclear share f (after the reference's per-dataset library
scaling, × a constant). So its estimated cells are the true ones / f, and the snRNA-seq
proportions are the true ones / f, renormalised per spot. That expectation is computed from the
truth, spot by spot, and compared with what the snRNA-seq reference gives.
"""
from __future__ import annotations

import json
import shutil

import numpy as np
import pandas as pd

from ...objects import ObjectStore
from ..synth import visium as sv
from . import Context, Result


def setup(ctx: Context):
    if "e2n" in ctx.memo:
        return ctx.memo["e2n"]
    from ...expression import ExpressionStore
    from ...references import ReferenceRegistry, ReferenceSpec
    from ..synth.omics import HIERARCHY, MAPPINGS
    folder = ctx.scratch("e2n-truth")
    shutil.copytree(ctx.truth, folder, dirs_exist_ok=True)
    sv.add(folder, nuclear=sv.NUCLEAR)
    cat = ctx.new_catalog("e2n")
    rep = cat.import_manifest(folder / "manifest")
    if not rep.ok:
        raise RuntimeError("the manifest with the matched references does not import: "
                           + "; ".join(map(str, rep.errors))[:500])
    cat.freeze("synthetic-kidney", "r1")
    recs = cat.records("dataset")
    vis = sorted(d["id"] for d in recs if d["modality"] == "visium")
    sc = sorted(d["id"] for d in recs if d["modality"] == "scrnaseq")
    sn = sorted(json.loads((folder / "truth" / "visium_nuclear.json").read_text(encoding="utf-8"))["datasets"])
    res = ObjectStore.of(cat).ingest(cat, vis + sc + sn)
    if any(r.status == "failed" for r in res):
        raise RuntimeError("datasets failed to ingest: " + "; ".join(r.message for r in res
                                                                   if r.status == "failed")[:500])
    reg = ReferenceRegistry.of(cat)
    hier = {"nodes": HIERARCHY, "mappings": list(MAPPINGS)}
    refs = {kind: reg.build(cat, ReferenceSpec(name=f"vv-{kind}", release="r1", hierarchy=hier,
                                               select={"modality": [mod], "datasets": ds}))
            for kind, mod, ds in (("sc", "scrnaseq", sc), ("sn", "snrnaseq", sn))}
    ctx.memo["e2n"] = (folder, cat, vis, sc, sn, reg, refs, ExpressionStore.of(cat))
    return ctx.memo["e2n"]


def _counts(es, sig, d):
    f = es.features(d)
    gene = (f["type"] == "Gene Expression").to_numpy() if "type" in f.columns else np.ones(len(f), bool)
    names = f["name"].to_numpy()[gene]
    m = es.matrix(d).tocsc()[:, np.flatnonzero(gene)]
    idx = {g: i for i, g in enumerate(names)}
    shared = [g for g in sig.index if g in idx]
    return m[:, [idx[g] for g in shared]].tocsr(), shared


def viz10_nuclear(ctx: Context) -> Result:
    from ...deconvolution import reference_agreement
    from ...pipelines.deconvolve import nnls
    from ..synth.omics import TYPES
    res = Result()
    lim = ctx.limits
    folder, cat, vis, sc, sn, reg, refs, es = setup(ctx)
    f = np.array([sv.NUCLEAR[t] for t in TYPES])
    rec_sc, rec_sn = refs["sc"], refs["sn"]
    res.add("both references cover the same leaf types, from their own datasets only",
            sorted(rec_sc["types"]) == sorted(rec_sn["types"]) == sorted(TYPES)
            and sorted(x["dataset"] for x in rec_sc["datasets"]) == sc
            and sorted(x["dataset"] for x in rec_sn["datasets"]) == sn,
            f"scRNA-seq {rec_sc['ref']} ({len(rec_sc['datasets'])} datasets), snRNA-seq {rec_sn['ref']} "
            f"({len(rec_sn['datasets'])} datasets); types {sorted(rec_sn['types'])}")
    sigs = {k: reg.signatures(r["ref"]).reindex(columns=TYPES) for k, r in refs.items()}
    ostore = ObjectStore.of(cat)
    # per section: its spots with cells pooled (one NNLS on the summed counts: the bias is the
    # reference's, measured where sampling noise is small), and per spot
    P, Q = [], {"sc": [], "sn": []}
    sp_true, sp = [], {"sc": [], "sn": []}
    for d in vis:
        t = pd.read_csv(folder / "truth" / "visium" / f"{d}.spots.csv")
        t = t[(t["in_tissue"] == 1) & (t["cells"] > 0)].set_index("barcode")
        bc = pd.Series(np.arange(len(ostore.read(d))), index=ostore.read(d)["spots: barcode"].astype(str).to_numpy())
        rows = bc.reindex(t.index.astype(str)).to_numpy()
        ok = ~pd.isna(rows)
        n = t.loc[ok, [f"n:{x}" for x in TYPES]].to_numpy(float)
        P.append(n.sum(0) / n.sum())
        sp_true.append(n / n.sum(1, keepdims=True))
        for k, sig in sigs.items():
            m, shared = _counts(es, sig, d)
            m = m[rows[ok].astype(int)]
            pooled = np.asarray(m.sum(0)).ravel()[None]
            Q[k].append(nnls(pooled, sig.loc[shared]).to_numpy()[0])
            sp[k].append(nnls(m, sig.loc[shared]).to_numpy())
    P = np.array(P)
    Qsc, Qsn = np.array(Q["sc"]), np.array(Q["sn"])
    E = P / f
    E /= E.sum(1, keepdims=True)
    bias_sc, bias_sn, bias_exp = (Qsc - P).mean(0), (Qsn - P).mean(0), (E - P).mean(0)
    se_sc = (Qsc - P).std(0, ddof=1) / np.sqrt(len(P))
    fmt = lambda v: ", ".join(f"{t} {x:+.3f}" for t, x in zip(TYPES, v, strict=True))  # noqa: E731
    pt = TYPES.index("PT")
    dev = np.abs(bias_sn - bias_exp)
    res.add(f"the snRNA-seq reference shows the planted bias: each type's mean error over the sections is the "
            f"one expected from its nuclear share (within {lim['viz10_bias']:.2f}), and PT (share "
            f"{sv.NUCLEAR['PT']}) is over-estimated by ≥ {lim['viz10_min_bias']:.2f}",
            dev.max() <= lim["viz10_bias"] and bias_sn[pt] >= lim["viz10_min_bias"],
            f"measured {fmt(bias_sn)}; expected {fmt(bias_exp)}; max |Δ| {dev.max():.3f} ({len(P)} sections)")
    ok_sc = bool(np.all(np.abs(bias_sc) <= np.maximum(3 * se_sc, lim["viz10_sc"])))
    res.add(f"the scRNA-seq reference removes it: each type's mean error within sampling error "
            f"(3 SE, or {lim['viz10_sc']:.2f})", ok_sc, f"{fmt(bias_sc)} (SE up to {se_sc.max():.3f})")
    frame = lambda Z: pd.DataFrame(Z, columns=TYPES).assign(barcode=vis)  # noqa: E731
    ag = reference_agreement(frame(Qsc), frame(Qsn), labels=("sc", "sn")).set_index("type").reindex(TYPES)
    want = f / np.exp(np.log(f).mean())
    rel = np.abs(ag["relative_share"].to_numpy() / want - 1)
    res.add(f"the two-reference comparison recovers each type's relative nuclear share (within "
            f"{lim['viz10_share']:.0%})", rel.max() <= lim["viz10_share"],
            "; ".join(f"{t} {g:.2f} (planted {w:.2f})" for t, g, w in
                      zip(TYPES, ag["relative_share"], want, strict=True)))
    T = np.vstack(sp_true)
    tv = {k: float(np.abs(np.vstack(v) - T).sum(1).mean() / 2) for k, v in sp.items()}
    pt_sp = {k: float((np.vstack(v) - T)[:, pt].mean()) for k, v in sp.items()}
    res.add("per spot, the snRNA-seq reference over-estimates PT more than the scRNA-seq one, by at least half "
            "the expected amount", pt_sp["sn"] - pt_sp["sc"] >= 0.5 * bias_exp[pt],
            f"PT mean error per spot: scRNA-seq {pt_sp['sc']:+.3f}, snRNA-seq {pt_sp['sn']:+.3f}; "
            f"total-variation distance {tv['sc']:.3f} and {tv['sn']:.3f} ({len(T)} spots; per spot, sampling "
            f"noise dominates)")
    res.metrics.update(sections=len(P), spots=len(T), pt_bias_sn=round(float(bias_sn[pt]), 4),
                       max_bias_sc=round(float(np.abs(bias_sc).max()), 4), share_error=round(float(rel.max()), 4),
                       tv_sc=round(tv["sc"], 4), tv_sn=round(tv["sn"], 4))
    return res


CHECKS = {"viz10_nuclear": viz10_nuclear}
