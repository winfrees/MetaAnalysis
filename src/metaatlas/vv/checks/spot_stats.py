"""Checks for E2.6, spatial statistics over Visium spots: VV-VIZ-11.

Run on the catalogue of VV-NBH-13 (the niche tier and tier S3b, whose sections follow the same
donors' planted niche proportions, with S3b's perfect and noisy deconvolution tables imported).
"""
from __future__ import annotations

import inspect
import pathlib

import numpy as np
import pandas as pd

from ..synth import niches as sn
from . import Context, Result
from .nbh_visium import setup


def _dense_moran(x, W):
    z = x - x.mean()
    return len(x) / W.sum() * (z @ W @ z) / (z @ z)


def _planted_covariance():
    """Covariance of two types' shares across the planted niches, weighted by the niches'
    base proportions: positive when the types live in the same niches."""
    names = list(sn.NICHES)
    N = np.array([sn.NICHES[k] for k in names])
    w = np.array([sn.BASE[k] for k in names])
    w = w / w.sum()
    C = N - w @ N
    return pd.DataFrame((C * w[:, None]).T @ C, index=sn.TYPES, columns=sn.TYPES)


def viz11_spot_statistics(ctx: Context) -> Result:
    from ...deconvolution import DeconvolutionStore
    from ...experiments.run import Experiments
    from ...experiments.spec import ExperimentSpec
    from ...expression import ExpressionStore
    from ...gui import plotspec
    from ...objects import ObjectStore
    from ...service import ENDPOINTS, contract
    from ...service.local import LocalService
    from ...stats import spatial as hard
    from ...stats import spot_spatial as ss
    res = Result()
    lim = ctx.limits
    folder, cat, niche_ds, vis = setup(ctx)
    es, objs, dst = ExpressionStore.of(cat), ObjectStore.of(cat), DeconvolutionStore.of(cat)
    rng = np.random.default_rng([ctx.spec.seed, 11])
    radius = 150.0

    # 1. Moran's I equals an independent dense calculation, for every gene of every section
    worst, genes_n = 0.0, 0
    first = None
    for d in vis:
        o = objs.read(d)
        xy = o[["centroid_x_um", "centroid_y_um"]].to_numpy(float)
        W = ss.weights(xy, radius).toarray()
        feats = es.features(d)
        X = ss.normalise(es.matrix(d)[:, np.flatnonzero((feats["type"] == "Gene Expression").to_numpy())])
        got = ss.dataset_moran(es, objs, d, None, radius).set_index("gene")["I"]
        for j, g in enumerate(feats.loc[feats["type"] == "Gene Expression", "name"]):
            if X[:, j].std() == 0:
                continue
            ref = _dense_moran(X[:, j], W)
            worst = max(worst, abs(ref - got[g]) / max(1e-12, abs(ref)))
            genes_n += 1
        if first is None:
            first = (d, xy, X)
    res.add("Moran's I equals an independent dense calculation (every gene, every section)",
            worst <= 1e-10, f"{genes_n} gene × section values; worst relative error {worst:.1e}", "≤ 1e-10")

    # 2. The analytic moments match a permutation null; z is calibrated where genes are placed at random
    d, xy, X = first
    Ws = ss.weights(xy, radius)
    Wd = Ws.toarray()
    cols = [j for j in range(X.shape[1]) if X[:, j].std() > 0][:20]
    rel = []
    for j in cols:
        perm = np.array([_dense_moran(X[rng.permutation(len(X)), j], Wd) for _ in range(lim["viz11_perms"])])
        a = ss.morans_i(X[:, j], Ws).iloc[0]
        rel.append(abs(perm.std(ddof=1) - a["sd"]) / a["sd"])
    res.add("the analytic variance (randomisation) matches a permutation null",
            max(rel) <= lim["viz11_sd_rel"], f"{len(cols)} genes of {d}, {lim['viz11_perms']} permutations each; "
            f"largest relative difference in sd {max(rel):.3f}", f"≤ {lim['viz11_sd_rel']}")
    zs = []
    pool = [(dd, objs.read(dd)) for dd in vis]
    while len(zs) < lim["viz11_null"]:
        dd, o = pool[len(zs) % len(pool)]
        W = ss.weights(o[["centroid_x_um", "centroid_y_um"]].to_numpy(float), radius)
        zs.append(float(ss.morans_i(rng.permutation(rng.lognormal(0, 1, W.shape[0])), W)["z"].iloc[0]))
    rate = float(np.mean(np.abs(zs) > 1.96))
    lo, hi = lim["viz11_band"]
    res.add("Moran's z is calibrated for genes placed at random (rejections at 5 %)", lo <= rate <= hi,
            f"{rate:.3f} of {len(zs)} (z sd {np.std(zs):.2f})", f"{lo}–{hi}")

    # 3. Soft enrichment is the hard statistic when every spot is one type, and calibrated
    P = dst.proportions(d, "synthetic@perfect")
    o = objs.read(d)
    pos = pd.Series(np.arange(len(o)), index=o["spots: barcode"].astype(str))
    P = P[P["barcode"].astype(str).isin(pos.index)]
    types = [c for c in P.columns if c != "barcode"]
    lab = np.array(types)[P[types].to_numpy().argmax(1)]
    pxy = o[["centroid_x_um", "centroid_y_um"]].to_numpy(float)[pos[P["barcode"].astype(str)].to_numpy()]
    one_hot = (lab[:, None] == np.array(types)[None, :]).astype(float)
    soft = ss.enrichment(one_hot, ss.weights(pxy, radius), types, 20, rng).set_index(["from", "to"])["observed"]
    diffs = []
    for a in types:
        for b in types:
            h = hard.enrichment(pxy, lab, a, b, radius, 20, rng)["observed"]
            if np.isfinite(h):
                diffs.append(abs(h - soft[(a, b)]))
    res.add("with one type per spot, soft enrichment is the hard statistic of stats.spatial",
            max(diffs) <= 1e-12, f"{len(diffs)} pairs; largest difference {max(diffs):.1e}", "≤ 1e-12")
    Pv = P[types].to_numpy(float)
    W = ss.weights(pxy, radius)
    nz = []
    for _ in range(lim["viz11_null_enrich"]):
        e = ss.enrichment(Pv[rng.permutation(len(Pv))], W, types, 100, rng)
        nz += list(e["z"].dropna())
    rate_e = float(np.mean(np.abs(nz) > 1.96))
    res.add("enrichment z is calibrated where mixtures are placed at random (rejections at 5 %)",
            lo <= rate_e <= hi, f"{rate_e:.3f} of {len(nz)} pair z-scores", f"{lo}–{hi}")

    # 4. Validation: types sharing planted niches are enriched, types in different ones depleted
    cov = _planted_covariance()
    zt = []
    for dd in vis:
        e = ss.dataset_enrichment(dst, objs, dd, "synthetic@noisy", radius, 200, int(rng.integers(1 << 30)))
        zt.append(e.assign(dataset=dd))
    zt = pd.concat(zt, ignore_index=True)
    off = zt[zt["from"] != zt["to"]].groupby(["from", "to"])["z"].mean()
    c = np.array([cov.loc[a, b] for a, b in off.index])
    strong = np.abs(c) >= lim["viz11_cov"] * np.abs(c).max()
    agree = float(np.mean(np.sign(off.to_numpy()[strong]) == np.sign(c[strong])))
    res.tables["viz11_enrichment"] = off.rename("mean_z").reset_index().assign(planted_cov=c)
    res.add("with the noisy table, the mean enrichment between two types has the sign of their planted "
            "co-location", agree >= lim["viz11_sign"],
            f"{int(strong.sum())} pairs with clear planted co-location or separation; {agree:.0%} agree "
            f"(Podocyte → Endothelial mean z {off.get(('Podocyte', 'Endothelial'), np.nan):+.1f})",
            f"≥ {lim['viz11_sign']:.0%}")

    # 5. Both as experiment outcomes: per-dataset values aggregate to the unit values, and are tested
    spec = ExperimentSpec(name="vv-e2-spotstats", release="r1", source={"objects": "ingested"},
                          select={"cohorts": ["REF", "AKI", "CKD"], "modality": ["visium"], "datasets": vis},
                          design={"outcomes": [
                              {"spatial": {"from": "Podocyte", "to": "Endothelial", "radius_um": radius,
                                           "source": "spots", "result": "synthetic@perfect"}},
                              {"autocorrelation": {"genes": ["HAVCR1", "LRP2"], "radius_um": radius}}],
                              "contrasts": [["AKI", "REF"]]}, seed=ctx.spec.seed)
    ex = Experiments(cat)
    rec = ex.run(ex.plan(spec))
    f = pathlib.Path(rec["folder"])
    r = pd.read_csv(f / "stats" / "results.csv")
    res.tables["viz11_experiment"] = r
    da = pd.read_csv(f / "base" / "dataset_autocorrelation.csv")
    ua = pd.read_csv(f / "base" / "autocorrelation.csv").set_index(["unit", "gene"])["I"]
    indep = (da.dropna(subset=["I"]).assign(w=lambda t: t["I"] * t["n"]).groupby(["unit", "gene"])
             .apply(lambda t: t["w"].sum() / t["n"].sum(), include_groups=False))
    agg_err = float((indep - ua.reindex(indep.index)).abs().max())
    us = pd.read_csv(f / "base" / "spatial.csv")
    kinds = r.groupby("kind").size().to_dict()
    tested = r["p"].notna().all() and kinds.get("spatial", 0) == 1 and kinds.get("autocorrelation", 0) == 2
    res.add("spot enrichment and Moran's I run as experiment outcomes: unit values are the spot-weighted "
            "means of the datasets', and each is tested", tested and agg_err <= 1e-12 and len(us) > 0,
            f"{kinds}; {len(us)} units with enrichment; aggregation error {agg_err:.1e}",
            "1 spatial + 2 autocorrelation tests; ≤ 1e-12")
    hv = r[(r["kind"] == "autocorrelation") & (r["gene"] == "HAVCR1")].iloc[0]
    res.notes.append(f"HAVCR1 (planted ×3 in PT of the injury niche, AKI only): AKI − REF in mean Moran's I "
                     f"{hv['estimate']:+.3f} (p = {hv['p']:.2g}; {int(hv['n_AKI'])} AKI, {int(hv['n_REF'])} REF "
                     "donors); not a criterion, the truth's donors give it no power")

    # 5b. Validation: a type's marker gene is autocorrelated wherever the type's true share is patterned
    from ..synth import omics
    hits, n_sec, rows = 0, 0, []
    for dd in vis:
        t = pd.read_csv(folder / "truth" / "visium" / f"{dd}.spots.csv")
        t = t[(t["in_tissue"] == 1)].set_index("barcode")
        o = objs.read(dd)
        bc = o["spots: barcode"].astype(str).to_numpy()
        W = ss.weights(o[["centroid_x_um", "centroid_y_um"]].to_numpy(float), radius)
        cells = t.loc[bc, "cells"].to_numpy(float)
        for gene, typ in omics.GENES.items():
            if not isinstance(typ, str):
                continue
            share = np.divide(t.loc[bc, f"n:{typ}"].to_numpy(float), cells, out=np.zeros(len(bc)), where=cells > 0)
            zt = float(ss.morans_i(share, W)["z"].iloc[0])
            if not np.isfinite(zt) or zt < lim["viz11_truth_z"]:
                continue
            m = ss.dataset_moran(es, objs, dd, [gene], radius).iloc[0]
            n_sec += 1
            hits += bool(m["z"] >= 1.96)
            rows.append({"dataset": dd, "gene": gene, "type": typ, "truth_z": zt, "gene_z": m["z"], "gene_I": m["I"]})
    res.tables["viz11_markers"] = pd.DataFrame(rows)
    share_hit = hits / n_sec if n_sec else 0.0
    mean_z = float(np.mean([r["gene_z"] for r in rows])) if rows else float("nan")
    res.add("where a type's true share is spatially patterned, its marker gene's Moran z is shifted from the null "
            "(null: mean 0, 5 % significant)",
            n_sec > 0 and mean_z >= lim["viz11_marker_z"] and share_hit >= lim["viz11_marker"],
            f"{n_sec} section × marker pairs with truth z ≥ {lim['viz11_truth_z']}: mean z {mean_z:.2f}, "
            f"{share_hit:.0%} with z ≥ 1.96", f"mean ≥ {lim['viz11_marker_z']}; ≥ {lim['viz11_marker']:.0%}")

    # 6. The web path: endpoint, contract cases, valid specifications, the web note
    svc = LocalService(cat)
    out = svc.dataset_spatial_stats(d, result="synthetic@noisy", permutations=50)
    probs = [p for s in out["specs"].values() for p in plotspec.problems(s)]
    note = (pathlib.Path(__file__).resolve().parents[2] / "gui" / "web" / "datasets.md").read_text(encoding="utf-8")
    ok = ("dataset_spatial_stats" in ENDPOINTS and '("dataset_spatial_stats"' in inspect.getsource(contract.cases)
          and f"`{ENDPOINTS['dataset_spatial_stats'].path}`" in note)
    sel = {k: (s.get("usermeta") or {}).get("select", {}).get("field") for k, s in out["specs"].items()}
    res.add("the views keep their web path: a declared endpoint with contract cases, valid specifications "
            "with drill-down, listed in the web note", ok and not probs and sel == {"moran": "gene", "enrichment": "pair"},
            f"{len(out['specs'])} specs; select {sel}" + (f"; {probs[:2]}" if probs else ""), "all")
    res.metrics.update(sections=len(vis), genes=genes_n)
    return res


CHECKS = {f.__name__: f for f in (viz11_spot_statistics,)}
