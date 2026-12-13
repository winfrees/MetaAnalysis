"""Checks for extension E2, deconvolution references and pipelines: VV-VIZ-08 (the reference
builder, E2.10) and VV-VIZ-09 (deconvolution as a pipeline step, E2.5).

They use tier S3b: its Visium sections, and the matched scRNA-seq datasets it writes for the
first donors (sub-type labels as the omics tier, with some immune cells labelled only
"Immune"). The reference is checked against an independent reading of the `.h5ad` files;
the pipeline against the generator's truth, and against a stand-in method that records what
it was given.
"""
from __future__ import annotations

import gzip
import hashlib
import json
import sys
import textwrap
from pathlib import Path

import numpy as np
import pandas as pd

from ...objects import ObjectStore
from ..synth import visium as sv
from . import Context, Result
from .visium import setup as visium_setup

REF = "vv-sc"


def _spec(**kw):
    from ...references import ReferenceSpec
    from ..synth.omics import HIERARCHY, MAPPINGS
    return ReferenceSpec(name=kw.pop("name", REF), release="r1", select=kw.pop("select", {"modality": ["scrnaseq"]}),
                         hierarchy={"nodes": HIERARCHY, "mappings": list(MAPPINGS)}, **kw)


def setup(ctx: Context):
    """S3b with its reference datasets ingested, and the reference built (min_cells 50)."""
    if "e2d" in ctx.memo:
        return ctx.memo["e2d"]
    from ...references import ReferenceRegistry
    folder, cat, ds, svc = visium_setup(ctx)
    refs = sorted(d["id"] for d in cat.records("dataset") if d["modality"] == "scrnaseq")
    if not refs:
        raise RuntimeError("tier S3b wrote no reference datasets (is anndata installed?)")
    res = ObjectStore.of(cat).ingest(cat, refs)
    if any(r.status == "failed" for r in res):
        raise RuntimeError("reference datasets failed to ingest: " + "; ".join(r.message for r in res
                                                                               if r.status == "failed")[:500])
    reg = ReferenceRegistry.of(cat)
    rec = reg.build(cat, _spec())
    ctx.memo["e2d"] = (folder, cat, ds, refs, reg, rec)
    return ctx.memo["e2d"]


def _independent(folder, refs):
    """Per type: cells and the signature, from the .h5ad files with numpy (no metaatlas code)."""
    import anndata

    from ..synth.omics import SUBTYPES
    sub = {lab: t for t, subs in SUBTYPES.items() for lab, _ in subs}
    Xs, unresolved, genes = [], 0, None
    for d in refs:
        a = anndata.read_h5ad(folder / "manifest" / "data" / f"{d}.h5ad")
        X = a.X.toarray() if hasattr(a.X, "toarray") else np.asarray(a.X)
        lab = a.obs["cell_type"].astype(str).to_numpy()
        typed = np.array([x in sub for x in lab])
        unresolved += int((lab == "Immune").sum())
        if genes is None:
            genes = list(a.var_names)
        X = X[:, [list(a.var_names).index(g) for g in genes]]
        lib = X.sum(1)
        Xs.append((X, lib, typed, np.array([sub.get(x, "") for x in lab])))
    all_lib = np.concatenate([lib[typed] for X, lib, typed, _ in Xs])
    target = float(np.median(all_lib[all_lib > 0]))
    rows, labs = [], []
    for X, lib, typed, t in Xs:
        med = float(np.median(lib[typed]))
        rows.append(X[typed] * (target / med))
        labs.append(t[typed])
    X = np.vstack(rows)
    lab = np.concatenate(labs)
    sig = pd.DataFrame({t: X[lab == t].mean(0) for t in sorted(set(lab))}, index=genes)
    cells = pd.Series({t: int((lab == t).sum()) for t in sorted(set(lab))})
    return sig, cells, unresolved, X, lab


def _sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def viz08_reference(ctx: Context) -> Result:
    import scipy.io

    from ..synth.omics import TYPES
    res = Result()
    folder, cat, ds, refs, reg, rec = setup(ctx)
    sig_i, cells_i, unres_i, X_i, lab_i = _independent(folder, refs)
    got_cells = pd.Series({t: v["cells"] for t, v in rec["types"].items()})
    same_types = sorted(got_cells.index) == sorted(TYPES)
    same_cells = same_types and got_cells.reindex(cells_i.index).equals(cells_i)
    res.add("the types are the hierarchy's leaves, with every resolved cell, and unresolved cells are counted",
            same_types and same_cells and rec["unresolved_cells"] == unres_i and rec["unmapped_cells"] == 0,
            f"{len(got_cells)} types; cells equal: {same_cells}; unresolved {rec['unresolved_cells']} "
            f"(independent {unres_i}); {len(rec['datasets'])} datasets", "the 6 types; equal; equal")
    sig = reg.signatures(rec["ref"])
    sig = sig.reindex(index=sig_i.index, columns=sig_i.columns)
    rel = float(np.max(np.abs(sig.to_numpy() - sig_i.to_numpy()) / (sig_i.to_numpy().max(0) + 1e-12)))
    res.add("signatures equal an independent computation (per-dataset library scaling, then type means)",
            rel <= 1e-5, f"{sig.shape[0]} genes × {sig.shape[1]} types; max relative |Δ| {rel:.1e}", "≤ 1e-5")
    # the cells files: MEX and h5ad hold the same counts, labelled as obs.csv
    ref_dir = reg.folder(rec["ref"])
    mex = scipy.io.mmread(gzip.open(ref_dir / "cells" / "matrix.mtx.gz")).tocsc()
    obs = pd.read_csv(ref_dir / "cells" / "obs.csv")
    ok_files = mex.shape == (rec["genes"], len(obs)) and obs["type"].value_counts().to_dict() == {
        t: v["kept"] for t, v in rec["types"].items()}
    try:
        import anndata
        a = anndata.read_h5ad(ref_dir / "cells.h5ad")
        ok_files = ok_files and list(a.obs_names) == list(obs["cell"]) and abs(
            mex.T - a.X).max() == 0
    except ImportError:
        pass
    res.add("the cells files (MEX for R, h5ad for Python) hold the same cells, counts and labels", ok_files,
            f"{mex.shape[1]} cells × {mex.shape[0]} genes", "equal")
    # coarsening: T cell below min_cells merges Macrophage and T cell into Immune, with the unresolved cells
    n_t = int(cells_i["T cell"])
    rec_c = reg.build(cat, _spec(min_cells=n_t + 1))
    tc = {t: v["cells"] for t, v in rec_c["types"].items()}
    want_imm = int(cells_i["Macrophage"] + cells_i["T cell"]) + unres_i
    merged = sorted(m["type"] for m in rec_c["merges"])
    ok_c = (sorted(tc) == sorted(set(TYPES) - {"Macrophage", "T cell"} | {"Immune"}) and tc["Immune"] == want_imm
            and rec_c["unresolved_cells"] == 0 and merged == ["Macrophage", "T cell"]
            and all("< " in m["reason"] for m in rec_c["merges"]) and not rec_c["missing_leaves"])
    res.add("a type below min_cells is merged with its siblings into the parent, which takes the unresolved cells",
            ok_c, f"types {sorted(tc)}; Immune {tc.get('Immune')} (expected {want_imm}); merges {merged}; "
                  f"unresolved {rec_c['unresolved_cells']}", "Immune replaces both; every leaf covered")
    rec_d = reg.build(cat, _spec(min_donors=len(refs) + 1))
    ok_d = list(rec_d["types"]) == ["Cell"] and all("donors <" in m["reason"] for m in rec_d["merges"])
    res.add("min_donors coarsens likewise, up to the root at most", ok_d, f"types {list(rec_d['types'])}",
            "the root only")
    # versions: same content -> the same version; earlier versions are never rewritten
    before = {r["ref"]: _sha(reg.folder(r["ref"]) / "signatures.parquet") for r in reg.list()}
    again = reg.build(cat, _spec())
    after = {r["ref"]: _sha(reg.folder(r["ref"]) / "signatures.parquet") for r in reg.list()}
    versions = [r["version"] for r in reg.list() if r["name"] == REF]
    ok_v = again["reused"] and again["ref"] == rec["ref"] and before == after and versions == [1, 2, 3]
    res.add("a rebuild of the same content returns its version; other content gets the next; none is rewritten",
            ok_v, f"rebuild: {again['ref']} (reused {again['reused']}); versions {versions}", "reused; unchanged")
    from ...references import ReferenceError
    try:
        reg.build(cat, _spec(name="vv-empty", select={"modality": ["xenium"]}))
        refused = ""
    except ReferenceError as e:
        refused = str(e)
    res.add("a selection without single-cell data is refused", bool(refused), refused or "built", "refused")
    res.metrics.update(datasets=len(refs), cells=int(rec["cells"]), genes=int(rec["genes"]),
                       unresolved=int(rec["unresolved_cells"]))
    return res


# ---- VV-VIZ-09 ------------------------------------------------------------------------------

FAKE = textwrap.dedent('''
    """A stand-in deconvolution method for VV-VIZ-09: it records what it was given and returns
    the truth (whose path is in its settings), or fails as told."""
    import gzip, json, sys
    from pathlib import Path
    import numpy as np, pandas as pd, scipy.io
    inp, out, ref = map(Path, sys.argv[1:4])
    job = json.loads((inp / "job.json").read_text())
    s = job["settings"]
    if s.get("fail"):
        print("planted failure", file=sys.stderr)
        sys.exit(3)
    m = scipy.io.mmread(gzip.open(inp / "spots" / "matrix.mtx.gz")).tocsc()
    genes = (inp / "spots" / "genes.tsv").read_text().split()
    bcs = (inp / "spots" / "barcodes.tsv").read_text().split()
    pos = pd.read_csv(inp / "spots" / "positions.csv")
    seen = {"genes": genes, "barcodes": bcs, "per_barcode": dict(zip(bcs, np.asarray(m.sum(0)).ravel().tolist())),
            "positions": pos.set_index("barcode")[["x_um", "y_um"]].to_dict("index"),
            "reference_folder": str(ref), "has_signatures": (ref / "signatures.parquet").exists()}
    (out / "seen.json").write_text(json.dumps(seen))
    t = pd.read_csv(Path(s["truth"]) / (job["dataset"] + ".spots.csv")).set_index("barcode").loc[bcs]
    n = t[[c for c in t.columns if c.startswith("n:")]]
    n.columns = [c[2:] for c in n.columns]
    if s.get("unknown_barcode"):
        n.index = ["NOT-A-SPOT"] + list(n.index[1:])
    n.index.name = "barcode"
    n.to_csv(out / ("abundances.csv" if s.get("abundances") else "proportions.csv"))
''')


def _pipeline(cat, name, step, version=1):
    from ...pipelines.spec import PipelineSpec
    spec = PipelineSpec.model_validate({"metaatlas_pipeline_version": 1, "name": name, "version": version,
                                        "adapter": "deconvolution", "requires": {"modality": ["visium"]},
                                        "steps": [step]})
    cat.register_pipeline(spec)
    return f"{name}@{version}"


def viz09_pipeline(ctx: Context) -> Result:
    from ...catalog.manifest import uri_to_path
    from ...deconvolution import DeconvolutionStore
    from ...engine import Engine
    from ...io.visium import Outs
    from ..synth.omics import TYPES
    res = Result()
    folder, cat, ds, refs, reg, rec = setup(ctx)
    st, eng = DeconvolutionStore.of(cat), Engine(cat)
    truth = {}
    for d in ds:
        t = pd.read_csv(folder / "truth" / "visium" / f"{d}.spots.csv")
        truth[d] = t[t["in_tissue"] == 1].set_index("barcode")
    # 1. nnls, built in, through the engine on every Visium dataset
    ref_nnls = _pipeline(cat, "vv-nnls", {"method": "nnls", "reference": rec["ref"]})
    plan = eng.plan(ref_nnls)
    run = eng.run(plan)
    stored = [st.meta(d, f"nnls@{rec['ref']}") for d in ds]
    ok_run = (len(plan.tasks) == len(ds) and run["summary"]["ok"] == len(ds)
              and all(m and m["pipeline"] == ref_nnls and m["step_key"] for m in stored))
    res.add("a deconvolution pipeline runs on every Visium dataset, and stores each result with its provenance",
            ok_run, f"{run['summary']['ok']} of {len(plan.tasks)} ok ({len(plan.excluded)} datasets not Visium); "
                    f"stored with pipeline and step key: {sum(bool(m and m.get('step_key')) for m in stored)}",
            "all")
    run2 = eng.run(eng.plan(ref_nnls))
    cached = all(s["status"] == "cached" for r in run2["results"] for s in r["steps"])
    unchanged = all(st.meta(d, f"nnls@{rec['ref']}")["imported"] == m["imported"] for d, m in zip(ds, stored,
                                                                                                      strict=True))
    res.add("a rerun is taken from the cache, and the stored results are not rewritten", cached and unchanged,
            f"cached: {cached}; unchanged: {unchanged}", "both")
    # accuracy of nnls against the truth (spots with cells)
    tv, tv_uniform, mean_err = [], [], []
    for d in ds:
        t = truth[d][truth[d]["cells"] > 0]
        p = t[[f"n:{x}" for x in TYPES]].to_numpy(float)
        p /= p.sum(1, keepdims=True)
        g = st.proportions(d, f"nnls@{rec['ref']}").set_index("barcode").reindex(index=t.index, columns=TYPES)
        g = g.fillna(0).to_numpy()
        tv.append(float(np.abs(g - p).sum(1).mean() / 2))
        tv_uniform.append(float(np.abs(1 / len(TYPES) - p).sum(1).mean() / 2))
        mean_err.append(float(np.abs(g.mean(0) - p.mean(0)).max()))
    res.add("nnls recovers the spots' compositions far better than no information",
            max(tv) <= 0.35 and np.mean(tv) <= 0.5 * np.mean(tv_uniform),
            f"mean total-variation distance per spot {np.mean(tv):.3f} (worst dataset {max(tv):.3f}); "
            f"equal proportions {np.mean(tv_uniform):.3f}", "worst ≤ 0.35; mean ≤ half of equal proportions")
    res.add("nnls recovers each section's mean composition", max(mean_err) <= 0.15,
            f"max |Δ| of a type's section mean {max(mean_err):.3f}", "≤ 0.15")
    # 2. the external-command contract, with a stand-in method
    fake = ctx.scratch("viz09") / "fake_method.py"
    fake.write_text(FAKE, encoding="utf-8")
    cmd = [sys.executable, str(fake), "{input}", "{output}", "{reference}"]
    tr = str(folder / "truth" / "visium")
    ref_ext = _pipeline(cat, "vv-external", {"method": "rctd", "result": "standin", "reference": rec["ref"],
                                             "command": cmd, "settings": {"truth": tr}})
    run = eng.run(eng.plan(ref_ext))
    seen_ok, max_d, gene_ok, pos_ok = True, 0.0, True, True
    sig_genes = set(reg.signatures(rec["ref"]).index)
    vfiles = {f["dataset"]: f for f in cat.records("file") if f.get("format") == "visium"}
    for r in run["results"]:
        d = r["dataset"]
        seen = json.loads((eng.cache.path(r["steps"][-1]["key"]) / "output" / "seen.json").read_text())
        if d in vfiles:            # the counts given = the counts of the h5 matrix, over the shared genes
            m, feats, bcs = Outs.open(uri_to_path(vfiles[d]["uri"])).matrix()
            col = [i for i, g in enumerate(feats["name"]) if g in set(seen["genes"])]
            idx = pd.Series(np.arange(len(bcs)), index=bcs)
            tot = np.asarray(m.tocsr()[idx.loc[seen["barcodes"]].to_numpy()][:, col].sum(1)).ravel()
            seen_ok &= bool(np.allclose(tot, [seen["per_barcode"][b] for b in seen["barcodes"]]))
        gene_ok &= set(seen["genes"]) <= sig_genes and seen["has_signatures"]
        seen_ok &= sorted(seen["barcodes"]) == sorted(truth[d].index)
        pp = pd.DataFrame(seen["positions"]).T.loc[truth[d].index]
        pos_ok &= float(np.max(np.hypot(pp["x_um"] - sv.OFFSET_UM - truth[d]["x_um"],      # image frame: the
                                        pp["y_um"] - sv.OFFSET_UM - truth[d]["y_um"]))) <= 0.01  # tissue's offset
        got = st.proportions(d, f"standin@{rec['ref']}").set_index("barcode")
        t = truth[d][truth[d]["cells"] > 0]
        p = t[[f"n:{x}" for x in TYPES]].to_numpy(float)
        p /= p.sum(1, keepdims=True)
        max_d = max(max_d, float(np.max(np.abs(got.reindex(index=t.index, columns=TYPES).to_numpy() - p))))
    res.add("an external method is given every spot under tissue, its counts over the shared genes, and positions "
            "in µm", run["summary"]["ok"] == len(ds) and seen_ok and gene_ok and pos_ok,
            f"{run['summary']['ok']} datasets; barcodes and counts: {seen_ok}; genes: {gene_ok}; "
            f"positions: {pos_ok}", "all (positions within 0.01 µm: the file's pixels have 2 decimals)")
    res.add("its table comes back to the store as written", max_d <= 1e-5, f"max |Δ| {max_d:.1e}",
            "≤ 1e-5 (6 decimals)")
    m = st.meta(ds[0], f"standin@{rec['ref']}")
    res.add("the stored result records the method, settings, reference and pipeline",
            m["algorithm"] == "rctd" and m["method_settings"] == {"truth": tr} and m["reference"] == rec["ref"]
            and m["pipeline"] == ref_ext, f"algorithm {m['algorithm']}; reference {m['reference']}", "all")
    # 3. failures: a failing method, a stray barcode, a missing reference
    fails = {}
    for name, step in (("exit status", {"settings": {"truth": tr, "fail": True}}),
                       ("unknown barcode", {"settings": {"truth": tr, "unknown_barcode": True}}),
                       ("missing reference", {"reference": "no-such-ref@1", "settings": {"truth": tr}}),
                       ("missing program", {"command": ["no-such-program-metaatlas", "{input}"],
                                            "settings": {"truth": tr}})):
        base = {"method": "rctd", "result": "fail", "reference": rec["ref"], "command": cmd}
        p = _pipeline(cat, f"vv-fail-{name.replace(' ', '-')}", {**base, **step})
        r = eng.run(eng.plan(p, datasets=[ds[0]]))
        fails[name] = (r["summary"]["failed"] == 1, (r["results"][0].get("error") or "")[:120])
    ok_f = all(v[0] for v in fails.values()) and st.meta(ds[0], f"fail@{rec['ref']}") is None
    res.add("a failing method, a stray barcode, a missing reference or program fail the dataset, with the reason, "
            "and store nothing", ok_f, "; ".join(f"{k}: {v[1] or 'no error'}" for k, v in fails.items())[:600],
            "all fail; nothing stored")
    # 4. abundances (as cell2location gives) are stored as abundances
    ref_ab = _pipeline(cat, "vv-abund", {"method": "cell2location", "result": "standin-ab", "reference": rec["ref"],
                                         "command": cmd, "settings": {"truth": tr, "abundances": True}})
    r = eng.run(eng.plan(ref_ab, datasets=[ds[0]]))
    m = st.meta(ds[0], f"standin-ab@{rec['ref']}")
    res.add("an abundance table is stored as abundances", r["summary"]["ok"] == 1 and m["kind"] == "abundances",
            f"kind {m and m['kind']}", "abundances")
    res.metrics.update(datasets=len(ds), tv_nnls=round(float(np.mean(tv)), 4),
                       tv_uniform=round(float(np.mean(tv_uniform)), 4))
    return res


CHECKS = {f.__name__: f for f in (viz08_reference, viz09_pipeline)}
