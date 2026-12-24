"""Checks for extension E1 (Xenium): VV-XEN-01 to 06, 08, 10, 11 and 12.

They use the synthetic atlas with tier S4 (`vv.synth.xenium`): Xenium sections for the
synthetic donors, with v1-sized and 5K-sized panels, in the older (CSV / MEX) and the newer
(parquet / HDF5) layouts, and one deliberately poor section. Each check compares metaatlas
with an independent reading of the raw files (pyarrow, h5py, gzip and scipy's Matrix Market
reader), not with metaatlas's own reader.
"""
from __future__ import annotations

import gzip
import io
import json
import shutil
import warnings
from pathlib import Path

import numpy as np
import pandas as pd

from ...expression import ExpressionStore
from ...objects import ObjectStore
from ..synth import xenium as sx
from . import Context, Result


def setup(ctx: Context):
    """The synthetic atlas with tier S4, imported, frozen as r1 and ingested."""
    if "e1" in ctx.memo:
        return ctx.memo["e1"]
    folder = ctx.scratch("e1-truth")
    shutil.copytree(ctx.truth, folder, dirs_exist_ok=True)
    sx.add(folder)
    cat = ctx.new_catalog("e1")
    rep = cat.import_manifest(folder / "manifest")
    if not rep.ok:
        raise RuntimeError("the synthetic manifest with tier S4 does not import: " + "; ".join(map(str, rep.errors))[:500])
    cat.freeze("synthetic-kidney", "r1")
    xs = [d["id"] for d in cat.records("dataset") if d["modality"] == "xenium"]
    res = ObjectStore.of(cat).ingest(cat, xs)
    if any(r.status == "failed" for r in res):
        raise RuntimeError("Xenium datasets failed to ingest: " + "; ".join(r.message for r in res if r.status == "failed")[:500])
    ctx.memo["e1"] = (folder, cat)
    return ctx.memo["e1"]


def _truth(folder):
    return pd.read_csv(folder / "truth" / "xenium.csv"), json.loads((folder / "truth" / "xenium.json").read_text())


def independent_read(bundle: Path):
    """The cells table, the matrix (features × cells, dense int) and the features, read
    with pyarrow / h5py / gzip + scipy only."""
    import scipy.sparse as sp
    if (bundle / "cells.parquet").exists():
        import h5py
        import pyarrow.parquet as pq
        cells = pq.read_table(bundle / "cells.parquet").to_pandas()
        with h5py.File(bundle / "cell_feature_matrix.h5", "r") as f:
            g = f["matrix"]
            m = sp.csc_matrix((g["data"][()], g["indices"][()], g["indptr"][()]), shape=tuple(g["shape"][()]))
            feats = pd.DataFrame({"name": [x.decode() for x in g["features"]["name"][()]],
                                  "type": [x.decode() for x in g["features"]["feature_type"][()]]})
            barcodes = [x.decode() for x in g["barcodes"][()]]
    else:
        from scipy.io import mmread
        with gzip.open(bundle / "cells.csv.gz", "rt", encoding="utf-8") as fh:
            cells = pd.read_csv(fh, dtype={"cell_id": str})
        with gzip.open(bundle / "cell_feature_matrix" / "matrix.mtx.gz", "rb") as fh:
            with warnings.catch_warnings():   # scipy ≥ 1.15: a notice about mmread's future return type
                warnings.simplefilter("ignore", DeprecationWarning)
                m = sp.csc_matrix(mmread(io.BytesIO(fh.read())))
        with gzip.open(bundle / "cell_feature_matrix" / "features.tsv.gz", "rt", encoding="utf-8") as fh:
            ft = [ln.rstrip("\n").split("\t") for ln in fh]
        feats = pd.DataFrame({"name": [r[1] for r in ft], "type": [r[2] for r in ft]})
        with gzip.open(bundle / "cell_feature_matrix" / "barcodes.tsv.gz", "rt", encoding="utf-8") as fh:
            barcodes = [ln.strip() for ln in fh]
    cells["cell_id"] = cells["cell_id"].astype(str)
    return cells, m, feats, barcodes


# ---- VV-XEN-01 ----------------------------------------------------------------------------


def xen01_adapter(ctx: Context) -> Result:
    res = Result()
    folder, cat = setup(ctx)
    t, _ = _truth(folder)
    store, es = ObjectStore.of(cat), ExpressionStore.of(cat)
    rows, wrong = [], []
    for r in t.itertuples():
        bundle = folder / "manifest" / "data" / "xenium" / r.dataset
        cells, m, feats, barcodes = independent_read(bundle)
        o = store.read(r.dataset)
        ok = {}
        ok["cells"] = list(o["cells: cell_id"].astype(str)) == list(cells["cell_id"])
        ok["centroids"] = np.array_equal(o["centroid_x_um"].to_numpy(), cells["x_centroid"].to_numpy(float)) and \
            np.array_equal(o["centroid_y_um"].to_numpy(), cells["y_centroid"].to_numpy(float))
        ok["area"] = np.allclose(o["area_um2"].to_numpy(), cells["cell_area"].to_numpy(float), rtol=0, atol=0)
        ok["qc_counts"] = all(np.array_equal(o[f"cells: {q}"].to_numpy(float), cells[q].to_numpy(float))
                              for q in ("transcript_counts", "control_probe_counts", "total_counts"))
        cl = pd.read_csv(bundle / "analysis" / "clustering" / "gene_expression_graphclust" / "clusters.csv", dtype=str)
        ok["cell_types"] = list(o["cell_type"].astype(str)) == list(cl.set_index("Barcode").loc[cells["cell_id"], "Cluster"])
        pos = {b: i for i, b in enumerate(barcodes)}
        want = m.T.tocsr()[[pos[c] for c in cells["cell_id"]]]
        got = es.matrix(r.dataset).tocsr()
        ok["counts"] = got.shape == want.shape and (got != want).nnz == 0
        f = es.features(r.dataset)
        ok["features"] = list(f["name"]) == list(feats["name"]) and list(f["type"]) == list(feats["type"])
        rows.append({"dataset": r.dataset, "layout": r.layout, "panel": r.panel, "cells": len(cells),
                     **{k: bool(v) for k, v in ok.items()}})
        if not all(ok.values()):
            wrong.append(r.dataset)
    tab = pd.DataFrame(rows)
    res.tables["xen01_datasets"] = tab
    res.add("every cell, position, area, QC count and cell type equals an independent read of the bundle", not wrong,
            f"{len(tab) - len(wrong)} of {len(tab)} datasets" + (f"; differ: {wrong[:5]}" if wrong else ""), "all")
    res.add("the expression store holds exactly the bundle's matrix and features, in the object table's order",
            bool(tab["counts"].all() and tab["features"].all()), f"{int(tab['counts'].sum())} of {len(tab)}", "all")
    res.add("both layouts and both panel families are read", set(tab["layout"]) == {"xoa1", "xoa2"} and
            tab["panel"].nunique() == 2, f"layouts {sorted(set(tab['layout']))}, panels {sorted(set(tab['panel']))}",
            "xoa1 and xoa2; v1 and 5K")
    return res


# ---- VV-XEN-02 ----------------------------------------------------------------------------


def xen02_expression_store(ctx: Context) -> Result:
    res = Result()
    folder, cat = setup(ctx)
    t, info = _truth(folder)
    es = ExpressionStore.of(cat)
    rng = np.random.default_rng([ctx.spec.seed, 41])
    gene_bad, pb_bad, cells_all = [], [], []
    truth_types = {}
    for r in t.itertuples():
        bundle = folder / "manifest" / "data" / "xenium" / r.dataset
        cells, m, feats, barcodes = independent_read(bundle)
        pos = {b: i for i, b in enumerate(barcodes)}
        dense = np.asarray(m.T.tocsr()[[pos[c] for c in cells["cell_id"]]].todense())
        names = list(feats["name"])
        genes = [names[i] for i in rng.choice(np.flatnonzero(feats["type"] == "Gene Expression"), 5, replace=False)]
        got = es.genes(r.dataset, genes)
        if not all(np.array_equal(got[g].to_numpy(), dense[:, names.index(g)]) for g in genes):
            gene_bad.append(r.dataset)
        tt = pd.read_csv(bundle / "truth_cell_types.csv").set_index("cell_id")["cell_type"]
        truth_types[r.dataset] = (dense, names, feats, tt.loc[cells["cell_id"]].to_numpy())
        cells_all.append(pd.DataFrame({"dataset_id": r.dataset, "row": np.arange(len(cells)), "unit": r.donor,
                                       "cell_type": tt.loc[cells["cell_id"]].to_numpy()}))
    res.add("gene queries equal the bundle's columns exactly", not gene_bad,
            f"{len(t) - len(gene_bad)} of {len(t)} datasets", "all")
    shared = info["shared_genes"][:20]
    pb = es.pseudobulk(pd.concat(cells_all, ignore_index=True), genes=shared)
    for ds, (dense, names, feats, types) in truth_types.items():
        donor = t.set_index("dataset").loc[ds, "donor"]
        is_gene = (feats["type"] == "Gene Expression").to_numpy()
        for ct in np.unique(types):
            sel = types == ct
            sub = pb[(pb.unit == donor) & (pb.cell_type == ct)].set_index("gene")
            for g in shared:
                if g not in names:
                    continue
                want = dense[sel, names.index(g)].sum()
                if not (sub.loc[g, "counts"] == want and sub.loc[g, "n_cells"] == sel.sum()
                        and sub.loc[g, "library_size"] == dense[sel][:, is_gene].sum()):
                    pb_bad.append((ds, ct, g))
    res.add("pseudobulk counts, cell numbers and library sizes equal NumPy sums of the bundles", not pb_bad,
            f"{len(pb) - len(pb_bad)} of {len(pb)} rows" + (f"; first wrong {pb_bad[0]}" if pb_bad else ""), "exact")
    res.metrics["pseudobulk_rows"] = int(len(pb))
    return res


# ---- VV-XEN-03 ----------------------------------------------------------------------------


def _import_variant(ctx, folder, name, mutate):
    v = ctx.scratch(f"e1-variant-{name}") / "manifest"
    shutil.copytree(folder / "manifest", v)
    mutate(v)
    cat = ctx.new_catalog(f"e1-{name}")
    return cat, cat.import_manifest(v)


def xen03_catalogue_checks(ctx: Context) -> Result:
    res = Result()
    folder, cat = setup(ctx)
    t, _ = _truth(folder)
    rows = []
    # recorded: panel and release on every Xenium dataset
    recs = [d for d in cat.records("dataset") if d["modality"] == "xenium"]
    rec_ok = all(d.get("panel") in ("XEN-V1-KIDNEY", "XEN-PRIME-5K") and d.get("source_release") == sx.RELEASE
                 for d in recs) and len(recs) == len(t)
    res.add("each Xenium dataset records its panel and atlas release", rec_ok, f"{len(recs)} datasets", "all")
    panels = {p["id"]: p for p in cat.records("panel")}
    res.add("panels hold their genes with HGNC ids", all(p["n_genes"] == len(p["genes"]) and
                                                       all(p["hgnc"][g] for g in p["genes"]) for p in panels.values()),
            {k: p["n_genes"] for k, p in panels.items()}, "every gene an approved symbol")

    def bad_symbol(m):
        p = m / "data" / "panels" / "XEN-V1-KIDNEY.json"
        d = json.loads(p.read_text())
        d["payload"]["targets"].append({"type": {"data": {"id": "ENSG00000000001", "name": "NOTAGENE1"}}})
        p.write_text(json.dumps(d))

    def missing_panel_file(m):
        (m / "data" / "panels" / "XEN-PRIME-5K.json").unlink()

    def unknown_panel(m):
        df = pd.read_csv(m / "datasets.csv", dtype=str, keep_default_na=False)
        df.loc[df["panel"] == "XEN-V1-KIDNEY", "panel"] = "NO-SUCH-PANEL"
        df.to_csv(m / "datasets.csv", index=False)

    # catalogue errors, planted together in one variant (each is independent of the others)
    def catalogue_errors(m):
        bad_symbol(m)
        missing_panel_file(m)
        unknown_panel(m)

    _, rep = _import_variant(ctx, folder, "catalogue", catalogue_errors)
    for name, code, sev in (("bad-symbol", "unknown_gene_symbol", "warning"),
                            ("missing-panel-file", "file_not_found", "error"),
                            ("unknown-panel", "unknown_reference", "error")):
        found = [i for i in rep.issues if i.code == code and i.severity == sev]
        rows.append({"variant": name, "expected": f"{sev} {code}", "found": len(found) > 0,
                     "message": found[0].message[:160] if found else ""})

    # bundle errors, caught at ingest: one variant, a different dataset for each
    ds = list(t.dataset[~t.poor.astype(bool)][:3])
    by_id = t.set_index("dataset")

    def bundle_errors(m):
        df = pd.read_csv(m / "datasets.csv", dtype=str, keep_default_na=False)
        other = "XEN-PRIME-5K" if by_id.loc[ds[0], "panel"] == "XEN-V1-KIDNEY" else "XEN-V1-KIDNEY"
        df.loc[df["id"] == ds[0], "panel"] = other
        df.loc[df["id"] == ds[1], ["voxel_x_um", "voxel_y_um"]] = "0.5"
        df.to_csv(m / "datasets.csv", index=False)
        (m / "data" / "xenium" / ds[2] / "experiment.xenium").unlink()

    c, rep = _import_variant(ctx, folder, "bundle", bundle_errors)
    got = {r.dataset: r for r in ObjectStore.of(c).ingest(c, ds)}
    for d, name, words in ((ds[0], "wrong-panel", "not on panel"), (ds[1], "wrong-pixel-size", "pixel size"),
                           (ds[2], "not-a-bundle", "not a Xenium bundle")):
        r = got[d]
        rows.append({"variant": name, "expected": f"ingest fails: {words}",
                     "found": r.status == "failed" and words in r.message, "message": r.message[-160:]})
    tab = pd.DataFrame(rows)
    res.tables["xen03_variants"] = tab
    res.add("planted catalogue and bundle errors are each reported as the right issue", bool(tab["found"].all()),
            f"{int(tab['found'].sum())} of {len(tab)}" + ("" if tab["found"].all() else
                                                         f"; missed: {', '.join(tab.loc[~tab.found, 'variant'])}"),
            "all")
    return res


# ---- VV-XEN-04 ----------------------------------------------------------------------------


def xen04_qc(ctx: Context) -> Result:
    from ...io.xenium import qc
    res = Result()
    folder, _ = setup(ctx)
    t, _ = _truth(folder)
    rows = []
    for r in t.itertuples():
        q = qc(folder / "manifest" / "data" / "xenium" / r.dataset)
        rows.append({"dataset": r.dataset, "poor": bool(r.poor), "qc": q["qc"], "reasons": "; ".join(q["reasons"]),
                     **{k: v for k, v in q["metrics"].items() if k in ("median_transcripts_per_cell",
                                                                         "negative_control_probe_rate",
                                                                         "median_gene_fdr", "assigned_fraction")}})
    tab = pd.DataFrame(rows)
    res.tables["xen04_qc"] = tab
    poor, clean = tab[tab.poor], tab[~tab.poor]
    res.add("planted poor sections fail Xenium QC, with reasons", len(poor) > 0 and (poor.qc == "failed").all()
            and (poor.reasons != "").all(), f"{int((poor.qc == 'failed').sum())} of {len(poor)}", "all")
    res.add("clean sections pass", (clean.qc == "passed").all(), f"{int((clean.qc == 'passed').sum())} of {len(clean)}",
            "all")
    return res


# ---- VV-XEN-10 ----------------------------------------------------------------------------


def xen10_mixed_panels(ctx: Context) -> Result:
    res = Result()
    folder, cat = setup(ctx)
    t, info = _truth(folder)
    store, es = ObjectStore.of(cat), ExpressionStore.of(cat)
    panels = {p["id"]: set(p["genes"]) for p in cat.records("panel")}
    shared = panels["XEN-V1-KIDNEY"] & panels["XEN-PRIME-5K"]
    res.add("the shared-gene set equals the panels' intersection", shared == set(info["shared_genes"]),
            f"{len(shared)} genes", f"{len(info['shared_genes'])}")
    only5k = sorted(panels["XEN-PRIME-5K"] - panels["XEN-V1-KIDNEY"])[:3]
    only_v1 = sorted(panels["XEN-V1-KIDNEY"] - panels["XEN-PRIME-5K"])[:3]
    na_ok = True
    for r in t.itertuples():
        for g in only5k + only_v1:
            col = es.genes(r.dataset, [g])[g]
            on = g in panels[r.panel]
            if on == col.isna().any():
                na_ok = False
    res.add("a gene off a dataset's panel reads as missing (NA), never 0", na_ok,
            "checked genes on one panel only, in every dataset", "NA off the panel; counts on it")
    # pooled by cohort: a gene on one family only sums over that family's datasets only
    cells = []
    for r in t.itertuples():
        o = store.read(r.dataset)
        cells.append(pd.DataFrame({"dataset_id": r.dataset, "row": np.arange(len(o)), "unit": r.cohort,
                                   "cell_type": o["cell_type"].astype(str).to_numpy()}))
    cells = pd.concat(cells, ignore_index=True)
    g5 = only5k[0]
    pb = es.pseudobulk(cells, genes=[g5])
    bad = []
    for (cohort, ct), part in pb.groupby(["unit", "cell_type"]):
        sel = t[(t.cohort == cohort)]
        measuring = sel[sel.panel == "XEN-PRIME-5K"].dataset
        want_cells = int(cells[(cells.unit == cohort) & (cells.cell_type == ct) & cells.dataset_id.isin(measuring)].shape[0])
        row = part.iloc[0]
        if want_cells == 0:
            if not np.isnan(row["counts"]):
                bad.append((cohort, ct, "should be NA"))
        elif row["n_cells"] != want_cells:
            bad.append((cohort, ct, f"{row['n_cells']} cells, want {want_cells}"))
    res.add("pooled counts of a gene on one panel family use only the datasets that measure it, and are NA where none do",
            not bad, f"{len(pb) - len(bad)} of {len(pb)} unit × type rows" + (f"; {bad[:3]}" if bad else ""), "all")
    xen10b_experiment_panels(ctx, res)
    return res




# ---- VV-XEN-05 ----------------------------------------------------------------------------


def _pb_fixtures():
    from importlib import resources
    return Path(str(resources.files("metaatlas.vv") / "fixtures" / "stats" / "pseudobulk"))


def _sim_rates(rng, reps, n, method, **kw):
    """Mean rate of p < 0.05 over the null genes (and the DE genes) of simulated studies."""
    from ...stats import pseudobulk as pbm
    from ...stats import simulate
    from ...stats.design import build
    null_hits, de_hits = [], []
    for _ in range(reps):
        s = simulate.pseudobulk(rng, n, genes=300, **kw)
        d = build(s.design, ["REF", "AKI"], reference="REF")
        Y = s.counts[d.units].to_numpy(float)
        keep = (Y >= 10).sum(axis=1) >= n
        Y, de = Y[keep], (s.effects != 0)[keep]
        lib = s.lib * pbm.tmm(Y, s.lib)
        c, X = d.contrast("AKI", "REF"), d.X.to_numpy(float)
        r = pbm.voom_limma(Y, lib, X, c) if method == "voom" else pbm.nb_ql(Y, lib, X, c)
        null_hits.append(float(np.mean(r["p"][~de] < 0.05)))
        if de.any():
            de_hits.append(float(np.mean(r["p"][de] < 0.05)))
    return float(np.mean(null_hits)), (float(np.mean(de_hits)) if de_hits else np.nan), int(keep.sum())


def _expression_runs(ctx):
    """One expression experiment per method on tier S4: AKI vs REF, all genes."""
    if "e1-expr" in ctx.memo:
        return ctx.memo["e1-expr"]
    from ...experiments.run import Experiments
    from ...experiments.spec import ExperimentSpec
    folder, cat = setup(ctx)
    runs = {}
    for method in ("voom", "nb-ql"):
        spec = {"name": f"vv-xen05-{method}", "release": "r1", "source": {"objects": "ingested"},
                "select": {"cohorts": ["REF", "AKI"], "modality": ["xenium"]},
                "design": {"outcomes": [{"expression": {"by": "cell_type"}}], "contrasts": [["AKI", "REF"]],
                           "models": {"pseudobulk": method}}}
        ex = Experiments(cat)
        run = ex.run(ex.plan(ExperimentSpec(**spec)))
        runs[method] = Path(run["folder"])
    ctx.memo["e1-expr"] = runs
    return runs


def xen05_pseudobulk(ctx: Context) -> Result:
    from ...stats import pseudobulk as pbm
    from .statistics import band
    res = Result()
    F = _pb_fixtures()
    rows = []
    for case in ("two_group", "three_group", "sparse"):
        Y = pd.read_csv(F / f"{case}_counts.csv", index_col=0).to_numpy(float)
        lib = pd.read_csv(F / f"{case}_lib.csv")["lib"].to_numpy()
        X = pd.read_csv(F / f"{case}_design.csv").to_numpy(float)
        c = pd.read_csv(F / f"{case}_contrast.csv")["c"].to_numpy()
        units = pd.read_csv(F / f"{case}_units.csv").set_index("unit")
        cols = pd.read_csv(F / f"{case}_counts.csv", index_col=0, nrows=0).columns
        grp = units.loc[cols, "group"].to_numpy()
        a, b = {"three_group": ("B", "C")}.get(case, ("AKI", "REF"))
        R_ = pd.read_csv(F / f"{case}_r.csv")
        nf = pbm.tmm(Y, lib)
        nf_r = pd.read_csv(F / f"{case}_tmm_r.csv")["norm_factor"].to_numpy()
        L = lib * nf
        v = pbm.voom_limma(Y, L, X, c)
        sides = np.where(grp == a, 1, np.where(grp == b, -1, 0))
        q = pbm.nb_ql(Y, L, X, c, dispersion=float(R_.dispersion[0]), sides=sides)
        own = pbm.nb_ql(Y, L, X, c, sides=sides)
        inf_r = np.abs(R_.nbql_coef.to_numpy()) > 1e6
        fin = ~inf_r
        rel = lambda x, y: float(np.nanmax(np.abs(x - y) / np.abs(y)))  # noqa: E731
        rows.append({"case": case, "genes": len(Y),
                     "tmm_rel": float(np.max(np.abs(nf / nf_r - 1))),
                     "voom_log2fc_rel": rel(v["estimate"] / np.log(2), R_.voom_log2fc.to_numpy()),
                     "voom_t_rel": rel(v["statistic"], R_.voom_t.to_numpy()),
                     "voom_p_rel": rel(v["p"], R_.voom_p.to_numpy()),
                     "voom_df_prior_rel": (0.0 if np.isinf(v["df_prior"]) and np.isinf(R_.voom_df_prior[0])
                                           else abs(v["df_prior"] / R_.voom_df_prior[0] - 1)),
                     "nbql_coef_abs": float(np.max(np.abs(q["estimate"][fin] - R_.nbql_coef.to_numpy()[fin]))),
                     "nbql_infinite_same": bool(np.array_equal(q["infinite"], inf_r)),
                     "nbql_p_rel": rel(q["p"], R_.nbql_p.to_numpy()),
                     "nbql_df_prior_rel": (0.0 if np.isinf(q["df_prior"]) and np.isinf(R_.nbql_df_prior[0])
                                           else abs(q["df_prior"] / R_.nbql_df_prior[0] - 1)),
                     "poisson_bound": q["poisson_bound"], "poisson_bound_r": int(R_.below_poisson_bound.sum()),
                     "dispersion_rel": abs(own["dispersion"] / R_.dispersion[0] - 1)})
    tab = pd.DataFrame(rows)
    res.tables["xen05_reference"] = tab
    res.add("TMM normalisation factors agree with edgeR's calcNormFactors", (tab.tmm_rel < 1e-10).all(),
            f"max rel. {tab.tmm_rel.max():.1e}", "1e-10")
    vmax = float(tab[["voom_log2fc_rel", "voom_t_rel", "voom_p_rel", "voom_df_prior_rel"]].to_numpy().max())
    res.add("voom agrees with limma (voom, lmFit, eBayes): fold changes, t, p-values and the variance prior",
            vmax < 1e-6, f"max rel. {vmax:.1e} over {int(tab.genes.sum())} genes in 3 cases", "1e-6")
    # edgeR's glmFit stops at a relative deviance change of 1e-6, so its coefficients can sit
    # ~1e-4 from the optimum along a flat direction; the deviances (and p-values) agree to 1e-6
    ok = (tab.nbql_coef_abs < 1e-3).all() and (tab.nbql_p_rel < 1e-4).all() and (tab.nbql_df_prior_rel < 1e-6).all() \
        and tab.nbql_infinite_same.all() and (tab.poisson_bound == tab.poisson_bound_r).all()
    res.add("nb-ql agrees with edgeR (glmQLFit legacy, glmQLFTest): coefficients, p-values, prior, Poisson bound "
            "and infinite fold changes", ok,
            f"coef abs {tab.nbql_coef_abs.max():.1e}; p rel {tab.nbql_p_rel.max():.1e}; Poisson-bound genes "
            f"{tab.poisson_bound.tolist()} vs {tab.poisson_bound_r.tolist()}",
            "coef 1e-3 abs. (edgeR's fit tolerance); p 1e-4 rel.; equal")
    res.add("the common dispersion agrees with edgeR's estimateGLMCommonDisp (Cox–Reid)",
            (tab.dispersion_rel < 1e-3).all(), f"max rel. {tab.dispersion_rel.max():.1e}", "1e-3")
    # calibration and power by simulation
    reps = int(ctx.limits["xen05_reps"])
    rng = np.random.default_rng([ctx.spec.seed, 45])
    cal = []
    for setting, kw in (("null", {"n_de": 0}), ("balanced effects", {"n_de": 30, "effect_sd": 1.0}),
                        ("one-sided effects", {"n_de": 30, "effect": 1.0})):
        for n in (4, 8):
            for method in ("voom", "nb-ql"):
                t1, pw, genes = _sim_rates(rng, reps, n, method, **kw)
                cal.append({"setting": setting, "n_per_group": n, "method": method, "reps": reps,
                            "type1": t1, "power": pw})
    cal = pd.DataFrame(cal)
    res.tables["xen05_calibration"] = cal
    gated = cal[cal.setting != "one-sided effects"]
    lo, hi = band(0.05, reps * 200, family=len(gated))
    res.add("type I error at α = 0.05 is calibrated (null genes; no effects, or balanced effects)",
            gated.type1.between(lo, hi).all(), ", ".join(f"{r.method} n={r.n_per_group} {r.setting}: {r.type1:.3f}"
                                                        for r in gated.itertuples()), f"[{lo:.3f}, {hi:.3f}]")
    one = cal[cal.setting == "one-sided effects"]
    res.notes.append("Reported, not gated: with 10% of genes all up two-fold-plus, TMM under-corrects and the null "
                     "genes' type I error is " + ", ".join(f"{r.method} n={r.n_per_group}: {r.type1:.3f}"
                                                         for r in one.itertuples()))
    pw8 = cal[(cal.setting == "one-sided effects") & (cal.n_per_group == 8)]
    res.add("power for a log fold change of 1 with 8 units per group", (pw8.power >= 0.9).all(),
            ", ".join(f"{r.method}: {r.power:.3f}" for r in pw8.itertuples()), "≥ 0.9")
    # the planted effect on tier S4, through an experiment
    folder, cat = setup(ctx)
    t, info = _truth(folder)
    pt = {v: k for k, v in info["cluster_labels"].items()}[sx.PLANTED["cell_type"]]
    truth = float(np.log(sx.PLANTED["fold"]))
    found, null_rates, n_null = [], [], 0
    for method, run in _expression_runs(ctx).items():
        r = pd.read_csv(run / "stats" / "results.csv", dtype={"cell_type": str})
        r = r[r["p"].notna()]
        hit = r[(r.cell_type == pt) & (r.feature == sx.PLANTED["gene"])].iloc[0]
        others = r[~((r.cell_type == pt) & (r.feature == sx.PLANTED["gene"]))]
        null_rates.append(float((others.p < 0.05).mean()))
        n_null = len(others)
        found.append({"method": method, "estimate": hit.estimate, "ci_low": hit.ci_low, "ci_high": hit.ci_high,
                      "q": hit.q, "null_rate": null_rates[-1],
                      "false_discoveries": int((others.q < 0.05).sum())})
    ft = pd.DataFrame(found)
    res.tables["xen05_s4"] = ft
    res.add(f"the planted {sx.PLANTED['gene']} ×{sx.PLANTED['fold']:g} in {sx.PLANTED['cell_type']} (AKI) is found "
            "(q < 0.05) and its 95% interval covers the truth, by both methods",
            ((ft.q < 0.05) & (ft.ci_low <= truth) & (ft.ci_high >= truth)).all(),
            "; ".join(f"{r.method}: {r.estimate:.3f} [{r.ci_low:.3f}, {r.ci_high:.3f}], q {r.q:.1e}" for r in ft.itertuples()),
            f"log 3 = {truth:.3f}")
    lo2, hi2 = band(0.05, n_null, family=2)
    res.add("on tier S4 the other genes (all null) are rejected at the nominal rate",
            all(lo2 <= x <= hi2 for x in null_rates),
            ", ".join(f"{r.method}: {r.null_rate:.3f} ({r.false_discoveries} at q < 0.05)" for r in ft.itertuples()),
            f"[{lo2:.3f}, {hi2:.3f}] of {n_null} tests")
    res.notes.append("R reference fixtures: " + (F / "R_version.txt").read_text(encoding="utf-8").replace("\n", " ").strip())
    return res


def xen10b_experiment_panels(ctx: Context, res: Result):
    """VV-XEN-10, experiment part: a gene on one panel family is tested on exactly the units
    whose panel holds it, and the others are named."""
    folder, cat = setup(ctx)
    t, info = _truth(folder)
    run = _expression_runs(ctx)["voom"]
    r = pd.read_csv(run / "stats" / "results.csv", dtype={"cell_type": str})
    cov = pd.read_csv(run / "base" / "expression_coverage.csv") if (run / "base" / "expression_coverage.csv").exists() \
        else pd.DataFrame()
    panels = {p["id"]: set(p["genes"]) for p in cat.records("panel")}
    only5k = panels["XEN-PRIME-5K"] - panels["XEN-V1-KIDNEY"]
    sel = t[t.cohort.isin(["REF", "AKI"])]
    n5k = int((sel.panel == "XEN-PRIME-5K").sum())
    part = r[r.feature.isin(only5k) & r["n_measured"].notna()]
    ok_n = bool(len(part)) and (part["n_measured"] <= n5k).all() and (part.n_measured < part.n_units).all()
    named = part["warnings"].fillna("").str.contains("not measured in").all() if len(part) else False
    res.add("an experiment on a gene of one panel family uses only the units whose panel holds it, and says how "
            "many it left out", ok_n and named,
            f"{len(part)} tests of 5K-only genes; units measured ≤ {n5k} (the 5K sections of REF and AKI)", "all")
    return cov


# ---- VV-XEN-08 ----------------------------------------------------------------------------


def xen08_release(ctx: Context) -> Result:
    """A newer data release with one re-processed run and one run dropped, imported over r1."""
    from ...experiments.run import Experiments
    from ...experiments.spec import ExperimentSpec
    res = Result()
    folder = ctx.scratch("e1-release")
    shutil.copytree(ctx.truth, folder, dirs_exist_ok=True)
    sx.add(folder)
    cat = ctx.new_catalog("e1-release")
    if not cat.import_manifest(folder / "manifest").ok:
        raise RuntimeError("the S4 manifest does not import")
    cat.freeze("synthetic-kidney", "r1")
    store = ObjectStore.of(cat)
    xs = [d["id"] for d in cat.records("dataset") if d["modality"] == "xenium"]
    store.ingest(cat, xs)
    before = {(r["_key"], k): r["_version"] for k in ("dataset", "file", "panel", "donor", "channel")
              for r in cat.records(k)}
    info = sx.new_release(folder)                  # in place: the atlas folder is updated, as by a portal
    re_ds, gone = info["reprocessed"], info["removed"]
    plain = cat.import_manifest(folder / "manifest")
    kept = gone in [d["id"] for d in cat.records("dataset")]
    res.add("a plain import reports the dropped run and keeps it",
            plain.ok and plain.missing.get("dataset") == [gone] and kept and not plain.retired,
            f"missing {plain.missing}; still current: {kept}", "listed, kept")
    rep = cat.import_manifest(folder / "manifest", retire_missing=True)
    cur = [d["id"] for d in cat.records("dataset")]
    hist = cat.history("dataset", gone)
    res.add("with --retire-missing the dropped run (and its file) is retired, its history kept",
            rep.ok and rep.retired == {"dataset": 1, "file": 1} and gone not in cur
            and hist[-1]["data"].get("retired") is True and len(hist) == 2,
            f"retired {rep.retired}; history {[h['version'] for h in hist]}", "dataset 1, file 1")
    cat.freeze("synthetic-kidney", "r2")
    after = {(r["_key"], k): r["_version"] for k in ("dataset", "file", "panel", "donor", "channel")
             for r in cat.records(k)}
    new_versions = sorted(k for k in after if after[k] != before.get(k))
    expected = sorted([(re_ds, "dataset"), (f"{re_ds}:data/xenium/{re_ds}", "file")])
    res.add("the re-processed run's records get a new version; every other record keeps its version",
            new_versions == expected, f"new versions: {new_versions}", f"{expected}")
    d = cat.diff("r1", "r2")
    got = sorted(zip(d["kind"], d["key"], d["change"], strict=True))
    want = sorted([("dataset", re_ds, "changed"), ("file", f"{re_ds}:data/xenium/{re_ds}", "changed"),
                   ("dataset", gone, "removed"), ("file", f"{gone}:data/xenium/{gone}", "removed")])
    res.add("the release diff lists exactly the change", got == want, f"{len(got)} rows: {got}", f"{len(want)} rows")
    dd = cat.dataset_diff("r1", "r2").set_index("dataset")
    row = dd.loc[re_ds] if re_ds in dd.index else None
    ok = (row is not None and len(dd) == 2 and dd.loc[gone, "change"] == "removed" and row["change"] == "changed"
          and row["software_a"] == info["software_before"] and row["software_b"] == info["software_after"]
          and int(row["cells_a"]) == info["cells_before"] and int(row["cells_b"]) == info["cells_after"]
          and "annotation" in row["what"] and row["source_release_a"] == sx.RELEASE
          and row["source_release_b"] == info["release"])
    res.tables["xen08_dataset_diff"] = dd.reset_index()
    res.add("the dataset diff names what changed: release, software, cell count and annotation, and the removed run",
            ok, (row["what"] if row is not None else "no row") + f"; rows {list(dd.index)}",
            f"{info['software_before']} → {info['software_after']}; {info['cells_before']} → {info['cells_after']} cells")
    res.add("release r1 is unchanged by the new release", cat.verify_release("r1")
            and gone in [x["id"] for x in cat.records("dataset", release="r1")], "r1 verified; still lists the dropped run",
            "intact")
    ing = {r.dataset: r for r in store.ingest(cat, [x for x in xs if x != gone])}
    res.add("re-ingesting reads only the re-processed run again, with its new cells",
            ing[re_ds].status == "written" and ing[re_ds].rows == info["cells_after"]
            and all(r.status == "unchanged" for k, r in ing.items() if k != re_ds),
            f"{re_ds}: {ing[re_ds].status}, {ing[re_ds].rows} rows; others "
            f"{sorted({r.status for k, r in ing.items() if k != re_ds})}", "written; unchanged")
    spec = {"name": "vv-xen08", "release": "r2", "source": {"objects": "ingested"},
            "select": {"cohorts": ["REF", "AKI", "CKD"], "modality": ["xenium"]},
            "design": {"outcomes": [{"composition": {}}]}}
    ex = Experiments(cat)
    run = ex.run(ex.plan(ExperimentSpec(**spec)))
    used = pd.read_csv(Path(run["folder"]) / "datasets.csv")
    want_rel = used[used["selected"]]["source_release"].value_counts().to_dict()
    res.add("an experiment records the data releases of the datasets it used",
            run.get("data_releases") == want_rel and run["data_releases"].get(info["release"]) == 1,
            f"run.json data_releases {run.get('data_releases')}", f"{want_rel}")
    return res


# ---- VV-XEN-06 / 11: Xenium in integration (E1.7) -------------------------------------------


def _integration(ctx: Context):
    """Tiers S3 and S4 together, ingested, and one integration of imaging, snRNA-seq and
    Xenium with the RNA–protein comparison."""
    if "e1-int" in ctx.memo:
        return ctx.memo["e1-int"]
    from ...integrate import Integrations
    from ...integrate.spec import IntegrationSpec
    from ..synth import omics
    folder = ctx.scratch("e1-int")
    shutil.copytree(ctx.truth, folder, dirs_exist_ok=True)
    omics.add(folder)
    info = sx.add(folder)
    cat = ctx.new_catalog("e1-int")
    if not cat.import_manifest(folder / "manifest").ok:
        raise RuntimeError("the manifest with tiers S3 and S4 does not import")
    cat.freeze("synthetic-kidney", "r1")
    res = ObjectStore.of(cat).ingest(cat)
    if any(r.status == "failed" for r in res):
        raise RuntimeError("object tables failed to ingest: " + "; ".join(r.message for r in res if r.status == "failed")[:500])
    xmap = [{"source": "xenium:graphclust", "label": k, "to": v} for k, v in info["cluster_labels"].items()]
    spec = IntegrationSpec(name="vv-e1-int", release="r1", select={"cohorts": ["REF", "AKI", "CKD"]},
                           modalities={"imaging": ["3d-cytometry", "multiplex-if"], "snrna": ["snrnaseq"],
                                       "xenium": ["xenium"]},
                           hierarchy={"nodes": omics.HIERARCHY, "mappings": omics.MAPPINGS + xmap},
                           concordance={"pairs": [["xenium", "snrna"], ["xenium", "imaging"]]},
                           rna_protein=[{"rna": "xenium", "protein": "imaging"}])
    run = Integrations(cat).run(spec)
    ctx.memo["e1-int"] = (folder, cat, Path(run["folder"]), run, info)
    return ctx.memo["e1-int"]


def xen06_integration(ctx: Context) -> Result:
    from scipy import stats as sps
    res = Result()
    folder, cat, run_dir, run, info = _integration(ctx)
    truth = pd.read_csv(folder / "truth" / "donors.csv").set_index("donor")
    prop = pd.read_csv(run_dir / "proportions.csv")
    x = prop[(prop["modality"] == "xenium") & prop["node"].isin(sx.TYPES)]
    x = x[x["depth"] == x["depth"].max()]
    rows = []
    for r in x.itertuples():
        p = truth.loc[r.donor, list(sx.TYPES)].astype(float)
        p = p / p.sum()
        pt = float(p[r.node])
        se = np.sqrt(pt * (1 - pt) / r.total) if r.total else np.nan
        rows.append({"donor": r.donor, "node": r.node, "observed": r.proportion, "truth": pt, "cells": r.total,
                     "z": (r.proportion - pt) / se if se else np.nan})
    tab = pd.DataFrame(rows)
    res.tables["xen06_proportions"] = tab
    limit = float(sps.norm.ppf(1 - 0.015 / 2 / max(1, len(tab))))
    res.add("Xenium cell type proportions per donor recover the truth within sampling error",
            len(tab) > 0 and (tab["z"].abs() <= limit).all(),
            f"max |z| {tab['z'].abs().max():.2f} over {len(tab)} donor × type values", f"≤ {limit:.2f} (Bonferroni)")
    from ...integrate.concordance import lin_ccc
    ccc = lin_ccc(tab["observed"].to_numpy(), tab["truth"].to_numpy())["ccc"]
    res.add("Xenium proportions agree with the truth (Lin's CCC over donors and types)", ccc >= 0.95,
            f"CCC {ccc:.3f}", "≥ 0.95")
    conc = pd.read_csv(run_dir / "concordance.csv")
    miss = pd.read_csv(run_dir / "missingness.csv")
    present = {m: set(miss[(miss["modality"] == m) & (miss["status"] == "present")]["donor"]) for m in miss["modality"].unique()}
    ok_pairs = []
    for a, b in (("xenium", "snrna"), ("xenium", "imaging")):
        part = conc[(conc["a"] == a) & (conc["b"] == b)]
        both = len(present.get(a, set()) & present.get(b, set()))
        ok_pairs.append(len(part) > 0 and (part["n_donors"] <= both).all() and (part["n_donors"].max() == both))
    res.add("Xenium enters the donor table and concordance with snRNA-seq and imaging, on the donors both have",
            all(ok_pairs), f"{int((conc['a'] == 'xenium').sum())} concordance rows", "every pair")
    notes = run.get("modality_notes") or []
    res.add("the report states Xenium's known biases (panel, segmentation, section thickness, panel families)",
            len(notes) == 4 and "Known biases" in (run_dir / "report.md").read_text(encoding="utf-8"),
            f"{len(notes)} notes", "4")
    # the panel family as a batch key in an experiment
    from ...experiments.run import Experiments
    from ...experiments.spec import ExperimentSpec
    spec = {"name": "vv-xen06", "release": "r1", "source": {"objects": "ingested"},
            "select": {"cohorts": ["REF", "AKI"], "modality": ["xenium"]},
            "design": {"outcomes": [{"composition": {}}], "batch": ["panel.family"]}}
    ex = Experiments(cat)
    plan = ex.plan(ExperimentSpec(**spec))
    d = plan.selection.design
    t = pd.read_csv(folder / "truth" / "xenium.csv").set_index("dataset")
    used = plan.selection.selected.set_index("unit")["id"]
    fam = {"XEN-V1-KIDNEY": "xenium-v1", "XEN-PRIME-5K": "xenium-prime-5k"}
    want = {u: fam[t.loc[ds, "panel"]] for u, ds in used.items()}
    got = dict(zip(d["unit"], d["panel.family"], strict=True))
    res.add("the panel family is a batch key: each unit's design row has its panel's family, and confounding is checked",
            got == want and "panel.family" in set(plan.selection.confounding["batch"]),
            f"{sum(got[u] == want[u] for u in want)} of {len(want)} units", "all")
    return res


def xen11_rna_protein(ctx: Context) -> Result:
    res = Result()
    folder, cat, run_dir, run, info = _integration(ctx)
    s = pd.read_csv(run_dir / "rna_protein_summary.csv")
    res.tables["xen11_summary"] = s
    planted = {"LRP2": "PT", "PECAM1": "Endothelial", "NPHS1": "Podocyte", "CD68": "Macrophage", "CD3E": "T cell"}
    shared = set(info.get("shared_donor_effect_genes", []))
    rows = s[[(g in shared and planted.get(g) == n) for g, n in zip(s["gene"], s["node"], strict=True)]]
    enough = rows[rows["donors"] >= 8]
    ok = len(enough) > 0 and (enough["pearson_low"] > 0).all() and \
        ((enough["adjusted_low"] <= 1) & (enough["adjusted_high"] >= 1)).all()
    res.add("for each marker in its own cell type (≥ 8 donors), RNA and protein are associated across donors, "
            "with an adjusted log–log slope consistent with 1",
            ok, "; ".join(f"{r.gene}/{r.node}: n={r.donors}, r={r.pearson_log:.2f} [{r.pearson_low:.2f}, "
                          f"{r.pearson_high:.2f}], adjusted slope {r.adjusted_slope:.2f} "
                          f"[{r.adjusted_low:.2f}, {r.adjusted_high:.2f}], plain [{r.slope_low:.2f}, {r.slope_high:.2f}]"
                          for r in enough.itertuples()),
            "r CI > 0; adjusted slope CI covers 1")
    # a negative control: protein of other donors
    long = pd.read_csv(run_dir / "rna_protein.csv")
    rng = np.random.default_rng([ctx.spec.seed, 11])
    rs = []
    for (g, n), part in long.groupby(["gene", "node"]):
        if planted.get(g) != n:
            continue
        part = part.dropna(subset=["rna_cpm", "protein_mean"])
        part = part[(part["rna_cells"] >= 20) & (part["protein_cells"] >= 20) & (part["rna_cpm"] > 0)]
        if len(part) < 8:
            continue
        for _ in range(200):
            rs.append(np.corrcoef(np.log(part["rna_cpm"]), np.log(rng.permutation(part["protein_mean"].to_numpy())))[0, 1])
    res.add("with the donors shuffled, the association disappears", len(rs) > 0 and abs(float(np.mean(rs))) < 0.1,
            f"mean r {np.mean(rs):.3f} over {len(rs)} shuffles", "|mean r| < 0.1")
    res.add("donors measured in only one modality are counted, not used",
            {"donors_rna_only", "donors_protein_only"} <= set(s.columns) and (s["donors"] >= 0).all(),
            f"{int(s['donors_rna_only'].sum())} RNA-only and {int(s['donors_protein_only'].sum())} protein-only donor values",
            "reported")
    return res


# ---- VV-XEN-12: the GUI's Xenium views (E1.8) -----------------------------------------------


def xen12_gui_views(ctx: Context) -> Result:
    from ...gui import plotspec
    from ...io.xenium import qc as xenium_qc
    from ...service import ServiceError
    from ...service.local import LocalService
    res = Result()
    folder, cat = setup(ctx)
    svc = LocalService(cat)
    store, es = ObjectStore.of(cat), ExpressionStore.of(cat)
    t, _ = _truth(folder)
    bad_pts, bad_gene, bad_bins, bad_qc, bad_spec = [], [], [], [], []
    for r in t.itertuples():
        o = store.read(r.dataset)
        sp = svc.dataset_spatial(r.dataset)
        got = pd.DataFrame(sp["rows"])
        if not (len(got) == len(o) and np.array_equal(got["x"].to_numpy(), o["centroid_x_um"].to_numpy(float))
                and np.array_equal(got["y"].to_numpy(), o["centroid_y_um"].to_numpy(float))
                and list(got["value"]) == list(o["cell_type"].fillna("(none)").astype(str))):
            bad_pts.append(r.dataset)
        bad_spec += plotspec.problems(sp["spec"])
        gene = sx.PLANTED["gene"] if sx.PLANTED["gene"] in es.measured(r.dataset) else sorted(es.measured(r.dataset))[0]
        g = svc.dataset_spatial(r.dataset, color=f"gene:{gene}")
        if [row["value"] for row in g["rows"]] != es.genes(r.dataset, [gene])[gene].tolist():
            bad_gene.append(r.dataset)
        # binned: every cell in one bin; the bin's value is its cells' mean (or most common type)
        b = svc.dataset_spatial(r.dataset, color=f"gene:{gene}", max_points=10, bins=8)
        bt = pd.DataFrame(b["rows"])
        x, y = o["centroid_x_um"].to_numpy(float), o["centroid_y_um"].to_numpy(float)
        size = max(x.max() - x.min(), y.max() - y.min()) / 8
        ix, iy = np.floor((x - x.min()) / size).astype(int), np.floor((y - y.min()) / size).astype(int)
        v = es.genes(r.dataset, [gene])[gene].to_numpy()
        ref = pd.DataFrame({"ix": ix, "iy": iy, "v": v}).groupby(["ix", "iy"])["v"].agg(["size", "mean"])
        ok = int(bt["cells"].sum()) == len(o) and len(bt) == len(ref) and \
            np.allclose(np.sort(bt["value"].to_numpy()), np.sort(ref["mean"].to_numpy()), rtol=0, atol=1e-12)
        bc = pd.DataFrame(svc.dataset_spatial(r.dataset, max_points=10, bins=8)["rows"])
        lab = o["cell_type"].fillna("(none)").astype(str).to_numpy()
        modes = pd.DataFrame({"ix": ix, "iy": iy, "v": lab}).groupby(["ix", "iy"])["v"].agg(
            lambda z: (lambda c: c[c == c.max()].index.min())(z.value_counts()))   # ties: the first label
        ok = ok and sorted(bc["value"]) == sorted(modes.tolist())
        if not ok:
            bad_bins.append(r.dataset)
        q = svc.dataset_qc(r.dataset)
        direct = xenium_qc(folder / "manifest" / "data" / "xenium" / r.dataset)
        vals = {m["metric"]: m["value"] for m in q["metrics"]}
        if q["qc"] != direct["qc"] or q["reasons"] != direct["reasons"] or any(
                not (vals.get(k) == v or (v != v and vals.get(k) != vals.get(k))) for k, v in direct["metrics"].items()):
            bad_qc.append(r.dataset)
    res.add("the spatial view shows every cell once, at its object table position, with its cell type",
            not bad_pts, f"{len(t) - len(bad_pts)} of {len(t)} datasets", "all")
    res.add("colouring by a gene shows exactly the expression store's counts", not bad_gene,
            f"{len(t) - len(bad_gene)} of {len(t)} datasets", "all")
    res.add("binned views keep every cell, with each bin's mean value or most common type", not bad_bins,
            f"{len(t) - len(bad_bins)} of {len(t)} datasets", "all")
    res.add("the QC view equals Xenium QC (status, reasons, every metric)", not bad_qc,
            f"{len(t) - len(bad_qc)} of {len(t)} datasets", "all")
    errs = []
    imaging = next(d["id"] for d in cat.records("dataset") if d["modality"] != "xenium")
    for call in (lambda: svc.dataset_spatial(t.dataset.iloc[0], color="gene:NOT-A-GENE"),
                 lambda: svc.dataset_qc(imaging), lambda: svc.dataset_genes(imaging)):
        try:
            call()
            errs.append("no error")
        except ServiceError as e:
            errs.append(e.status)
    res.add("a gene off the panel, and QC or genes of a non-Xenium dataset, are refused with a reason",
            errs == [404, 404, 404], f"statuses {errs}", "404 each")
    res.add("every spatial view is a valid plot specification", not bad_spec, "; ".join(bad_spec[:3]) or "valid",
            "no problems")
    return res


CHECKS = {f.__name__: f for f in (xen01_adapter, xen02_expression_store, xen03_catalogue_checks, xen04_qc,
                                  xen05_pseudobulk, xen06_integration, xen08_release, xen10_mixed_panels,
                                  xen11_rna_protein, xen12_gui_views)}
