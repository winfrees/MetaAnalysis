"""Checks for extension E1 (Xenium): VV-XEN-01 to 04 and 10.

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
    return res


CHECKS = {f.__name__: f for f in (xen01_adapter, xen02_expression_store, xen03_catalogue_checks, xen04_qc,
                                  xen10_mixed_panels)}
