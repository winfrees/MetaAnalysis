"""Checks for the M2 requirements: dataset adapters and the object store (VV-IO-01 to 05).

The adapters read tables that the real IBIF napari and vtea-core code wrote when measuring
the synthetic scene (fixtures from scripts/make_adapter_fixtures.py). The expected values
are computed from the scene's labels and image with NumPy only (`synth.objects.truth`).
"""
from __future__ import annotations

import csv
import json
import shutil
from importlib import resources
from pathlib import Path

import numpy as np
import pandas as pd

from ...io import AdapterError
from ...objects import ObjectStore
from ..synth import objects as scene_mod
from . import Context, Result

RTOL = 1e-9
REAGENTS = [("DAPI", "stain", "DAPI", "", "CHEBI:51231", ""), ("aCD68", "antibody", "anti-CD68", "RRID:AB_10900002", "", "KP1"),
            ("aCD3", "antibody", "anti-CD3", "RRID:AB_10900003", "", "UCHT1")]
TARGETS = {"DAPI": ("DAPI", None), "CD68": ("aCD68", "CD68"), "CD3": ("aCD3", "CD3E")}  # reagent, gene
OMICS_TYPES = {"PT": "CL:0002306", "Podocyte": "CL:0000653", "Macrophage": "CL:0000235", "T cell": "CL:0000084"}
GENES = ("LRP2", "NPHS1", "CD68", "CD3E", "PTPRC")


def fixtures() -> Path:
    return Path(str(resources.files("metaatlas.vv").joinpath("fixtures", "adapters")))


def _close(a, b, rtol=RTOL):
    a, b = np.asarray(a, float), np.asarray(b, float)
    return a.shape == b.shape and bool(np.allclose(a, b, rtol=rtol, atol=1e-9, equal_nan=True))


# ---- the test atlas: one dataset per fixture ------------------------------------------


def _write(path, header, rows):
    with open(path, "w", newline="", encoding="utf-8") as f:
        w = csv.writer(f, lineterminator="\n")
        w.writerow(header)
        w.writerows(rows)


def _permuted_tables(files: Path):
    """Channel order C, CD68, CD3 -> CD3, DAPI, CD68: vtea channel indices and IBIF column
    order and layer names change; the markers do not."""
    perm = {0: 1, 1: 2, 2: 0}  # old index -> new index
    v = pd.read_csv(files / "vtea" / "objects.csv")
    ren = {}
    for c in v.columns:
        if "_ch" in c:
            base, idx = c.rsplit("_ch", 1)
            ren[c] = f"{base}_ch{perm[int(idx)]}"
    v = v.rename(columns=ren)
    v = v[[c for c in v.columns if "_ch" not in c] + sorted((c for c in v.columns if "_ch" in c), reverse=True)]
    v.to_csv(files / "vtea" / "permuted.csv", index=False)
    d = pd.read_csv(files / "vtea" / "objects.dictionary.csv")
    d["column"] = d["column"].map(lambda c: ren.get(c, c))
    d["channel"] = d["channel"].map(lambda c: perm[int(c)] if pd.notna(c) else c)
    d.to_csv(files / "vtea" / "permuted.dictionary.csv", index=False)
    n = pd.read_csv(files / "ibif" / "nuclei.csv")
    n = n.rename(columns={c: c.replace("scene ", "B-run ") for c in n.columns})
    cols = [c for c in n.columns if "B-run" not in c]
    n = n[cols + sorted((c for c in n.columns if "B-run" in c), reverse=True)]
    n.to_csv(files / "ibif" / "permuted.csv", index=False)
    return perm


def _generic_tables(files: Path):
    """The nuclei truth (T = 0) as a plain table in nm and in mm, with a column map."""
    nuclei, _, image = _scene()
    tr = scene_mod.truth(nuclei, image[0])
    maps = {}
    for unit, f_len, f_vol in (("nm", 1e3, 1e9), ("mm", 1e-3, 1e-9)):
        t = pd.DataFrame({"Object": tr["label"],
                          f"X ({unit})": tr["centroid_x_um"] * f_len, f"Y ({unit})": tr["centroid_y_um"] * f_len,
                          f"Z ({unit})": tr["centroid_z_um"] * f_len, f"Volume ({unit}3)": tr["volume_um3"] * f_vol,
                          "CD68: Mean": tr["CD68 mean"]})
        (files / "generic").mkdir(exist_ok=True)
        t.to_csv(files / "generic" / f"{unit}.csv", index=False)
        maps[unit] = {"Object": {"role": "object_id"},
                      **{f"{a.upper()} ({unit})": {"role": "centroid", "axis": a, "unit": unit} for a in "xyz"},
                      f"Volume ({unit}3)": {"role": "size", "unit": f"{unit}3"},
                      "CD68: Mean": {"role": "feature", "kind": "intensity", "channel": "CD68", "stat": "mean"}}
    return maps


def _omics(files: Path):
    """An AnnData file and a SpatialData store with known obs, coordinates and genes."""
    import anndata
    rng = np.random.default_rng(11)
    n = 120
    types = rng.choice(list(OMICS_TYPES), size=n)
    X = rng.poisson(3, size=(n, len(GENES))).astype(np.float32)
    obs = pd.DataFrame({"cell_type": pd.Categorical(types),
                        "cell_type_ontology_term_id": [OMICS_TYPES[t] for t in types],
                        "n_genes_by_counts": rng.integers(200, 4000, n), "total_counts": rng.integers(500, 20000, n),
                        "pct_counts_mt": rng.uniform(0, 10, n), "cell_id": np.arange(1, n + 1)},
                       index=[f"cell-{i:04d}" for i in range(n)])
    var = pd.DataFrame({"feature_name": list(GENES)}, index=[f"ENSG{i:011d}" for i in range(len(GENES))])
    ad = anndata.AnnData(X=X, obs=obs, var=var)
    ad.obsm["spatial"] = np.column_stack([rng.uniform(0, 5000, n), rng.uniform(0, 5000, n)])
    ad.write_h5ad(files / "cells.h5ad")
    import zarr
    root = files / "sample.zarr"
    g = zarr.open_group(str(root), mode="w")
    g.create_group("tables")
    sd = ad.copy()
    sd.uns["spatialdata_attrs"] = {"region": "cells", "region_key": "region", "instance_key": "cell_id"}
    sd.write_zarr(root / "tables" / "table")
    return ad


def _scene():
    with np.load(fixtures() / "scene.npz") as z:
        return z["nuclei"], z["cells"], z["image"]


DATASETS = [
    # id, modality, voxel (z, y, x) or None, file, format, channels: list of (index, name, marker key)
    ("ibif-nuclei", "3d-cytometry", True, "ibif/nuclei.csv", "ibif-table", "ibif"),
    ("ibif-px", "3d-cytometry", True, "ibif/nuclei_px.csv", "ibif-table", "ibif"),
    ("ibif-px-novoxel", "3d-cytometry", False, "ibif/nuclei_px.csv", "ibif-table", "ibif"),
    ("ibif-joined", "3d-cytometry", True, "ibif/all_objects.csv", "ibif-table", "ibif"),
    ("ibif-typed", "3d-cytometry", True, "ibif/typed.csv", "ibif-table", "ibif"),
    ("ibif-workspace", "3d-cytometry", True, "ibif/sample.ibif", "ibif-workspace", "ibif"),
    ("ibif-permuted", "3d-cytometry", True, "ibif/permuted.csv", "ibif-table", "ibif-perm"),
    ("vtea-csv", "3d-cytometry", True, "vtea/objects.csv", "vtea-table", "vtea"),
    ("vtea-parquet", "3d-cytometry", True, "vtea/objects.parquet", "vtea-table", "vtea"),
    ("vtea-permuted", "3d-cytometry", True, "vtea/permuted.csv", "vtea-table", "vtea-perm"),
    ("generic-nm", "multiplex-if", True, "generic/nm.csv", "table", "generic"),
    ("generic-mm", "multiplex-if", True, "generic/mm.csv", "table", "generic"),
    ("omics-h5ad", "snrnaseq", False, "cells.h5ad", "anndata", None),
    ("omics-zarr", "visium", False, "sample.zarr", "spatialdata", None),
]


def _channels(kind):
    names = list(scene_mod.CHANNELS)
    if kind == "ibif":
        return [(i, f"scene {n}", n) for i, n in enumerate(names)]  # layer names start with the file
    if kind == "ibif-perm":
        return [(i, n, n) for i, n in enumerate(["CD3", "DAPI", "CD68"])]  # another order, short names
    if kind == "vtea":
        return [(i, n, n) for i, n in enumerate(names)]
    if kind == "vtea-perm":
        return [(1, "DAPI", "DAPI"), (2, "CD68", "CD68"), (0, "CD3", "CD3")]
    if kind == "generic":
        return [(0, "CD68", "CD68")]
    return []


def build(ctx: Context, name: str, with_omics=True):
    """A catalogue holding one dataset per adapter fixture; returns (catalog, files folder)."""
    work = ctx.scratch(f"io-{name}")
    files = work / "manifest"
    shutil.copytree(fixtures(), files)
    _permuted_tables(files)
    maps = _generic_tables(files)
    (files / "maps.json").write_text(json.dumps(maps), encoding="utf-8", newline="\n")
    have_omics = False
    if with_omics:
        try:
            _omics(files)
            have_omics = True
        except ImportError:
            pass
    rows = [d for d in DATASETS if have_omics or not d[0].startswith("omics")]
    _write(files / "atlas.csv", ["id", "name"], [["io-fixtures", "Adapter fixtures"]])
    _write(files / "donors.csv", ["id", "site"], [["D1", "S"]])
    _write(files / "specimens.csv", ["id", "donor", "type"], [["S1", "D1", "biopsy"]])
    _write(files / "regions.csv", ["id", "specimen", "uberon"], [["R1", "S1", "UBERON:0001225"]])
    z, y, x = scene_mod.SPACING
    _write(files / "datasets.csv", ["id", "specimen", "region", "modality", "voxel_z_um", "voxel_y_um", "voxel_x_um"],
           [[d[0], "S1", "R1", d[1], *((z, y, x) if d[2] else ("", "", ""))] for d in rows])
    _write(files / "files.csv", ["dataset", "path", "role", "format"],
           [[d[0], d[3], "workspace" if d[4] == "ibif-workspace" else ("omics" if d[0].startswith("omics") else "table"), d[4]]
            for d in rows])
    _write(files / "reagents.csv", ["id", "type", "name", "rrid", "chebi", "clone"], REAGENTS)
    from ...ontology import Ontologies
    onto = Ontologies()
    ch_rows = []
    for d in rows:
        for idx, nm, key in _channels(d[5]):
            reagent, gene = TARGETS[key]
            ch_rows.append([d[0], idx, nm, reagent, onto.gene_symbol(gene) if gene else "", key])
    _write(files / "channels.csv", ["dataset", "index", "name", "reagent", "target_hgnc", "marker"], ch_rows)
    cat = ctx.new_catalog(f"io-{name}")
    with open(cat.store_dir / "rrid_cache.tsv", "a", encoding="utf-8") as f:
        f.write("RRID:AB_10900002\tanti-CD68\nRRID:AB_10900003\tanti-CD3\n")
    rep = cat.import_manifest(files)
    if not rep.ok:
        raise RuntimeError("the fixture manifest does not import: " + "; ".join(map(str, rep.errors[:5])))
    return cat, files, have_omics


def ingest_all(cat, files):
    store = ObjectStore.of(cat)
    maps = json.loads((files / "maps.json").read_text(encoding="utf-8"))
    results = {}
    for d in DATASETS:
        if d[0] not in {x["id"] for x in cat.records("dataset")}:
            continue
        opts = {}
        if d[0].startswith("generic"):
            opts = {"columns": maps[d[0].split("-")[1]], "objects": "nuclei", "ndim": 3}
        if d[0].startswith("vtea") or d[0] in ("ibif-nuclei", "ibif-px", "ibif-px-novoxel", "ibif-permuted"):
            opts.setdefault("objects", "nuclei")
        if d[0] == "omics-h5ad":
            opts = {"genes": list(GENES)}
        r = store.ingest(cat, [d[0]], opts)[0]
        results[d[0]] = r
    return store, results


def _truths():
    nuclei, cells, image = _scene()
    nt = pd.concat([scene_mod.truth(nuclei, image[t], t=t) for t in (0, 1)], ignore_index=True)
    ct = pd.concat([scene_mod.truth(cells, image[t], t=t) for t in (0, 1)], ignore_index=True)
    return nt, ct


STATS = ("mean", "median", "min", "max", "std", "sum")


def _compare_objects(frame, truth, objects, core=True, stats=STATS, with_t=True):
    """Rows of (quantity, matches) comparing a normalised table with the truth."""
    keys = ["object_id", "t"] if with_t else ["object_id"]
    f = frame.sort_values(keys).reset_index(drop=True)
    tr = truth.sort_values(["label", "T"] if with_t else ["label"]).reset_index(drop=True)
    out = [("object IDs", list(f["object_id"]) == list(tr["label"]))]
    if with_t:
        out.append(("time points", list(f["t"]) == list(tr["T"])))
    if core:
        out += [("volume (µm³)", _close(f["volume_um3"], tr["volume_um3"]))]
        out += [(f"centroid {a.upper()} (µm)", _close(f[f"centroid_{a}_um"], tr[f"centroid_{a}_um"])) for a in "zyx"]
    else:
        out += [("volume (µm³)", _close(f[f"{objects}: volume (µm³)"], tr["volume_um3"]))]
    for ch in scene_mod.CHANNELS:
        for s in stats:
            col = f"{objects}: {ch} {s}"
            out.append((col, col in f.columns and _close(f[col], tr[f"{ch} {s}"])))
    return out


# ---- VV-IO-01 -------------------------------------------------------------------------


def io01_ibif(ctx: Context) -> Result:
    res = Result()
    cat, files, _ = build(ctx, "io01", with_omics=False)
    store, results = ingest_all(cat, files)
    nt, ct = _truths()
    rows = []
    a = store.read("ibif-nuclei")
    rows += [("nuclei table", q, ok) for q, ok in _compare_objects(a, nt, "nuclei")]
    j = store.read("ibif-joined")
    rows += [("joined table: nuclei", q, ok) for q, ok in _compare_objects(j, nt, "nuclei")]
    rows += [("joined table: cells", q, ok) for q, ok in _compare_objects(j, ct, "cells", core=False)]
    table = pd.DataFrame(rows, columns=["table", "quantity", "matches"])
    res.tables["io01_values"] = table
    res.add("sizes, centroids and every intensity statistic equal the truth (rel. 1e-9)", table.matches.all(),
            f"{int(table.matches.sum())} of {len(table)}", "100%")

    typed = store.read("ibif-typed").sort_values(["object_id", "t"]).reset_index(drop=True)
    cv = ct.sort_values(["label", "T"]).reset_index(drop=True)
    want = scene_mod.phenotype(cv)
    ok_types = list(typed["cell_type"]) == list(want) and set(typed["cell_type_source"]) == {"ibif-napari phenotype"}
    levels = all(c in typed.columns for c in ("nuclei: phenotype path", "nuclei: phenotype level 1", "nuclei: CD68 bright"))
    res.add("the typed table's phenotypes become cell types; levels and gates are kept",
            ok_types and levels, f"cell types match: {ok_types}; level and gate columns: {levels}", "True / True")

    w = store.read("ibif-workspace")
    same = _frames_equal(w, j)
    meta = store.meta("ibif-workspace")
    res.add("a workspace gives the same table as its exported joined table, and records itself for napari",
            same and meta["napari"] and meta["napari"].endswith("sample.ibif"),
            f"same: {same}; napari: {Path(meta['napari']).name if meta['napari'] else None}", "True; sample.ibif")
    dictionary = store.read("ibif-joined", dictionary=True)
    inten = dictionary[dictionary.kind == "intensity"]
    mapped = bool(inten["mapped"].all()) and set(inten["marker"]) == set(scene_mod.CHANNELS)
    res.add("every channel is matched to its channel record and named by marker", mapped,
            f"{int(inten['mapped'].sum())} of {len(inten)} mapped; markers {sorted(set(inten['marker']))}",
            f"all; {sorted(scene_mod.CHANNELS)}")
    failed = {k: r.message for k, r in results.items() if r.status == "failed" and k != "ibif-px-novoxel"}
    res.add("every IBIF fixture ingests", not failed, failed or "all written", "all written")
    return res


def _frames_equal(a, b):
    a = a.drop(columns=["dataset_id"]).sort_values(["object_id", "t"]).reset_index(drop=True)
    b = b.drop(columns=["dataset_id"]).sort_values(["object_id", "t"]).reset_index(drop=True)
    if list(a.columns) != list(b.columns):
        return False
    try:
        pd.testing.assert_frame_equal(a, b, check_dtype=False, rtol=RTOL)
        return True
    except AssertionError:
        return False


# ---- VV-IO-02 -------------------------------------------------------------------------


def io02_vtea(ctx: Context) -> Result:
    res = Result()
    cat, files, _ = build(ctx, "io02", with_omics=False)
    store, results = ingest_all(cat, files)
    nuclei, _, image = _scene()
    tr = scene_mod.truth(nuclei, image[0])
    v = store.read("vtea-csv")
    # vtea-core measures mean, min, max, sum and the sample standard deviation (ddof = 1)
    rows = _compare_objects(v, tr, "nuclei", stats=("mean", "min", "max", "sum"), with_t=False)
    vox = pd.read_csv(files / "vtea" / "objects.csv")
    n = vox["count"].to_numpy(float)
    tr_sorted = tr.sort_values("label").reset_index(drop=True)
    vs = v.sort_values("object_id").reset_index(drop=True)
    for ch in scene_mod.CHANNELS:
        sample_sd = tr_sorted[f"{ch} std"] * np.sqrt(n / (n - 1))
        rows.append((f"nuclei: {ch} std (sample)", _close(vs[f"nuclei: {ch} std"], sample_sd)))
    rows.append(("voxels", _close(vs["nuclei: voxels"], tr_sorted["voxels"])))
    table = pd.DataFrame(rows, columns=["quantity", "matches"])
    res.tables["io02_values"] = table
    res.add("centroids, volume and intensities equal the truth (rel. 1e-9)", table.matches.all(),
            f"{int(table.matches.sum())} of {len(table)}", "100%")
    d = pd.read_csv(files / "vtea" / "objects.dictionary.csv")
    ours = store.read("vtea-csv", dictionary=True)
    traced = set(d["column"]) <= set(ours["source_column"].dropna()) | {"object_id"} | \
        {c for c in d["column"] if c.startswith("centroid-") or c == "volume"}
    inten = ours[ours.kind == "intensity"]
    by_src = dict(zip(d["column"], d["channel"], strict=True))
    ch_ok = all(int(row.channel_index) == int(by_src[row.source_column]) for row in inten.itertuples())
    res.add("every vtea-core column is traced in the dictionary, with its channel index",
            traced and ch_ok and len(inten) == int(d["kind"].eq("intensity").sum()),
            f"traced: {traced}; channel indices agree: {ch_ok}; {len(inten)} intensity columns",
            f"True; True; {int(d['kind'].eq('intensity').sum())}")
    res.add("CSV and Parquet exports give the same table", _frames_equal(v.assign(t=0), store.read("vtea-parquet").assign(t=0)),
            "", "identical")
    return res


# ---- VV-IO-03 -------------------------------------------------------------------------


def io03_omics(ctx: Context) -> Result:
    res = Result()
    try:
        import anndata  # noqa: F401
    except ImportError:
        raise RuntimeError('needs the anndata package: pip install "metaatlas[omics]"') from None
    cat, files, _ = build(ctx, "io03")
    store, results = ingest_all(cat, files)
    failed = {k: r.message for k, r in results.items() if k.startswith("omics") and r.status != "written"}
    res.add("both omics datasets ingest", not failed, failed or "written", "written")
    import anndata as ad_mod
    ad = ad_mod.read_h5ad(files / "cells.h5ad")
    for name in ("omics-h5ad", "omics-zarr"):
        o = store.read(name)
        o = o.set_index("nuclei: obs_name" if "nuclei: obs_name" in o.columns else "cells: obs_name")
        o = o.loc[list(map(str, ad.obs_names))]
        checks = {
            "cell type": list(o["cell_type"]) == list(map(str, ad.obs["cell_type"])),
            "CL term": list(o["cell_type_cl"]) == list(ad.obs["cell_type_ontology_term_id"]),
            "QC": all(_close(o[f"cells: {q}"], ad.obs[q]) for q in ("n_genes_by_counts", "total_counts", "pct_counts_mt")),
            "x, y (µm)": _close(o["centroid_x_um"], ad.obsm["spatial"][:, 0]) and _close(o["centroid_y_um"], ad.obsm["spatial"][:, 1]),
        }
        if name == "omics-h5ad":
            X = np.asarray(ad.X)
            checks["genes"] = all(_close(o[f"rna: {g} expression"], X[:, i]) for i, g in enumerate(GENES))
        else:
            checks["instance IDs"] = list(o["object_id"]) == list(ad.obs["cell_id"])
        res.tables[f"io03_{name}"] = pd.DataFrame(list(checks.items()), columns=["quantity", "matches"])
        res.add(f"{name}: " + ", ".join(checks) + " identical to the source", all(checks.values()),
                ", ".join(k for k, ok in checks.items() if not ok) or "all identical", "all identical")
    return res


# ---- VV-IO-04 -------------------------------------------------------------------------


def io04_markers(ctx: Context) -> Result:
    res = Result()
    cat, files, _ = build(ctx, "io04", with_omics=False)
    store, _ = ingest_all(cat, files)
    pairs = [("ibif-nuclei", "ibif-permuted"), ("vtea-csv", "vtea-permuted")]
    for a, b in pairs:
        fa, fb = store.read(a), store.read(b)
        if "t" in fa and fa["t"].isna().all():
            fa, fb = fa.assign(t=0), fb.assign(t=0)
        same = _frames_equal(fa, fb)
        res.add(f"{a} and {b} (channels in another order) give identical tables", same,
                f"{len(fa.columns)} / {len(fb.columns)} columns, identical: {same}", "identical")
    return res


# ---- VV-IO-05 -------------------------------------------------------------------------


def io05_units(ctx: Context) -> Result:
    res = Result()
    cat, files, _ = build(ctx, "io05", with_omics=False)
    store, results = ingest_all(cat, files)
    um, px = store.read("ibif-nuclei"), store.read("ibif-px")
    cols = ["centroid_z_um", "centroid_y_um", "centroid_x_um", "volume_um3"]
    ok = all(_close(um[c], px[c]) for c in cols)
    res.add("an IBIF table in px gives the same µm values as one in µm", ok, ok, True)
    # An equivalent diameter in px on anisotropic voxels has no single factor to µm: it must stay
    # labelled px, while the µm one must equal the diameter of the sphere of the object's volume.
    d_um = um["nuclei: equivalent diameter (µm)"]
    sphere = np.cbrt(6 * um["volume_um3"] / np.pi)
    kept = "nuclei: equivalent diameter (px)" in px.columns and "nuclei: equivalent diameter (µm)" not in px.columns
    res.add("a px length on anisotropic voxels stays in px; the µm one matches the object's volume",
            kept and _close(d_um, sphere), f"kept in px: {kept}; µm diameter = sphere diameter: {_close(d_um, sphere)}",
            "True; True")
    g = {u: store.read(f"generic-{u}").sort_values("object_id").reset_index(drop=True) for u in ("nm", "mm")}
    ref = um[um["t"] == 0].sort_values("object_id").reset_index(drop=True)
    gcols = ["centroid_z_um", "centroid_y_um", "centroid_x_um", "volume_um3"]
    okg = all(_close(g[u][c], ref[c]) for u in g for c in gcols)
    res.add("tables in nm and mm give the same µm values", okg, okg, True)
    r = results["ibif-px-novoxel"]
    res.add("a table in px from a dataset with no voxel size is refused", r.status == "failed" and "voxel" in r.message,
            f"{r.status}: {r.message[:80]}", "failed, naming the voxel size")
    return res


CHECKS = {f.__name__: f for f in (io01_ibif, io02_vtea, io03_omics, io04_markers, io05_units)}
__all__ = ["CHECKS", "AdapterError", "build", "ingest_all"]
