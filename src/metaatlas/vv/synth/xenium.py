"""The synthetic atlas, tier S4: Xenium sections for the synthetic donors (extension E1, E1.9).

`add(folder)` takes a folder written by `atlas.generate` and gives one region of each
donor a Xenium dataset. It writes the bundle, the manifest rows (datasets, files, panels) and
the truth.

- **Panels:** half the sections use a v1-sized panel (300 genes), the other half a 5K-sized
  one (5,000 genes; `XENIUM_5K_GENES`, smaller in quick mode). The two share their marker
  genes and part of the rest, so some genes are measured in only one family.
- **Layouts:** v1 sections are written in the older layout (`cells.csv.gz`, MEX matrix), 5K
  sections in the newer one (`cells.parquet`, `cell_feature_matrix.h5`, `transcripts.parquet`,
  `metrics_summary.csv`).
- **Cells:** drawn from the donor's true proportions, placed uniformly in a 1 mm square, each
  with a cell and nucleus area. Graph-based clusters equal the true types, numbered as 10x
  numbers clusters (1, 2, …), and the hierarchy maps them back.
- **Counts:** negative binomial (dispersion 10) around a mean per cell type × gene. Marker
  genes are high in their type. Each donor has a log-normal effect per gene (SD 0.1).
- **Planted effect:** `HAVCR1` (an injury marker) is ×3 in PT of AKI donors.
- **Controls:** negative-control probes and codewords at known low rates.
- **One poor section** (`POOR`), with a 20× control rate and 5× fewer counts, which Xenium QC
  must fail.

Truth: `truth/xenium.csv` (per dataset: donor, panel, layout, cells, poor),
`truth/xenium.json` (panels, rates, planted effect, genes per panel).

The file formats follow the plan's provisional description (`metaatlas.io.xenium`);
E1.0 checks them against real bundles.
"""
from __future__ import annotations

import csv
import gzip
import json
import shutil
from pathlib import Path

import numpy as np
import pandas as pd

from .atlas import CELL_TYPES

TYPES = list(CELL_TYPES)
MARKERS = {"LRP2": "PT", "UMOD": "PT", "HAVCR1": "PT", "NPHS1": "Podocyte", "PECAM1": "Endothelial",
           "CD68": "Macrophage", "SPP1": "Macrophage", "CD3E": "T cell", "PTPRC": ("Macrophage", "T cell"),
           "COL1A1": "Fibroblast"}
PLANTED = {"gene": "HAVCR1", "cell_type": "PT", "cohort": "AKI", "fold": 3.0}
V1_GENES, XENIUM_5K_GENES = 300, 5000
N_PROBES, N_CODEWORDS = 20, 40
PROBE_RATE, CODEWORD_RATE = 0.002, 0.001           # per cell per control feature
DISPERSION = 10.0
PIXEL_SIZE = 0.2125
RELEASE = "v21"
CELLS = (600, 1200)


def _symbols(n_needed):
    """Approved HGNC symbols (letters and digits only), in a fixed order, without the markers."""
    from ...ontology import Ontologies
    t = Ontologies().terms("HGNC") or {}
    pool = sorted(x.label for x in t.values() if not x.obsolete and x.label.isalnum() and x.label.isupper()
                  and x.label not in MARKERS)
    return pool[:n_needed]


def panels(quick=False):
    """The two synthetic panels: marker genes + others, overlapping in part."""
    n5k = 1000 if quick else XENIUM_5K_GENES
    others = _symbols(n5k + V1_GENES)
    markers = list(MARKERS)
    v1_rest = others[: V1_GENES - len(markers)]
    shared = v1_rest[len(v1_rest) // 2:]                       # half of v1's other genes are also on 5K
    k_rest = shared + others[V1_GENES: V1_GENES + n5k - len(markers) - len(shared)]
    return {"XEN-V1-KIDNEY": {"family": "xenium-v1", "name": "Synthetic Xenium v1 kidney panel",
                              "genes": markers + v1_rest},
            "XEN-PRIME-5K": {"family": "xenium-prime-5k", "name": "Synthetic Xenium Prime 5K panel",
                             "genes": markers + k_rest}}


def _ensembl(gene):
    """A stable, made-up Ensembl-style id per symbol (the synthetic panels' feature ids)."""
    import hashlib
    return f"ENSG{int(hashlib.sha256(gene.encode()).hexdigest(), 16) % 10**11:011d}"


def _gene_panel_json(genes):
    return {"payload": {"chemistry": "synthetic", "targets": [
        {"type": {"descriptor": "gene", "data": {"id": _ensembl(g), "name": g}}} for g in genes]}}


def _means(rng, genes):
    """Mean counts per cell for each cell type × gene."""
    base = rng.lognormal(np.log(0.15), 1.0, len(genes))
    mu = np.tile(base, (len(TYPES), 1))
    for j, g in enumerate(genes):
        want = MARKERS.get(g)
        if want is None:
            continue
        for t in ((want,) if isinstance(want, str) else want):
            mu[TYPES.index(t), j] = 6.0
    return mu


def _nb(rng, mu):
    shape = DISPERSION
    lam = rng.gamma(shape, mu / shape)
    return rng.poisson(lam)


def write_bundle(root, cells, counts, genes, layout, clusters, rng, poor=False, experiment=None):
    """Write one bundle: `cells` (cell_id, x, y, area, nucleus_area), `counts` (cells × genes,
    dense int), plus control features drawn here; `clusters` the graph-based cluster per cell."""
    import scipy.sparse as sp
    root = Path(root)
    root.mkdir(parents=True, exist_ok=True)
    n = len(cells)
    scale = 20.0 if poor else 1.0
    probes = rng.poisson(PROBE_RATE * scale, (n, N_PROBES))
    codewords = rng.poisson(CODEWORD_RATE * scale, (n, N_CODEWORDS))
    feats = ([(_ensembl(g), g, "Gene Expression") for g in genes]
             + [(f"NegControlProbe_{i:05d}", f"NegControlProbe_{i:05d}", "Negative Control Probe") for i in range(N_PROBES)]
             + [(f"NegControlCodeword_{i:04d}", f"NegControlCodeword_{i:04d}", "Negative Control Codeword")
                for i in range(N_CODEWORDS)])
    full = np.hstack([counts, probes, codewords]).astype(np.int64)
    tab = cells.copy()
    tab["transcript_counts"] = counts.sum(1)
    tab["control_probe_counts"] = probes.sum(1)
    tab["control_codeword_counts"] = codewords.sum(1)
    tab["unassigned_codeword_counts"] = 0
    tab["total_counts"] = full.sum(1)
    tab = tab.rename(columns={"x": "x_centroid", "y": "y_centroid", "area": "cell_area"})
    tab = tab[["cell_id", "x_centroid", "y_centroid", "transcript_counts", "control_probe_counts",
               "control_codeword_counts", "unassigned_codeword_counts", "total_counts", "cell_area", "nucleus_area"]]
    exp = {"major_version": 5 if layout == "xoa2" else 4, "pixel_size": PIXEL_SIZE,
           "analysis_sw_version": "xenium-3.0.0.0" if layout == "xoa2" else "xenium-1.9.0.0",
           "run_name": "synthetic", "region_name": root.name, "num_cells": n, **(experiment or {})}
    (root / "experiment.xenium").write_text(json.dumps(exp, indent=2), encoding="utf-8")
    (root / "gene_panel.json").write_text(json.dumps(_gene_panel_json(genes)), encoding="utf-8")
    cl = root / "analysis" / "clustering" / "gene_expression_graphclust"
    cl.mkdir(parents=True, exist_ok=True)
    pd.DataFrame({"Barcode": cells["cell_id"], "Cluster": clusters}).to_csv(cl / "clusters.csv", index=False)
    m = sp.csc_matrix(full.T)                                   # features × cells, as 10x stores it
    if layout == "xoa2":
        tab.to_parquet(root / "cells.parquet", index=False)
        import h5py
        with h5py.File(root / "cell_feature_matrix.h5", "w") as f:
            g = f.create_group("matrix")
            g.create_dataset("barcodes", data=np.array(cells["cell_id"], dtype="S"))
            g.create_dataset("data", data=m.data.astype(np.int32))
            g.create_dataset("indices", data=m.indices.astype(np.int64))
            g.create_dataset("indptr", data=m.indptr.astype(np.int64))
            g.create_dataset("shape", data=np.array(m.shape, dtype=np.int32))
            fg = g.create_group("features")
            fg.create_dataset("id", data=np.array([f[0] for f in feats], dtype="S"))
            fg.create_dataset("name", data=np.array([f[1] for f in feats], dtype="S"))
            fg.create_dataset("feature_type", data=np.array([f[2] for f in feats], dtype="S"))
            fg.create_dataset("genome", data=np.array(["Unknown"] * len(feats), dtype="S"))
        # a transcripts table (gene counts only), with qv and assignment, and the metrics summary
        rows = np.repeat(np.arange(n), counts.sum(1))
        qv = np.where(rng.random(len(rows)) < (0.6 if poor else 0.92), 30.0, 10.0)
        unassigned = int(round(len(rows) * (0.6 if poor else 0.1)))
        tx = pd.DataFrame({"cell_id": np.concatenate([cells["cell_id"].to_numpy()[rows], ["UNASSIGNED"] * unassigned]),
                           "qv": np.concatenate([qv, np.where(rng.random(unassigned) < (0.6 if poor else 0.92),
                                                              30.0, 10.0)])})
        tx.to_parquet(root / "transcripts.parquet", index=False)
        pd.DataFrame([{"num_cells_detected": n, "fraction_transcripts_assigned": len(rows) / (len(rows) + unassigned),
                       "median_transcripts_per_cell": float(np.median(counts.sum(1)))}]).to_csv(
            root / "metrics_summary.csv", index=False)
    else:
        with gzip.open(root / "cells.csv.gz", "wt", encoding="utf-8", newline="") as fh:
            tab.to_csv(fh, index=False)
        mex = root / "cell_feature_matrix"
        mex.mkdir(exist_ok=True)
        import io as _io

        from scipy.io import mmwrite
        buf = _io.BytesIO()
        mmwrite(buf, m.astype(np.int64))
        with gzip.open(mex / "matrix.mtx.gz", "wb") as fh:
            fh.write(buf.getvalue())
        with gzip.open(mex / "features.tsv.gz", "wt", encoding="utf-8", newline="") as fh:
            for f in feats:
                fh.write("\t".join(f) + "\n")
        with gzip.open(mex / "barcodes.tsv.gz", "wt", encoding="utf-8", newline="") as fh:
            for c in cells["cell_id"]:
                fh.write(f"{c}\n")


def _imaging_donor_effects(truth, info) -> dict:
    """The imaging truth's donor effect on each marker (S1, `truth/features.csv`), by gene and
    donor: the expected mean with the site and cohort factors divided out. S4 gives each
    marker gene the same donor effect in RNA, so donor-level RNA and protein are linked
    (E1.7, VV-XEN-11) and no cohort effect is added to RNA."""
    from types import SimpleNamespace

    from .atlas import BASE, expected_mean
    p = truth / "features.csv"
    if not p.exists():
        return {}
    f = pd.read_csv(p)
    spec = SimpleNamespace(cell_sigma=float(info["spec"].get("cell_sigma", 0.25)))
    out = {}
    for marker in (m for m in BASE if m != "DAPI"):
        part = f[f["marker"] == marker].drop_duplicates("donor")
        out[marker] = {r.donor: float(r.expected_mean / expected_mean(r.cell_type, marker, 1.0, r.site, r.cohort, spec))
                       for r in part.itertuples()}
    return out


def add(folder, seed=None, quick=None) -> dict:
    """Write tier S4 into an S1 folder: bundles, manifest rows (panels, datasets, files) and truth."""
    folder = Path(folder)
    man, truth = folder / "manifest", folder / "truth"
    info = json.loads((truth / "atlas.json").read_text(encoding="utf-8"))
    seed = int(info["spec"]["seed"]) if seed is None else seed
    donors = pd.read_csv(truth / "donors.csv").set_index("donor")
    if quick is None:
        quick = len(donors) <= 25
    rng = np.random.default_rng([seed, 4])
    pans = panels(quick)
    (man / "data" / "panels").mkdir(parents=True, exist_ok=True)
    for pid, p in pans.items():
        (man / "data" / "panels" / f"{pid}.json").write_text(json.dumps(_gene_panel_json(p["genes"])), encoding="utf-8")
    ds_truth = pd.read_csv(truth / "datasets.csv")
    regions = ds_truth.drop_duplicates("donor").set_index("donor")[["specimen", "region", "site"]]
    region_ids = pd.read_csv(man / "regions.csv").groupby("specimen")["id"].first()
    universe = list(dict.fromkeys(pans["XEN-V1-KIDNEY"]["genes"] + pans["XEN-PRIME-5K"]["genes"]))
    shared = _imaging_donor_effects(truth, info)      # gene -> donor -> the imaging donor effect (E1.7)
    mu = _means(rng, universe)
    gi = {g: i for i, g in enumerate(universe)}
    rows, files, truth_rows = [], [], []
    for k, (donor, r) in enumerate(donors.iterrows()):
        spec_id = regions.loc[donor, "specimen"]
        region = region_ids.get(spec_id)
        pid = "XEN-V1-KIDNEY" if k % 2 == 0 else "XEN-PRIME-5K"
        layout = "xoa1" if pid == "XEN-V1-KIDNEY" else "xoa2"
        poor = k == 1
        did = f"{spec_id}-xenium"
        genes = pans[pid]["genes"]
        n = int(rng.integers(*CELLS)) // (5 if quick else 1)
        p = np.array([r[t] for t in TYPES], float)
        types = rng.choice(len(TYPES), size=n, p=p / p.sum())
        donor_eff = rng.lognormal(0.0, 0.1, len(universe))
        for g, eff in shared.items():                   # the protein's donor effect, so RNA and protein agree
            if donor in eff and g in gi:
                donor_eff[gi[g]] = eff[donor]
        cols = [gi[g] for g in genes]
        m = mu[types][:, cols] * donor_eff[cols]
        if r["cohort"] == PLANTED["cohort"] and PLANTED["gene"] in genes:
            j = genes.index(PLANTED["gene"])
            m[types == TYPES.index(PLANTED["cell_type"]), j] *= PLANTED["fold"]
        if poor:
            m = m / 5.0
        counts = _nb(rng, m)
        cell_ids = [f"c{k:03d}{i:05d}-1" for i in range(n)]
        cells = pd.DataFrame({"cell_id": cell_ids, "x": rng.uniform(0, 1000, n), "y": rng.uniform(0, 1000, n),
                              "area": rng.lognormal(np.log(60), 0.3, n), "nucleus_area": rng.lognormal(np.log(25), 0.3, n)})
        clusters = types + 1
        bundle = man / "data" / "xenium" / did
        write_bundle(bundle, cells, counts, genes, layout, clusters, rng, poor=poor,
                     experiment={"panel_name": pans[pid]["name"]})
        pd.DataFrame({"cell_id": cell_ids, "cell_type": [TYPES[t] for t in types]}).to_csv(
            bundle / "truth_cell_types.csv", index=False)
        rows.append((did, spec_id, region, "xenium", "passed", None, PIXEL_SIZE, PIXEL_SIZE,
                     regions.loc[donor, "site"], "xenium-run-1", pid, RELEASE))
        files.append((did, f"data/xenium/{did}", "omics", "xenium"))
        truth_rows.append({"dataset": did, "donor": donor, "cohort": r["cohort"], "panel": pid, "layout": layout,
                           "cells": n, "poor": poor})
    # manifest: a panels sheet, the datasets (with the two new columns) and the files
    with open(man / "panels.csv", "w", newline="", encoding="utf-8") as f:
        w = csv.writer(f, lineterminator="\n")
        w.writerow(["id", "name", "family", "version", "vendor", "genes_file"])
        for pid, p in pans.items():
            w.writerow([pid, p["name"], p["family"], "1", "synthetic", f"data/panels/{pid}.json"])
    dsf = pd.read_csv(man / "datasets.csv", dtype=str, keep_default_na=False)
    for c in ("panel", "source_release"):
        if c not in dsf.columns:
            dsf[c] = ""
    new = pd.DataFrame(rows, columns=["id", "specimen", "region", "modality", "qc", "voxel_z_um", "voxel_y_um",
                                      "voxel_x_um", "batch.site", "batch.run", "panel", "source_release"]).astype(object)
    new = new.where(new.notna(), "")
    for c in dsf.columns:
        if c not in new.columns:
            new[c] = ""
    pd.concat([dsf, new[dsf.columns].astype(str)], ignore_index=True).to_csv(man / "datasets.csv", index=False,
                                                                              lineterminator="\n")
    with open(man / "files.csv", "a", newline="", encoding="utf-8") as f:
        csv.writer(f, lineterminator="\n").writerows(files)
    pd.DataFrame(truth_rows).to_csv(truth / "xenium.csv", index=False, lineterminator="\n")
    summary = {"seed": seed, "datasets": len(rows), "panels": {k: {"family": v["family"], "genes": len(v["genes"])}
                                                               for k, v in pans.items()},
               "shared_genes": sorted(set(pans["XEN-V1-KIDNEY"]["genes"]) & set(pans["XEN-PRIME-5K"]["genes"])),
               "planted": PLANTED, "shared_donor_effect_genes": sorted(shared), "probe_rate": PROBE_RATE, "codeword_rate": CODEWORD_RATE,
               "dispersion": DISPERSION, "release": RELEASE,
               "cluster_labels": {str(i + 1): t for i, t in enumerate(TYPES)}}
    (truth / "xenium.json").write_text(json.dumps(summary, indent=1) + "\n", encoding="utf-8")
    return summary


NEW_RELEASE = "v22"
NEW_SOFTWARE = "xenium-3.1.0.4"


def new_release(folder, release=NEW_RELEASE, drop_fraction=0.1) -> dict:
    """Turn an S4 folder (in place; copy it first) into the next atlas data release (E1.11):
    - one clean run is **re-processed**: newer analysis software, a tenth of its cells gone
      (stricter segmentation QC), two clusters merged, and `source_release` = `release`;
    - one run **disappears**: its dataset and file rows and its bundle are removed;
    - every other run is untouched (same files, same `source_release`).
    The truth is written to `truth/xenium_release.json`."""
    from ...io.xenium import Bundle
    folder = Path(folder)
    man, truth = folder / "manifest", folder / "truth"
    t = pd.read_csv(truth / "xenium.csv")
    clean = t[~t["poor"].astype(bool)]
    re_ds = str(clean[clean["layout"] == "xoa2"]["dataset"].iloc[0])
    gone = str(clean[clean["layout"] == "xoa1"]["dataset"].iloc[-1])
    rng = np.random.default_rng(int(json.loads((truth / "xenium.json").read_text(encoding="utf-8"))["seed"]) + 22)
    # re-process: read the bundle, drop cells, merge clusters 1 and 2, write it back
    root = man / "data" / "xenium" / re_ds
    b = Bundle.open(root)
    cells = b.cells()
    matrix, feats, barcodes = b.matrix()
    pos = pd.Series(np.arange(len(barcodes)), index=barcodes)
    ids = cells["cell_id"].astype(str).to_numpy()
    keep = rng.random(len(ids)) >= drop_fraction
    ids = ids[keep]
    gene_cols = np.flatnonzero(feats["type"].to_numpy() == "Gene Expression")
    counts = np.asarray(matrix.tocsr()[pos.reindex(ids).to_numpy()][:, gene_cols].todense())
    genes = list(feats["name"].to_numpy()[gene_cols])
    sub = cells[keep]
    new_cells = pd.DataFrame({"cell_id": ids, "x": sub["x_centroid"].to_numpy(float),
                              "y": sub["y_centroid"].to_numpy(float), "area": sub["cell_area"].to_numpy(float),
                              "nucleus_area": sub["nucleus_area"].to_numpy(float)})
    old_clusters = b.clusters("graphclust").reindex(ids).astype(int).to_numpy()
    new_clusters = np.where(old_clusters == 2, 1, old_clusters)
    truth_types = pd.read_csv(root / "truth_cell_types.csv", dtype=str).set_index("cell_id").loc[ids]
    exp = {k: v for k, v in b.experiment.items() if k not in ("analysis_sw_version", "num_cells")}
    layout = b.layout
    shutil.rmtree(root)
    write_bundle(root, new_cells, counts, genes, layout, new_clusters, rng,
                 experiment={**exp, "analysis_sw_version": NEW_SOFTWARE})
    truth_types.reset_index().to_csv(root / "truth_cell_types.csv", index=False)
    # the manifest: the re-processed run is from the new release; the dropped run is gone
    dsf = pd.read_csv(man / "datasets.csv", dtype=str, keep_default_na=False)
    dsf.loc[dsf["id"] == re_ds, "source_release"] = release
    dsf[dsf["id"] != gone].to_csv(man / "datasets.csv", index=False, lineterminator="\n")
    ff = pd.read_csv(man / "files.csv", dtype=str, keep_default_na=False)
    ff[ff["dataset"] != gone].to_csv(man / "files.csv", index=False, lineterminator="\n")
    shutil.rmtree(man / "data" / "xenium" / gone)
    out = {"release": release, "reprocessed": re_ds, "removed": gone, "software_before": b.experiment.get("analysis_sw_version"),
           "software_after": NEW_SOFTWARE, "cells_before": int(len(cells)), "cells_after": int(keep.sum()),
           "unchanged": sorted(set(t["dataset"]) - {re_ds, gone})}
    (truth / "xenium_release.json").write_text(json.dumps(out, indent=1) + "\n", encoding="utf-8")
    return out
