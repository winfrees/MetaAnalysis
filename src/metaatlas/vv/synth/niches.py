"""The synthetic atlas, niche tier (extension E3, task E3.9): imaging sections laid out in planted
tissue niches, for the window engine and the niche analyses.

`add(folder)` takes a folder written by `atlas.generate` and gives each donor two imaging
datasets on one region of theirs:
- `<specimen>-niche2d`: a multiplex IF section, 1 mm × 1 mm;
- `<specimen>-niche3d`: a 3D cytometry volume, 1 mm × 1 mm × 50 µm (the usual thickness, §0
  of the plan).

**Layout.** Each field is cut into Voronoi patches around seeds (about one per 200 µm square).
Each patch is one **niche type**, drawn from the donor's niche proportions. Cells are uniform in
space at a fixed density, so a niche's share of cells is its share of area. Each cell's type is
drawn from its niche's composition.

| Niche | Composition (PT, Podocyte, Endothelial, Macrophage, T cell, Fibroblast) |
|---|---|
| healthy cortex | 0.70, 0, 0.15, 0.04, 0.01, 0.10 |
| glomerular | 0, 0.45, 0.45, 0.05, 0, 0.05 |
| injury | 0.45, 0, 0.05, 0.30, 0.15, 0.05 |
| fibrotic | 0.10, 0, 0.10, 0.15, 0.05, 0.60 |

**Planted effects:** the injury niche is ×1.5 in AKI, and the fibrotic niche ×1.5 in CKD
(before renormalising). Donors vary around their cohort's proportions (Dirichlet, concentration
60). T cells in healthy cortex are the rare type of the thickness check (VV-NBH-11).

Truth: `truth/niches.json` (the parameters), `truth/niche_donors.csv` (per donor, the planted
and the realised niche proportions), `truth/niches/<dataset>.csv` (each cell's niche).
"""
from __future__ import annotations

import csv
import json
from pathlib import Path

import numpy as np
import pandas as pd

from .atlas import CELL_TYPES

TYPES = list(CELL_TYPES)
NICHES = {
    "healthy cortex": [0.70, 0.0, 0.15, 0.04, 0.01, 0.10],
    "glomerular": [0.0, 0.45, 0.45, 0.05, 0.0, 0.05],
    "injury": [0.45, 0.0, 0.05, 0.30, 0.15, 0.05],
    "fibrotic": [0.10, 0.0, 0.10, 0.15, 0.05, 0.60],
}
BASE = {"healthy cortex": 0.55, "glomerular": 0.15, "injury": 0.15, "fibrotic": 0.15}
EFFECTS = {"AKI": {"injury": 1.5}, "CKD": {"fibrotic": 1.5}}
CONCENTRATION = 60.0
FIELD_UM = 1000.0
DEPTH_UM = 50.0
SEED_SPACING_UM = 200.0
DENSITY_2D = 1 / 400.0           # cells per µm² (about one per 20 µm square)
DENSITY_3D = 1 / 8000.0          # cells per µm³ (about one per 20 µm cube)
QUICK_FIELD_UM = 600.0


def cohort_proportions(cohort) -> dict:
    p = {k: v * EFFECTS.get(cohort, {}).get(k, 1.0) for k, v in BASE.items()}
    s = sum(p.values())
    return {k: v / s for k, v in p.items()}


def layout(rng, field, props, three_d=False):
    """Cells of one field: x, y (z), niche, cell type."""
    names = list(NICHES)
    n_seeds = max(4, rng.poisson((field / SEED_SPACING_UM) ** 2))
    seeds = rng.uniform(0, field, (n_seeds, 2))
    seed_niche = rng.choice(len(names), n_seeds, p=[props[k] for k in names])
    volume = field * field * (DEPTH_UM if three_d else 1.0)
    n = rng.poisson(volume * (DENSITY_3D if three_d else DENSITY_2D))
    xy = rng.uniform(0, field, (n, 2))
    from scipy.spatial import cKDTree
    _, nearest = cKDTree(seeds).query(xy)
    niche = seed_niche[nearest]
    comp = np.array([NICHES[k] for k in names])
    u = rng.random(n)
    cum = np.cumsum(comp[niche], axis=1)
    types = (u[:, None] > cum).sum(1)
    out = pd.DataFrame({"x": xy[:, 0], "y": xy[:, 1], "niche": np.array(names)[niche],
                        "type": np.array(TYPES)[np.minimum(types, len(TYPES) - 1)]})
    if three_d:
        out["z"] = rng.uniform(0, DEPTH_UM, n)
    return out


def add(folder, seed=None, quick=None) -> dict:
    """Write the niche tier into an S1 folder: object tables, manifest rows and truth."""
    folder = Path(folder)
    man, truth = folder / "manifest", folder / "truth"
    info = json.loads((truth / "atlas.json").read_text(encoding="utf-8"))
    seed = int(info["spec"]["seed"]) if seed is None else seed
    donors = pd.read_csv(truth / "donors.csv").set_index("donor")
    if quick is None:
        quick = len(donors) <= 25
    field = QUICK_FIELD_UM if quick else FIELD_UM
    rng = np.random.default_rng([seed, 9])
    ds_truth = pd.read_csv(truth / "datasets.csv")
    regions = ds_truth.drop_duplicates("donor").set_index("donor")[["specimen", "region", "site"]]
    (man / "data" / "niches").mkdir(parents=True, exist_ok=True)
    (truth / "niches").mkdir(parents=True, exist_ok=True)
    rows, files, donor_rows, n_cells = [], [], [], 0
    for donor, r in donors.iterrows():
        spec_id, region, site = regions.loc[donor, ["specimen", "region", "site"]]
        planted = cohort_proportions(r["cohort"])
        names = list(NICHES)
        props = dict(zip(names, rng.dirichlet([planted[k] * CONCENTRATION for k in names]), strict=True))
        for kind, three_d in (("niche2d", False), ("niche3d", True)):
            did = f"{spec_id}-{kind}"
            cells = layout(rng, field, props, three_d)
            n = len(cells)
            n_cells += n
            tab = pd.DataFrame({"label": np.arange(1, n + 1)})
            if three_d:
                tab["volume (µm³)"] = rng.lognormal(np.log(600.0), 0.3, n)
                tab["centroid Z (µm)"] = cells["z"].to_numpy()
            else:
                tab["area (µm²)"] = rng.lognormal(np.log(90.0), 0.3, n)
            tab["centroid Y (µm)"] = cells["y"].to_numpy()
            tab["centroid X (µm)"] = cells["x"].to_numpy()
            tab["phenotype"] = cells["type"].to_numpy()
            rel = f"data/niches/{did}.objects.csv"
            tab.to_csv(man / rel, index=False, lineterminator="\n", float_format="%.4f")
            pd.DataFrame({"label": tab["label"], "niche": cells["niche"]}).to_csv(
                truth / "niches" / f"{did}.csv", index=False, lineterminator="\n")
            modality = "3d-cytometry" if three_d else "multiplex-if"
            rows.append((did, spec_id, region, modality, "passed", "1.0" if three_d else "", "0.5", "0.5", site,
                         "niche-run-1"))
            files.append((did, rel, "table", "ibif-table"))
            realised = cells["niche"].value_counts(normalize=True)
            for k in names:
                donor_rows.append({"dataset": did, "donor": donor, "cohort": r["cohort"], "niche": k,
                                   "planted": planted[k], "donor_proportion": props[k],
                                   "realised": float(realised.get(k, 0.0)), "three_d": three_d, "cells": n})
    dsf = pd.read_csv(man / "datasets.csv", dtype=str, keep_default_na=False)
    new = pd.DataFrame(rows, columns=["id", "specimen", "region", "modality", "qc", "voxel_z_um", "voxel_y_um",
                                      "voxel_x_um", "batch.site", "batch.run"])
    for c in dsf.columns:
        if c not in new.columns:
            new[c] = ""
    pd.concat([dsf, new[dsf.columns].astype(str)], ignore_index=True).to_csv(man / "datasets.csv", index=False,
                                                                              lineterminator="\n")
    with open(man / "files.csv", "a", newline="", encoding="utf-8") as f:
        csv.writer(f, lineterminator="\n").writerows(files)
    pd.DataFrame(donor_rows).to_csv(truth / "niche_donors.csv", index=False, lineterminator="\n")
    summary = {"seed": seed, "datasets": len(rows), "cells": n_cells, "field_um": field, "depth_um": DEPTH_UM,
               "seed_spacing_um": SEED_SPACING_UM, "density_2d": DENSITY_2D, "density_3d": DENSITY_3D,
               "types": TYPES, "niches": NICHES, "base": BASE, "effects": EFFECTS, "concentration": CONCENTRATION}
    (truth / "niches.json").write_text(json.dumps(summary, indent=1) + "\n", encoding="utf-8")
    return summary
