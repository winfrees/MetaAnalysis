"""Synthetic adjacent sections (extension E3, E3.11; VV-NBH-10 and VV-NBH-14).

`add(folder)` gives every Visium section of tier S3b an adjacent multiplex-IF section of the
same specimen, linked in the manifest (`adjacent`, `adjacent_distance_um`).

**The tissue.** The same niche layout as the Visium section (each new cell takes the niche of
the nearest cell of the Visium section, so the Voronoi patches continue), with new cells drawn
uniformly at the niche tier's 2D density and typed from their niche's composition: the two
sections differ by sampling, as real neighbouring sections do. **A known change:** in a disc
(`CHANGE_FRACTION` of the field across, at a random place) the niche changes to another one,
as tissue changes between sections; spots there are excluded from the per-spot criteria and
counted apart.

**The frame.** The adjacent section's cells are in their own µm frame: from the Visium frame
(µm of the H&E image, S3b's tissue frame shifted by `visium.OFFSET_UM`), a rotation about the
field's centre (uniform within ±`ROTATION_DEG`), a scale (`SCALE` range), a shift (within
±`SHIFT_UM`), then a smooth warp (`WARP_UM` amplitude, wavelength `WARP_WAVELENGTH_UM`).
The affine part is in the truth; one section in five also ships it as `adjacent_transform`
(the file IBIF napari's registration would write), to test the import path.

**Distances.** The sections are `DISTANCES` µm apart, in turn (10 µm: neighbours; 40 µm:
past a 20 µm flag limit; 150 µm: past a 100 µm refuse limit), so every status of the limits
is exercised.

Truth: `truth/adjacent.csv` (per pair: datasets, distance, rotation, scale, shift, the 2 × 3
affine from the Visium frame to the adjacent one, warp, the change disc in the Visium frame)
and `truth/adjacent/<dataset>.cells.csv` (each cell in both frames, niche, type, changed).
"""
from __future__ import annotations

import csv
import json
from pathlib import Path

import numpy as np
import pandas as pd

from . import niches as sn
from . import visium as sv

DISTANCES = (10.0, 10.0, 10.0, 40.0, 150.0)
ROTATION_DEG = 20.0
SCALE = (0.97, 1.03)
SHIFT_UM = 80.0
WARP_UM = 6.0
WARP_WAVELENGTH_UM = 500.0
CHANGE_FRACTION = 0.25


def affine(theta_deg, scale, shift, centre) -> np.ndarray:
    """2 × 3: p -> s R (p - c) + c + t."""
    t = np.deg2rad(theta_deg)
    R = scale * np.array([[np.cos(t), -np.sin(t)], [np.sin(t), np.cos(t)]])
    c = np.asarray(centre, float)
    return np.c_[R, c - R @ c + np.asarray(shift, float)]


def warp(xy, amplitude=WARP_UM, wavelength=WARP_WAVELENGTH_UM) -> np.ndarray:
    """A smooth displacement field (µm), added after the affine."""
    xy = np.asarray(xy, float)
    k = 2 * np.pi / wavelength
    return amplitude * np.c_[np.sin(k * xy[:, 1]), np.sin(k * xy[:, 0] + 1.0)]


def to_adjacent(xy_visium, M, amplitude=WARP_UM) -> np.ndarray:
    a = np.asarray(xy_visium, float) @ M[:, :2].T + M[:, 2]
    return a + warp(a, amplitude)


def add(folder, seed=None) -> dict:
    """Write the adjacent sections into a folder that has tier S3b."""
    from scipy.spatial import cKDTree

    folder = Path(folder)
    man, truth = folder / "manifest", folder / "truth"
    info = json.loads((truth / "atlas.json").read_text(encoding="utf-8"))
    seed = int(info["spec"]["seed"]) if seed is None else seed
    rng = np.random.default_rng([seed, 12])
    vis = pd.read_csv(truth / "visium.csv").sort_values("dataset")
    dsf = pd.read_csv(man / "datasets.csv", dtype=str, keep_default_na=False)
    for c in ("adjacent", "adjacent_distance_um", "adjacent_transform"):
        if c not in dsf.columns:
            dsf[c] = ""
    (man / "data" / "adjacent").mkdir(parents=True, exist_ok=True)
    (truth / "adjacent").mkdir(parents=True, exist_ok=True)
    names = list(sn.NICHES)
    comp = np.array([sn.NICHES[k] for k in names])
    new_rows, files, pairs = [], [], []
    for k, r in enumerate(vis.itertuples()):
        did, field = r.dataset, float(r.field_um)
        row = dsf.index[dsf["id"] == did][0]
        specimen, region, site = dsf.loc[row, ["specimen", "region", "batch.site"]]
        adj = did.removesuffix("-visium") + "-adjacent-if"
        cells0 = pd.read_csv(truth / "visium" / f"{did}.cells.csv")
        n = rng.poisson(field * field * sn.DENSITY_2D)
        xy = rng.uniform(0, field, (n, 2))
        _, near = cKDTree(cells0[["x", "y"]].to_numpy()).query(xy)
        niche = cells0["niche"].to_numpy()[near].astype(object)
        cc = rng.uniform(0.2 * field, 0.8 * field, 2)
        changed = np.hypot(*(xy - cc).T) <= CHANGE_FRACTION * field / 2
        if changed.any():
            here = pd.Series(niche[changed]).mode().iloc[0]
            other = names[(names.index(here) + 1) % len(names)]
            niche[changed] = other
        ni = np.array([names.index(x) for x in niche])
        types = (rng.random(n)[:, None] > np.cumsum(comp[ni], axis=1)).sum(1)
        types = np.array(sn.TYPES)[np.minimum(types, len(sn.TYPES) - 1)]
        xy_v = xy + sv.OFFSET_UM
        centre = np.full(2, sv.OFFSET_UM + field / 2)
        theta = float(rng.uniform(-ROTATION_DEG, ROTATION_DEG))
        scale = float(rng.uniform(*SCALE))
        shift = rng.uniform(-SHIFT_UM, SHIFT_UM, 2)
        M = affine(theta, scale, shift, centre)
        xy_a = to_adjacent(xy_v, M)
        tab = pd.DataFrame({"label": np.arange(1, n + 1), "area (µm²)": rng.lognormal(np.log(90.0), 0.3, n),
                            "centroid Y (µm)": xy_a[:, 1], "centroid X (µm)": xy_a[:, 0], "phenotype": types})
        rel = f"data/adjacent/{adj}.objects.csv"
        tab.to_csv(man / rel, index=False, lineterminator="\n", float_format="%.4f")
        files.append((adj, rel, "table", "ibif-table"))
        dist = DISTANCES[k % len(DISTANCES)]
        dsf.loc[row, "adjacent"] = adj
        dsf.loc[row, "adjacent_distance_um"] = f"{dist:g}"
        if k % 5 == 1:
            trel = f"data/adjacent/{did}.affine.json"
            (man / trel).write_text(json.dumps({"matrix": M.tolist(), "from": did, "to": adj, "unit": "um",
                                                "note": "the affine part only; the warp is not in it"}, indent=1)
                                    + "\n", encoding="utf-8")
            dsf.loc[row, "adjacent_transform"] = trel
        new_rows.append({"id": adj, "specimen": specimen, "region": region, "modality": "multiplex-if", "qc": "passed",
                         "voxel_y_um": "0.5", "voxel_x_um": "0.5", "batch.site": site, "batch.run": "adjacent-run-1"})
        pd.DataFrame({"label": tab["label"], "x_visium": xy_v[:, 0], "y_visium": xy_v[:, 1], "x": xy_a[:, 0],
                      "y": xy_a[:, 1], "niche": niche, "type": types, "changed": changed}).to_csv(
            truth / "adjacent" / f"{adj}.cells.csv", index=False, lineterminator="\n", float_format="%.4f")
        pairs.append({"visium": did, "adjacent": adj, "donor": r.donor, "distance_um": dist, "rotation_deg": theta,
                      "scale": scale, "shift_x_um": shift[0], "shift_y_um": shift[1], "matrix": json.dumps(M.tolist()),
                      "warp_um": WARP_UM, "warp_wavelength_um": WARP_WAVELENGTH_UM,
                      "change_x_um": cc[0] + sv.OFFSET_UM, "change_y_um": cc[1] + sv.OFFSET_UM,
                      "change_r_um": CHANGE_FRACTION * field / 2, "transform_file": k % 5 == 1, "cells": n})
    new = pd.DataFrame(new_rows)
    for c in dsf.columns:
        if c not in new.columns:
            new[c] = ""
    pd.concat([dsf, new[dsf.columns].astype(str)], ignore_index=True).to_csv(man / "datasets.csv", index=False,
                                                                              lineterminator="\n")
    with open(man / "files.csv", "a", newline="", encoding="utf-8") as f:
        csv.writer(f, lineterminator="\n").writerows(files)
    pd.DataFrame(pairs).to_csv(truth / "adjacent.csv", index=False, lineterminator="\n")
    summary = {"seed": seed, "pairs": len(pairs), "distances_um": DISTANCES, "rotation_deg": ROTATION_DEG,
               "scale": SCALE, "shift_um": SHIFT_UM, "warp_um": WARP_UM, "warp_wavelength_um": WARP_WAVELENGTH_UM,
               "change_fraction": CHANGE_FRACTION}
    (truth / "adjacent.json").write_text(json.dumps(summary, indent=1) + "\n", encoding="utf-8")
    return summary
