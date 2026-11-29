"""Spatial outcomes (task M5.3): neighbourhood enrichment, per dataset, then a unit-level model.

For a pair of cell types (from, to) and a radius, the statistic of a dataset is the mean number
of `to` cells within `radius_um` of each `from` cell. Its null distribution comes from permuting
the cell type labels over the dataset's cells (positions kept), so the z-score
(observed − mean of null) / sd of null is 0 on average when types are placed independently of
each other, whatever the tissue's density. Each unit's value is the mean z of its datasets,
weighted by their number of `from` cells, and is then modelled like any unit-level response.
"""
from __future__ import annotations

import numpy as np
import pandas as pd
from scipy.spatial import cKDTree


def enrichment(points: np.ndarray, labels: np.ndarray, a: str, b: str, radius: float, permutations: int,
               rng: np.random.Generator) -> dict:
    points = np.asarray(points, float)
    labels = np.asarray(labels, dtype=object)
    is_a, is_b = labels == a, labels == b
    n_a, n_b = int(is_a.sum()), int(is_b.sum())
    if n_a == 0 or n_b == 0:
        return {"n_from": n_a, "n_to": n_b, "observed": np.nan, "expected": np.nan, "z": np.nan}
    tree = cKDTree(points)
    neighbours = tree.query_ball_point(points, r=radius)
    # pairs (i, j), i != j, within the radius; the statistic only needs these
    rows = np.repeat(np.arange(len(points)), [len(n) for n in neighbours])
    cols = np.concatenate([np.asarray(n, int) for n in neighbours]) if len(rows) else np.zeros(0, int)
    off = rows != cols
    rows, cols = rows[off], cols[off]

    def stat(lab_a, lab_b):
        return np.count_nonzero(lab_a[rows] & lab_b[cols]) / max(1, int(lab_a.sum()))
    obs = stat(is_a, is_b)
    null = np.empty(permutations)
    for k in range(permutations):
        perm = labels[rng.permutation(len(labels))]
        null[k] = stat(perm == a, perm == b)
    sd = null.std(ddof=1)
    z = (obs - null.mean()) / sd if sd > 0 else np.nan
    return {"n_from": n_a, "n_to": n_b, "observed": obs, "expected": float(null.mean()), "z": float(z)}


def dataset_table(frame: pd.DataFrame, a: str, b: str, radius: float, permutations: int, seed: int,
                  level: str = "cell_type") -> dict:
    cols = [c for c in ("centroid_z_um", "centroid_y_um", "centroid_x_um") if c in frame.columns
            and frame[c].notna().any()]
    if len(cols) < 2:
        raise ValueError("spatial outcomes need centroids in µm")
    f = frame.dropna(subset=cols + [level])
    rng = np.random.default_rng(seed)
    return enrichment(f[cols].to_numpy(), f[level].to_numpy(), a, b, radius, permutations, rng)
