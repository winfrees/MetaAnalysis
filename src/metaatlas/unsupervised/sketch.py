"""Sketching and projection for millions of cells (E4.0).

With `sketch: {cells: N}`, an analysis with more than N cells runs its whole pipeline (variable
genes, PCA, Harmony, clustering, stability, quality, trajectories) on a **sketch** of N cells,
stratified by dataset (each dataset gets its share, at least `floor` cells or all it has), then
**projects** every other cell:

- PCA scores: the cell's features, scaled with the sketch's means and spreads, times the
  sketch's loadings;
- integration: the Harmony correction is a shift per batch level; a projected cell takes the mean
  shift of its batch's sketched cells (`integrated = pca + shift`);
- clusters: the majority among its `k` nearest sketched cells in the integrated space, with the
  majority's share as `projection_confidence`;
- trajectories: the mean pseudotime (and lineage weights) of its nearest sketched cells in the
  trajectory, where most of them are in it;
- states: recomputed on every cell (labels, rules and nodes read each cell; cluster states read
  the projected clusters).

`cells.parquet` then holds every cell, with `sketched` (bool) and `projection_confidence`. The
same spec, release and seed give the same sketch, so the same results (VV-UNS-10).
"""
from __future__ import annotations

import numpy as np
import pandas as pd
import scipy.sparse as sp

CHUNK = 500_000


def sketch_indices(groups, n, seed=0, floor=50) -> np.ndarray:
    """Sorted indices of a sketch of `n` cells, stratified by `groups` (proportional shares, at
    least `floor` per group or the whole group)."""
    groups = np.asarray(groups)
    levels, inv, counts = np.unique(groups, return_inverse=True, return_counts=True)
    total = len(groups)
    if n >= total:
        return np.arange(total)
    want = np.maximum(np.minimum(counts, floor), np.floor(counts * n / total).astype(int))
    want = np.minimum(want, counts)
    rng = np.random.default_rng([seed, 4100])
    order = np.argsort(inv, kind="stable")
    starts = np.concatenate([[0], np.cumsum(counts)[:-1]])
    out = []
    for j in range(len(levels)):
        members = order[starts[j]: starts[j] + counts[j]]
        out.append(rng.choice(members, int(want[j]), replace=False))
    return np.sort(np.concatenate(out))


def scaling(X) -> tuple[np.ndarray, np.ndarray]:
    """Column means and spreads of the sketch's matrix (as methods.scale computes them)."""
    X = X.toarray() if sp.issparse(X) else np.asarray(X, float)
    return X.mean(0), X.std(0)


def project_scores(X, mu, sd, zmean, loadings, scale=True, clip=10.0) -> np.ndarray:
    """PCA scores of the rows of X (cells × the analysis' features) on the sketch's loadings, in
    chunks. `scale`: z-score with (mu, sd) and clip (sequencing); else centre on mu (imaging)."""
    from .methods import CLIP
    clip = CLIP if clip is None else clip
    out = np.empty((X.shape[0], loadings.shape[1]), dtype=float)
    for a in range(0, X.shape[0], CHUNK):
        b = min(a + CHUNK, X.shape[0])
        x = X[a:b]
        x = x.toarray() if sp.issparse(x) else np.asarray(x, float)
        if scale:
            z = np.divide(x - mu, sd, out=np.zeros_like(x), where=sd > 0)
            z = np.clip(z, -clip, clip)
        else:
            z = x - mu
        out[a:b] = (z - zmean) @ loadings
    return out


def batch_shift(P_s, H_s, keys_s: pd.DataFrame, keys_all: pd.DataFrame) -> np.ndarray:
    """The integration shift for every cell: the mean (H − P) of the sketched cells with the same
    batch levels (all keys together; falling back to the overall mean shift)."""
    d = H_s - P_s
    if keys_s.shape[1] == 0:
        return np.zeros((len(keys_all), P_s.shape[1]))
    ks = keys_s.astype(str).agg("\x1f".join, axis=1).to_numpy()
    ka = keys_all.astype(str).agg("\x1f".join, axis=1).to_numpy()
    overall = d.mean(0)
    table = {k: d[ks == k].mean(0) for k in np.unique(ks)}
    out = np.empty((len(ka), P_s.shape[1]))
    for k in np.unique(ka):
        out[ka == k] = table.get(k, overall)
    return out


def neighbours(H_s, H_all, k=15) -> np.ndarray:
    from scipy.spatial import cKDTree

    from .methods import WORKERS
    k = min(k, len(H_s))
    tree = cKDTree(np.asarray(H_s, float))
    out = np.empty((len(H_all), k), dtype=np.int64)
    for a in range(0, len(H_all), CHUNK):
        b = min(a + CHUNK, len(H_all))
        _, idx = tree.query(np.asarray(H_all[a:b], float), k, workers=WORKERS)
        out[a:b] = idx.reshape(b - a, k)
    return out


def vote(labels_s, nn) -> tuple[np.ndarray, np.ndarray]:
    """Majority label among each cell's neighbours, and the majority's share."""
    lab = np.asarray(labels_s)[nn]
    k = lab.max() + 1 if lab.size else 1
    counts = np.zeros((len(nn), int(k)), dtype=np.int32)
    for j in range(nn.shape[1]):
        np.add.at(counts, (np.arange(len(nn)), lab[:, j]), 1)
    best = counts.argmax(1)
    return best, counts[np.arange(len(nn)), best] / nn.shape[1]


def project_trajectory(table_s: pd.DataFrame, nn: np.ndarray, cells: pd.DataFrame, sketched: np.ndarray) -> pd.DataFrame:
    """A sketch trajectory table extended to the projected cells: those whose neighbours are
    mostly in the trajectory get their mean pseudotime and weights (lineage: the main lineage of
    the mean weights). `nn`: every cell's neighbours, as positions among the sketched cells (in
    the order of `cells[sketched]`)."""
    key = pd.MultiIndex.from_frame(table_s[["dataset", "row"]])
    sk = pd.MultiIndex.from_frame(cells.loc[sketched, ["dataset", "row"]].reset_index(drop=True))
    where = pd.Series(np.arange(len(table_s)), index=key).reindex(sk).to_numpy()
    member = np.where(np.isnan(where), -1, where).astype(int)
    proj = np.flatnonzero(~sketched)
    m = member[nn[proj]]
    inside = (m >= 0).mean(1) > 0.5
    proj, m = proj[inside], m[inside]
    num = [c for c in table_s.columns if c == "pseudotime" or c.startswith(("pseudotime_", "weight_"))]
    vals = table_s[num].to_numpy(float)
    out = {}
    import warnings
    for j, c in enumerate(num):
        v = np.where(m >= 0, vals[np.maximum(m, 0), j], np.nan)
        with warnings.catch_warnings():       # a lineage's pseudotime is NaN off the lineage
            warnings.simplefilter("ignore", RuntimeWarning)
            out[c] = np.nanmean(v, 1)
    extra = pd.DataFrame({"dataset": cells["dataset"].to_numpy()[proj], "row": cells["row"].to_numpy()[proj],
                          "donor": cells["donor"].to_numpy()[proj], **out})
    wcols = [c for c in num if c.startswith("weight_")]
    if wcols:
        w = extra[wcols].to_numpy()
        extra["lineage"] = np.where(w.max(1, initial=0) > 0, np.array([int(c.split("_")[1]) for c in wcols])[w.argmax(1)], 0)
    elif "lineage" in table_s.columns:
        extra["lineage"] = 1
    if "cluster" in table_s.columns:
        extra["cluster"] = -1
    t = table_s.assign(projected=False)
    extra["projected"] = True
    return pd.concat([t, extra[[c for c in t.columns if c in extra.columns]]], ignore_index=True)
