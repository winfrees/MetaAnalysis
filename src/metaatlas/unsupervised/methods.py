"""The methods of an unsupervised analysis (E4.1–E4.4, E4.6), on arrays: no catalogue, no files.

| Stage | Function | Method |
|---|---|---|
| Normalise | `log_cp10k` | log1p of counts over the library × 10⁴ |
| Features | `hvg` | highly variable genes per batch (dispersion standardised within mean bins), combined by mean rank |
| Reduce | `pca` | the SVD of the scaled features (signs fixed: each component's largest loading positive) |
| Integrate | `harmony` | Harmony (harmonypy, the `unsupervised` extra) on the PCA |
| Graph | `knn` | k nearest neighbours (Euclidean), as an undirected graph |
| Cluster | `leiden` | Leiden (leidenalg, RB configuration, a resolution); `kmeans` from `integrate.niches` |
| Stability | `stability` | ARI across seeds, and across leave-donors-out subsamples |
| Markers | `markers` | per cluster, mean log CP10k in against out, fold and fractions detected |
| Quality | `lisi`, `silhouette`, `dominated` | iLISI / cLISI, the silhouette of labels, clusters made by one donor or batch |
| Trajectory | `trajectory` | Slingshot lineages and pseudotime: vtea-core's port (`vtea_core.trajectory`), the same implementation as IBIF napari's Trajectory tab |

UMAP and t-SNE are for display only and never feed clustering or tests (plan §2A).
"""
from __future__ import annotations

import numpy as np
import pandas as pd
import scipy.sparse as sp

SCALE = 1e4
CLIP = 10.0


class MissingExtra(RuntimeError):
    """A method needs an optional package."""


def log_cp10k(counts) -> sp.csr_matrix:
    """log1p(count / library × 10⁴), cells × genes (sparse); a cell with no counts stays 0."""
    M = sp.csr_matrix(counts, dtype=float)
    lib = np.asarray(M.sum(1)).ravel()
    inv = np.divide(SCALE, lib, out=np.zeros_like(lib), where=lib > 0)
    out = sp.diags(inv) @ M
    out.data = np.log1p(out.data)
    return out.tocsr()


def _dispersion(X):
    """Per gene: mean and standardised dispersion (variance / mean, z-scored within 20 mean bins)."""
    X = sp.csr_matrix(X)
    mean = np.asarray(X.mean(0)).ravel()
    sq = np.asarray(X.multiply(X).mean(0)).ravel()
    var = np.maximum(sq - mean ** 2, 0) * X.shape[0] / max(X.shape[0] - 1, 1)
    with np.errstate(divide="ignore", invalid="ignore"):
        disp = np.where(mean > 0, var / mean, 0.0)
    z = np.zeros_like(disp)
    ok = mean > 0
    if ok.sum() >= 2:
        edges = np.quantile(mean[ok], np.linspace(0, 1, 21))
        b = np.clip(np.searchsorted(edges, mean, side="right") - 1, 0, 19)
        for k in range(20):
            m = ok & (b == k)
            if m.sum() > 1:
                sd = disp[m].std()
                z[m] = (disp[m] - disp[m].mean()) / sd if sd > 0 else 0.0
    return mean, z


def hvg(X, batches, n=2000) -> np.ndarray:
    """Indices of the `n` most variable genes: ranked by standardised dispersion within each batch,
    then by the mean rank over batches (a gene variable in one batch only is not preferred)."""
    batches = np.asarray(batches)
    X = sp.csr_matrix(X)
    ranks = []
    for b in sorted(set(batches.tolist())):
        m = batches == b
        if m.sum() < 3:
            continue
        mean, z = _dispersion(X[m])
        z = np.where(mean > 0, z, -np.inf)
        ranks.append(pd.Series(-z).rank(method="average").to_numpy())
    if not ranks:
        return np.arange(min(n, X.shape[1]))
    order = np.argsort(np.mean(ranks, 0), kind="stable")
    return np.sort(order[: min(n, X.shape[1])])


def scale(X, clip=CLIP) -> np.ndarray:
    """Centred, unit variance per column (a constant column stays 0), clipped at ±clip."""
    X = X.toarray() if sp.issparse(X) else np.asarray(X, float)
    mu, sd = X.mean(0), X.std(0)
    Z = np.divide(X - mu, sd, out=np.zeros_like(X), where=sd > 0)
    return np.clip(Z, -clip, clip)


def pca(Z, n=30) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Scores (cells × n), loadings (features × n) and the variance explained, from the SVD of the
    centred `Z`. Signs: each component's largest absolute loading is positive."""
    Z = np.asarray(Z, float)
    Z = Z - Z.mean(0)
    U, S, Vt = np.linalg.svd(Z, full_matrices=False)
    n = min(n, len(S))
    U, S, Vt = U[:, :n], S[:n], Vt[:n]
    flip = np.sign(Vt[np.arange(n), np.argmax(np.abs(Vt), 1)])
    flip[flip == 0] = 1
    U, Vt = U * flip, Vt * flip[:, None]
    var = S ** 2 / max(len(Z) - 1, 1)
    total = Z.var(0, ddof=1).sum() if len(Z) > 1 else 1.0
    return U * S, Vt.T, var / total


def harmony(P, batch: pd.DataFrame, seed=0, **kw) -> np.ndarray:
    """Harmony's corrected embedding (cells × dims), batch: one column per batch key."""
    try:
        import harmonypy
    except ImportError as e:
        raise MissingExtra("Harmony needs the `unsupervised` extra (harmonypy): pip install harmonypy") from e
    meta = batch.reset_index(drop=True).astype(str)
    keys = [c for c in meta.columns if meta[c].nunique() > 1]
    if not keys:
        return np.asarray(P, float).copy()
    h = harmonypy.run_harmony(np.asarray(P, float), meta, keys, random_state=seed, verbose=False, **kw)
    Z = np.asarray(h.Z_corr)
    return Z.T if Z.shape[0] != len(P) else Z


def scvi(counts, batch: pd.DataFrame, latent=10, epochs=None, seed=0, device="cpu") -> np.ndarray:
    """scVI's latent space (cells × `latent`) of raw counts, with the batch keys joined into one
    categorical covariate (E4.2; the `scvi` extra, scvi-tools with PyTorch)."""
    try:
        import anndata
        import scvi as _scvi
    except ImportError as e:
        raise MissingExtra("scVI needs the `scvi` extra (scvi-tools): pip install 'metaatlas[scvi]'") from e
    _scvi.settings.seed = int(seed)
    meta = batch.reset_index(drop=True).astype(str)
    obs = pd.DataFrame({"batch": meta.agg("|".join, axis=1) if len(meta.columns) else "all"})
    obs.index = obs.index.astype(str)
    ad = anndata.AnnData(X=sp.csr_matrix(counts, dtype=np.float32), obs=obs)
    _scvi.model.SCVI.setup_anndata(ad, batch_key="batch")
    model = _scvi.model.SCVI(ad, n_latent=int(latent))
    model.train(max_epochs=epochs, accelerator="gpu" if device == "gpu" else "cpu", enable_progress_bar=False)
    return np.asarray(model.get_latent_representation(), float)


# KD-tree queries in an embedding use every core (the same neighbours as one core; set
# METAATLAS_WORKERS to cap them, e.g. under a scheduler's CPU allocation)
WORKERS = int(__import__("os").environ.get("METAATLAS_WORKERS", "-1"))


def knn(P, k=15) -> np.ndarray:
    """Each cell's k nearest other cells (cells × k indices)."""
    from scipy.spatial import cKDTree
    P = np.asarray(P, float)
    k = min(k, len(P) - 1)
    _, idx = cKDTree(P).query(P, k + 1, workers=WORKERS)
    return idx[:, 1:]


def graph_edges(idx) -> np.ndarray:
    """The undirected edges of a kNN graph, each once (i < j)."""
    n, k = idx.shape
    e = np.column_stack([np.repeat(np.arange(n), k), idx.ravel()])
    e = np.sort(e, 1)
    return np.unique(e[e[:, 0] != e[:, 1]], axis=0)


def _relabel(labels):
    """0 = the largest cluster, then by size (ties by first appearance)."""
    labels = np.asarray(labels)
    vals, first, counts = np.unique(labels, return_index=True, return_counts=True)
    order = sorted(range(len(vals)), key=lambda i: (-counts[i], first[i]))
    remap = {vals[i]: r for r, i in enumerate(order)}
    return np.array([remap[x] for x in labels])


def leiden(edges, n, resolution=1.0, seed=0) -> np.ndarray:
    """Leiden communities of the graph (leidenalg, RB configuration), numbered by size."""
    try:
        import igraph as ig
        import leidenalg
    except ImportError as e:
        raise MissingExtra("Leiden needs the `unsupervised` extra (leidenalg, igraph): pip install leidenalg") from e
    g = ig.Graph(n=n, edges=np.asarray(edges, int).tolist(), directed=False)
    part = leidenalg.find_partition(g, leidenalg.RBConfigurationVertexPartition, resolution_parameter=resolution,
                                    seed=int(seed), n_iterations=-1)
    return _relabel(np.asarray(part.membership))


def ari(a, b) -> float:
    from ..integrate.niches import ari as _ari
    return float(_ari(np.asarray(a), np.asarray(b)))


def stability(P, labels, donors, resolution, k=15, seeds=3, leave_out=0.2, repeats=3, seed=0) -> dict:
    """ARI of the clustering with other Leiden seeds (same graph), and with a share of the donors
    left out (graph and clusters remade on the rest; ARI over the cells kept)."""
    idx = knn(P, k)
    e = graph_edges(idx)
    by_seed = [ari(labels, leiden(e, len(P), resolution, seed + 1 + s)) for s in range(seeds)]
    donors = np.asarray(donors)
    ud = np.array(sorted(set(donors.tolist())))
    rng = np.random.default_rng(seed)
    lodo = []
    for _ in range(repeats if len(ud) > 2 else 0):
        out = rng.choice(ud, size=max(1, int(round(leave_out * len(ud)))), replace=False)
        keep = ~np.isin(donors, out)
        if keep.sum() < 10:
            continue
        sub = leiden(graph_edges(knn(P[keep], k)), int(keep.sum()), resolution, seed)
        lodo.append(ari(np.asarray(labels)[keep], sub))
    return {"seeds": by_seed, "leave_donors_out": lodo, "ari_seeds": float(np.mean(by_seed)) if by_seed else None,
            "ari_leave_donors_out": float(np.mean(lodo)) if lodo else None}


def _vtea_clustering():
    try:
        from vtea_core import clustering
    except ImportError as e:
        raise MissingExtra("k-means, Gaussian mixtures and BIC-k need vtea-core: pip install --no-deps "
                           "\"vtea-core @ git+https://github.com/winfrees/vtea-python#subdirectory=packages/vtea-core\"") \
            from e
    return clustering


def partition(P, method, setting, seed=0, edges=None, k=15) -> tuple[np.ndarray, dict]:
    """One clustering of P: Leiden at resolution `setting` (on `edges`, or a kNN graph of P), or
    vtea-core's k-means / Gaussian mixture with `setting` clusters, or k-means with k chosen by BIC
    over `setting` = (k_min, k_max). Labels are renumbered by size; the dict holds extras (BIC)."""
    if method == "leiden":
        e = edges if edges is not None else graph_edges(knn(P, k))
        return leiden(e, len(P), float(setting), seed), {}
    c = _vtea_clustering()
    P = np.asarray(P, float)
    if method == "kmeans":
        return _relabel(c.kmeans(P, int(setting), random_state=seed)), {}
    if method == "gmm":
        return _relabel(c.gaussian_mixture(P, int(setting), random_state=seed)), {}
    lo, hi = setting
    lab, bic = c.auto_k_kmeans(P, k_min=int(lo), k_max=int(hi), random_state=seed)
    return _relabel(lab), {"bic": {int(a): float(b) for a, b in bic.items()}}


def stability_of(P, labels, donors, fit, seeds=3, leave_out=0.2, repeats=3, seed=0) -> dict:
    """As `stability`, for any clustering `fit(P, seed) -> labels`."""
    by_seed = [ari(labels, fit(P, seed + 1 + s)) for s in range(seeds)]
    donors = np.asarray(donors)
    ud = np.array(sorted(set(donors.tolist())))
    rng = np.random.default_rng(seed)
    lodo = []
    for _ in range(repeats if len(ud) > 2 else 0):
        out = rng.choice(ud, size=max(1, int(round(leave_out * len(ud)))), replace=False)
        keep = ~np.isin(donors, out)
        if keep.sum() < 10:
            continue
        lodo.append(ari(np.asarray(labels)[keep], fit(P[keep], seed)))
    return {"seeds": by_seed, "leave_donors_out": lodo, "ari_seeds": float(np.mean(by_seed)) if by_seed else None,
            "ari_leave_donors_out": float(np.mean(lodo)) if lodo else None}


def markers(X, labels, genes, top=10, min_fraction=0.25) -> pd.DataFrame:
    """Per cluster: genes by log2 fold of mean CP10k (in against out), detected in ≥ min_fraction of
    the cluster; mean log CP10k in and out, fraction detected in and out. X: log CP10k."""
    X = sp.csr_matrix(X)
    labels = np.asarray(labels)
    expm = X.copy()
    expm.data = np.expm1(expm.data)
    det = X.copy()
    det.data = (det.data > 0).astype(float)
    rows = []
    for c in sorted(set(labels.tolist())):
        m = labels == c
        if m.all() or not m.any():
            continue
        cin, cout = np.asarray(expm[m].mean(0)).ravel(), np.asarray(expm[~m].mean(0)).ravel()
        fin, fout = np.asarray(det[m].mean(0)).ravel(), np.asarray(det[~m].mean(0)).ravel()
        lin, lout = np.asarray(X[m].mean(0)).ravel(), np.asarray(X[~m].mean(0)).ravel()
        lfc = np.log2((cin + 1) / (cout + 1))
        ok = np.flatnonzero(fin >= min_fraction)
        for j in ok[np.argsort(-lfc[ok], kind="stable")][:top]:
            rows.append({"cluster": c, "gene": genes[j], "log2_fold": float(lfc[j]), "mean_in": float(lin[j]),
                         "mean_out": float(lout[j]), "fraction_in": float(fin[j]), "fraction_out": float(fout[j])})
    return pd.DataFrame(rows, columns=["cluster", "gene", "log2_fold", "mean_in", "mean_out", "fraction_in",
                                       "fraction_out"])


def lisi(P, labels, k=30) -> np.ndarray:
    """Per cell, the inverse Simpson index of `labels` among its k nearest neighbours (itself
    included): 1 when they all share one label, up to the number of labels when evenly mixed."""
    labels = pd.Series(np.asarray(labels)).astype("category").cat.codes.to_numpy()
    idx = np.column_stack([np.arange(len(P)), knn(P, k)])
    L = labels[idx]
    nl = labels.max() + 1
    counts = np.stack([(L == v).sum(1) for v in range(nl)], 1) / idx.shape[1]
    return 1.0 / (counts ** 2).sum(1)


def silhouette(P, labels, max_cells=3000, seed=0) -> float:
    """The mean silhouette of `labels` in P (on a seeded sample of at most max_cells cells)."""
    from scipy.spatial.distance import cdist
    labels = np.asarray(labels)
    if len(set(labels.tolist())) < 2:
        return float("nan")
    rng = np.random.default_rng(seed)
    pick = rng.choice(len(P), size=min(max_cells, len(P)), replace=False)
    Q, lab = np.asarray(P, float)[pick], labels[pick]
    D = cdist(Q, Q)
    groups = sorted(set(lab.tolist()))
    mean_to = np.column_stack([D[:, lab == g].sum(1) / np.maximum((lab == g).sum() - (lab == g), 1) for g in groups])
    own = np.array([groups.index(x) for x in lab])
    a = mean_to[np.arange(len(lab)), own]
    other = mean_to.copy()
    other[np.arange(len(lab)), own] = np.inf
    b = other.min(1)
    s = np.where(np.maximum(a, b) > 0, (b - a) / np.maximum(a, b), 0.0)
    single = np.array([(lab == x).sum() == 1 for x in lab])
    return float(np.mean(np.where(single, 0.0, s)))


def kbet(P, batch, k=25, n=1000, alpha=0.05, seed=0) -> float:
    """kBET's rejection rate (Büttner et al. 2019): for a seeded sample of cells, a χ² test of the
    batch make-up of their k nearest neighbours against the batches' overall shares. Well mixed:
    near alpha; unmixed: near 1."""
    from scipy.spatial import cKDTree
    from scipy.stats import chi2
    batch = np.asarray(batch).astype(str)
    levels, code = np.unique(batch, return_inverse=True)
    if len(levels) < 2:
        return float("nan")
    expected = np.bincount(code, minlength=len(levels)) / len(code) * k
    rng = np.random.default_rng(seed)
    pick = rng.choice(len(P), size=min(n, len(P)), replace=False)
    _, idx = cKDTree(np.asarray(P, float)).query(np.asarray(P, float)[pick], k + 1, workers=WORKERS)
    obs = np.stack([np.bincount(code[i[1:]], minlength=len(levels)) for i in idx])
    stat = ((obs - expected) ** 2 / expected).sum(1)
    return float((chi2.sf(stat, len(levels) - 1) < alpha).mean())


def label_conservation(P, H, labels, k=30, seed=0, tolerance=0.05) -> dict:
    """cLISI and silhouette of known labels before (P) and after (H) integration, and whether the
    integration over-corrected: the silhouette fell, or cLISI rose, by more than `tolerance`
    (planted or annotated types merging)."""
    labels = np.asarray(labels).astype(str)
    q = {"clisi_before": float(lisi(P, labels, k).mean()), "clisi_after": float(lisi(H, labels, k).mean()),
         "silhouette_before": silhouette(P, labels, seed=seed), "silhouette_after": silhouette(H, labels, seed=seed)}
    q["over_corrected"] = bool(q["silhouette_after"] < q["silhouette_before"] - tolerance
                               or q["clisi_after"] > q["clisi_before"] + tolerance)
    return q


def dominated(labels, keys: pd.DataFrame, threshold=0.5) -> pd.DataFrame:
    """Per cluster and key (donor, dataset, batch …): the largest share of its cells from one
    level, and whether it exceeds `threshold` (a possible artefact, not a type). A key with a
    single level is skipped."""
    labels = np.asarray(labels)
    rows = []
    for c in sorted(set(labels.tolist())):
        m = labels == c
        for k in keys.columns:
            if keys[k].nunique() < 2:
                continue
            vc = keys.loc[m, k].astype(str).value_counts(normalize=True)
            rows.append({"cluster": c, "key": k, "level": vc.index[0], "share": float(vc.iloc[0]),
                         "cells": int(m.sum()), "flagged": bool(vc.iloc[0] > threshold)})
    return pd.DataFrame(rows, columns=["cluster", "key", "level", "share", "cells", "flagged"])


def trajectory(P, labels, start, ends=None, **kw):
    """Slingshot (vtea-core's port) on P, by `labels`, from cluster `start` (forced `ends`)."""
    try:
        from vtea_core.trajectory import slingshot
    except ImportError as e:
        raise MissingExtra("trajectories need vtea-core's trajectory module: pip install --no-deps "
                           "\"vtea-core @ git+https://github.com/winfrees/vtea-python#subdirectory=packages/vtea-core\"") \
            from e
    return slingshot(np.asarray(P, float), np.asarray(labels, dtype=object), start, ends=list(ends or []) or None, **kw)


def declared_trajectory(P, labels, start, ends):
    """`trajectory` without side branches: (the fit, the cells in it).

    Slingshot gives every leaf of its tree a lineage, also one nobody declared: a few outlying
    cells can take a diffusion component, a cluster and so a lineage of their own. That lineage
    would also take ordinary cells from the trunk, which then have no place on the declared
    ones. So clusters on no lineage to a declared end are left out and the rest is fitted again."""
    P, labels = np.asarray(P, float), np.asarray(labels)
    inside = np.ones(len(P), bool)
    while True:
        traj = trajectory(P[inside], labels[inside], start, ends)
        declared = {c for lin in traj.lineages if lin[-1] in ends for c in lin}
        extra = [c for c in np.unique(labels[inside]) if c not in declared]
        if not declared or not extra:
            return traj, inside
        inside &= ~np.isin(labels, extra)


def declared_pseudotime(pt, weights, keep) -> np.ndarray:
    """One pseudotime per cell over the lineages in `keep` only (those ending in a declared end
    state): the weighted mean as Slingshot's average, or, for a cell with no weight on any of
    them, the plain mean of its pseudotimes on them. A cell with neither has none (NaN)."""
    pt = np.asarray(pt, float)[:, keep]
    w = np.where(np.isfinite(pt), np.asarray(weights, float)[:, keep], 0.0)
    t = np.where(np.isfinite(pt), pt, 0.0)
    total = w.sum(1)
    finite = np.isfinite(pt)
    with np.errstate(invalid="ignore", divide="ignore"):
        out = (t * w).sum(1) / total
        plain = t.sum(1) / finite.sum(1)
    return np.where(total > 0, out, plain)


def diffusion_map(P, k=15, n=10) -> tuple[np.ndarray, np.ndarray]:
    """Diffusion components (cells × n, the trivial first one left out) and their eigenvalues:
    a Gaussian kernel on the kNN graph with a width per cell (its distance to the k-th neighbour,
    Haghverdi et al. 2016), symmetrised and density-normalised."""
    from scipy.sparse.linalg import eigsh
    from scipy.spatial import cKDTree
    P = np.asarray(P, float)
    m = len(P)
    k = min(k, m - 1)
    d, idx = cKDTree(P).query(P, k + 1, workers=WORKERS)
    sig = np.maximum(d[:, -1], 1e-12)
    rows = np.repeat(np.arange(m), k + 1)
    cols = idx.ravel()
    dd = d.ravel()
    s2 = sig[rows] ** 2 + sig[cols] ** 2
    w = np.sqrt(2 * sig[rows] * sig[cols] / s2) * np.exp(-dd ** 2 / s2)
    W = sp.csr_matrix((w, (rows, cols)), shape=(m, m))
    W = W.maximum(W.T)
    q = np.asarray(W.sum(1)).ravel()
    W = sp.diags(1 / q) @ W @ sp.diags(1 / q)            # density normalisation (alpha = 1)
    z = np.sqrt(np.asarray(W.sum(1)).ravel())
    A = sp.diags(1 / z) @ W @ sp.diags(1 / z)            # symmetric conjugate of the transition matrix
    v0 = np.random.default_rng(0).random(m)               # ARPACK's start vector, fixed: identical reruns
    vals, vecs = eigsh(A, k=min(n + 1, m - 2), which="LA", v0=v0)
    order = np.argsort(-vals)
    vals, vecs = vals[order], vecs[:, order] / z[:, None]
    vecs = vecs / np.linalg.norm(vecs, axis=0)
    flip = np.sign(vecs[np.argmax(np.abs(vecs), 0), np.arange(vecs.shape[1])])
    return vecs[:, 1:] * flip[1:], vals[1:]


def dpt(dc, lam, root) -> np.ndarray:
    """Diffusion pseudotime from cell `root`: the distance in the diffusion space with each component
    weighted by λ / (1 − λ) (random walks of every length; Haghverdi et al. 2016), scaled to 0–1."""
    lam = np.clip(np.asarray(lam, float), 0, 1 - 1e-9)
    Y = np.asarray(dc, float) * (lam / (1 - lam))
    t = np.sqrt(((Y - Y[root]) ** 2).sum(1))
    return t / t.max() if t.max() > 0 else t


def start_cells(dc, lam, dims, start, seed=0) -> np.ndarray:
    """The cells of the start state (`start`: a mask) to count diffusion pseudotime from: of the 20 that
    lie furthest from the middle and 60 taken at random, the quarter whose pseudotimes best put the
    start state's cells first (the largest AUC against the other cells), best first. The furthest cell
    alone is not safe: a marker rule also picks a few cells at the far end, and from one of those the
    order is reversed. One cell alone is not steady: its own noise is in every other cell's distance."""
    from scipy.stats import rankdata
    start = np.asarray(start, bool)
    cand, Y = np.flatnonzero(start), np.asarray(dc, float)[:, :dims]
    far = cand[np.argsort(-((Y[cand] - np.median(Y, 0)) ** 2).sum(1), kind="stable")]
    if start.all():
        return far[:1]
    some = np.random.default_rng(seed).choice(cand, min(60, len(cand)), replace=False)
    pool = list(dict.fromkeys([*far[:20].tolist(), *some.tolist()]))
    mean_rank = [rankdata(dpt(dc, lam, i))[start].mean() for i in pool]          # the AUC, up to a constant
    return np.array(pool)[np.argsort(mean_rank, kind="stable")[: max(1, len(pool) // 4)]]


def mean_dpt(dc, lam, roots) -> np.ndarray:
    """Diffusion pseudotime averaged over the start cells `roots`, scaled to 0–1."""
    t = np.mean([dpt(dc, lam, r) for r in roots], axis=0)
    t = t - t.min()
    return t / t.max() if t.max() > 0 else t
