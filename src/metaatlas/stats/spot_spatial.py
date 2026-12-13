"""Spatial statistics for spots (task E2.6): Moran's I per gene, and neighbourhood enrichment
between deconvolved cell types.

**Neighbours.** Two spots are neighbours when their centres are within `radius_um` of each
other (binary, symmetric weights, no self-pairs). On the Visium lattice (spots 100 µm apart),
a radius between 100 and 173 µm gives each spot its six nearest neighbours.

**Moran's I** of a gene: I = n / S0 · (zᵀ W z) / (zᵀ z), with z the centred values (by default
log1p of counts per 10,000) and S0 the sum of the weights. Its expectation without spatial
structure is −1 / (n − 1); its variance is the one under randomisation (Cliff and Ord 1981,
which allows for the values' kurtosis), so z = (I − E) / sd is approximately standard normal
for a gene placed at random. Genes are computed together (vectorised); a gene with the same
value in every spot has no I (NaN).

**Enrichment of deconvolved types.** A spot holds a mixture, so the hard labels of
`stats.spatial` become proportions P (spots × types). For types a and b the statistic is
Σ_{i~j} P_ia P_jb / Σ_i P_ia: the mean proportion of b in the neighbours of a's spots, weighted
by how much of a each spot has. It is 0-free and needs no threshold. The null permutes whole
spots (rows of P) over the positions, so z = 0 on average when the mixtures are placed
independently of each other, whatever the tissue's overall composition. All pairs come from
one K × K product per permutation.
"""
from __future__ import annotations

import numpy as np
import pandas as pd
import scipy.sparse as sp
from scipy.spatial import cKDTree
from scipy.stats import norm


def weights(xy: np.ndarray, radius_um: float) -> sp.csr_matrix:
    """Binary, symmetric neighbour weights within `radius_um` (no self-pairs)."""
    xy = np.asarray(xy, float)
    pairs = cKDTree(xy).query_pairs(r=float(radius_um), output_type="ndarray")
    n = len(xy)
    if len(pairs) == 0:
        return sp.csr_matrix((n, n))
    i, j = pairs[:, 0], pairs[:, 1]
    W = sp.coo_matrix((np.ones(2 * len(i)), (np.r_[i, j], np.r_[j, i])), shape=(n, n)).tocsr()
    return W


def normalise(counts, library=None, scale=1e4) -> np.ndarray:
    """log1p(counts / library × scale), spots × genes (dense)."""
    X = counts.toarray() if sp.issparse(counts) else np.asarray(counts, float)
    lib = np.asarray(X.sum(1) if library is None else library, float).reshape(-1, 1)
    return np.log1p(np.divide(X, lib, out=np.zeros_like(X, dtype=float), where=lib > 0) * scale)


def morans_i(X: np.ndarray, W: sp.spmatrix, genes=None) -> pd.DataFrame:
    """Moran's I per column of X (spots × genes) with weights W: gene, I, expected, sd, z, p
    (two-sided, normal under randomisation), n (spots)."""
    X = np.asarray(X, float)
    if X.ndim == 1:
        X = X[:, None]
    n, g = X.shape
    genes = list(genes) if genes is not None else [str(k) for k in range(g)]
    W = sp.csr_matrix(W)
    S0 = float(W.sum())
    if n < 4 or S0 == 0:
        nan = np.full(g, np.nan)
        return pd.DataFrame({"gene": genes, "I": nan, "expected": nan, "sd": nan, "z": nan, "p": nan, "n": n})
    Wsym = W + W.T
    S1 = 0.5 * float(Wsym.multiply(Wsym).sum())
    S2 = float(((np.asarray(W.sum(1)).ravel() + np.asarray(W.sum(0)).ravel()) ** 2).sum())
    Z = X - X.mean(0)
    m2 = (Z ** 2).sum(0)
    m4 = (Z ** 4).sum(0)
    num = (Z * (W @ Z)).sum(0)
    with np.errstate(invalid="ignore", divide="ignore"):
        mi = n / S0 * num / m2
        b2 = n * m4 / m2 ** 2
    E = -1.0 / (n - 1)
    A = n * ((n * n - 3 * n + 3) * S1 - n * S2 + 3 * S0 ** 2)
    B = b2 * ((n * n - n) * S1 - 2 * n * S2 + 6 * S0 ** 2)
    C = (n - 1) * (n - 2) * (n - 3) * S0 ** 2
    var = (A - B) / C - E ** 2
    with np.errstate(invalid="ignore"):
        sd = np.sqrt(np.where(var > 0, var, np.nan))
        z = (mi - E) / sd
    flat = m2 <= 1e-12 * max(1.0, float(np.abs(X).max(initial=0)) ** 2) * n
    mi, sd, z = (np.where(flat, np.nan, a) for a in (mi, sd, z))
    p = 2 * norm.sf(np.abs(z))
    return pd.DataFrame({"gene": genes, "I": mi, "expected": E, "sd": sd, "z": z, "p": p, "n": n})


def enrichment(P: np.ndarray, W: sp.spmatrix, types, permutations=200, rng=None) -> pd.DataFrame:
    """Soft neighbourhood enrichment between every pair of types: from, to, observed (the mean
    proportion of `to` in the neighbours of `from`'s spots, weighted by `from`), expected and
    sd under spot permutation, z, p (two-sided, from the permutations' normal approximation),
    mass_from (Σ P_i,from)."""
    rng = rng if rng is not None else np.random.default_rng(0)
    P = np.asarray(P, float)
    W = sp.csr_matrix(W)
    types = list(types)
    mass = P.sum(0)

    def stat(Q):
        M = Q.T @ (W @ Q)                       # K × K: Σ_{i~j} Q_ia Q_jb
        with np.errstate(invalid="ignore", divide="ignore"):
            return M / mass[:, None]
    obs = stat(P)
    null = np.empty((permutations,) + obs.shape)
    for k in range(permutations):
        null[k] = stat(P[rng.permutation(len(P))])
    mu, sd = null.mean(0), null.std(0, ddof=1)
    with np.errstate(invalid="ignore", divide="ignore"):
        z = np.where(sd > 0, (obs - mu) / sd, np.nan)
    rows = []
    for a, ta in enumerate(types):
        for b, tb in enumerate(types):
            rows.append({"from": ta, "to": tb, "observed": float(obs[a, b]), "expected": float(mu[a, b]),
                         "sd": float(sd[a, b]), "z": float(z[a, b]), "p": float(2 * norm.sf(abs(z[a, b])))
                         if np.isfinite(z[a, b]) else np.nan, "mass_from": float(mass[a])})
    return pd.DataFrame(rows)


def dataset_moran(expression_store, objects_store, dataset, genes, radius_um) -> pd.DataFrame:
    """Moran's I of the given genes (None: every gene) over one Visium dataset's spots, with
    log1p CP10k values. Spots are in the expression store's order; positions from the object
    table."""
    o = objects_store.read(dataset)
    xy = o[["centroid_x_um", "centroid_y_um"]].to_numpy(float)
    feats = expression_store.features(dataset)
    is_gene = (feats["type"] == "Gene Expression").to_numpy()
    m = expression_store.matrix(dataset).tocsc()
    lib = np.asarray(m[:, np.flatnonzero(is_gene)].sum(1)).ravel()
    names = feats["name"].to_numpy()
    cols = np.flatnonzero(is_gene) if genes is None else \
        [int(np.flatnonzero(is_gene & (names == g))[0]) for g in genes if (is_gene & (names == g)).any()]
    X = normalise(m[:, cols], library=lib)
    if len(xy) != X.shape[0]:
        raise ValueError(f"{dataset}: {len(xy)} spots in the object table, {X.shape[0]} in the expression store")
    out = morans_i(X, weights(xy, radius_um), genes=list(names[cols]))
    missing = [g for g in (genes or []) if g not in set(out["gene"])]
    if missing:
        out = pd.concat([out, pd.DataFrame({"gene": missing, "n": len(xy)})], ignore_index=True)
    return out


def dataset_enrichment(deconv_store, objects_store, dataset, result, radius_um, permutations=200,
                       seed=0, types=None) -> pd.DataFrame:
    """Soft enrichment between a deconvolution result's types over one dataset's spots."""
    props = deconv_store.proportions(dataset, result)
    o = objects_store.read(dataset)
    pos = pd.DataFrame({"barcode": o["spots: barcode"].astype(str).to_numpy(),
                        "x": o["centroid_x_um"].to_numpy(float), "y": o["centroid_y_um"].to_numpy(float)})
    pos = pos.drop_duplicates("barcode").set_index("barcode")
    props = props.assign(barcode=props["barcode"].astype(str))
    props = props[props["barcode"].isin(pos.index)]
    cols = [c for c in props.columns if c != "barcode"]
    if types is not None:
        absent = [t for t in types if t not in cols]
        if absent:
            raise ValueError(f"{dataset}: result {result} has no type(s) {absent} (it has {cols})")
        cols = list(types)
    xy = pos.loc[props["barcode"], ["x", "y"]].to_numpy(float)
    W = weights(xy, radius_um)
    if W.nnz == 0:
        raise ValueError(f"{dataset}: no spots within {radius_um} µm of each other; Visium spots are 100 µm apart")
    return enrichment(props[cols].to_numpy(float), W, cols, permutations, np.random.default_rng(seed))
