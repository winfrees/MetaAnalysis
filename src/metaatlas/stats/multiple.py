"""Multiple testing (task M5.4): within a family of tests (one outcome, model and contrast,
across cell types or features)."""
from __future__ import annotations

import numpy as np


def bh(p):
    """Benjamini–Hochberg q-values (NaN p-values stay NaN and are not counted)."""
    p = np.asarray(p, float)
    q = np.full_like(p, np.nan)
    ok = np.isfinite(p)
    m = int(ok.sum())
    if m == 0:
        return q
    pv = p[ok]
    order = np.argsort(pv)
    ranked = pv[order] * m / np.arange(1, m + 1)
    ranked = np.minimum.accumulate(ranked[::-1])[::-1]
    out = np.empty(m)
    out[order] = np.minimum(ranked, 1.0)
    q[ok] = out
    return q


def holm(p):
    """Holm's step-down adjusted p-values."""
    p = np.asarray(p, float)
    q = np.full_like(p, np.nan)
    ok = np.isfinite(p)
    m = int(ok.sum())
    if m == 0:
        return q
    pv = p[ok]
    order = np.argsort(pv)
    adj = np.maximum.accumulate((m - np.arange(m)) * pv[order])
    out = np.empty(m)
    out[order] = np.minimum(adj, 1.0)
    q[ok] = out
    return q


def adjust(p, method="bh"):
    if method == "bh":
        return bh(p)
    if method == "holm":
        return holm(p)
    if method == "none":
        return np.asarray(p, float)
    raise ValueError("multiple testing: bh, holm or none")


def hierarchical(p, nodes, parent, alpha=0.05):
    """Hierarchical testing along a tree (Yekutieli 2008): the children of the root are one
    family; the children of a node are tested only when that node was rejected. Each family
    is adjusted with Benjamini–Hochberg at `alpha`.

    p: p-values; nodes: their node names; parent: node -> parent (None or missing for the top
    nodes tested). Returns (q, tested, rejected): q is the BH q-value within the node's family
    (NaN when the family was not tested). For independent tests Yekutieli bounds the FDR over the
    whole tree by about 2 δ* alpha (δ* ≈ 1); with one level it is plain BH at alpha.
    """
    p = np.asarray(p, float)
    idx = {n: i for i, n in enumerate(nodes)}
    q = np.full(len(p), np.nan)
    tested = np.zeros(len(p), bool)
    rejected = np.zeros(len(p), bool)
    families: dict = {}
    for n in nodes:
        par = parent.get(n)
        families.setdefault(par if par in idx else None, []).append(n)
    queue = [None]
    while queue:
        fam = families.get(queue.pop(0), [])
        if not fam:
            continue
        ii = np.array([idx[n] for n in fam])
        qq = bh(p[ii])
        q[ii] = qq
        tested[ii] = np.isfinite(p[ii])
        rej = np.isfinite(qq) & (qq <= alpha)
        rejected[ii] = rej
        queue += [fam[k] for k in np.flatnonzero(rej)]
    return q, tested, rejected
