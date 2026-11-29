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

