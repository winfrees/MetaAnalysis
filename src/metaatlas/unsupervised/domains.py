"""Spatial domains as probabilities (E4.7, plan §2B): a mixture model over the spots' reduced
transcriptomes, with a Potts-type prior that neighbouring spots tend to share a domain.

**The model.** Each domain k has a weight π_k and a Gaussian with a mean and a diagonal variance
over the first `dims` dimensions of the run's integrated embedding. With the spots' depths
(`depth: regress`, the default) log(1 + total counts) is first regressed out of the embedding,
and a spot's variance is σ²_k + t / depth (t, per dimension, the technical noise at the median
depth): a shallow spot's transcriptome counts for less. Without smoothing (`smoothing: 0`) the
probabilities are the plain mixture's posteriors (EM).

**Smoothing.** With smoothing β > 0, a spot's probability of k is also raised by its neighbours'
probabilities of k:

    q_ik ∝ π_k · N(y_i | μ_k, σ²_k) · exp(β · mean_{j ~ i} q_jk)

(the mean over the spot's neighbours, so β means the same at an edge spot with three neighbours
as inside the tissue with six)

This is the mean-field approximation of a hidden Potts model (Zhang et al. 2001's HMRF-EM;
BayesSpace, Zhao et al. 2021, fits the same prior by MCMC). Each E-step updates q a few times
from the previous q, and each M-step re-estimates π, μ and σ² from q. The result depends on where the fit
starts, so with smoothing it starts twice: from k-means on the spots, and from k-means on the
spots averaged with their neighbours. The fit with the higher objective (the mean-field free
energy) is kept. Neighbours are spots of the same section within `radius_um` (on the Visium lattice, the six nearest). Spots of different
sections are never neighbours.

**What is reported, per spot:** the probability of each domain, the most likely domain, and its
probability. Per donor, the expected count of spots in each domain (the sum of the
probabilities) is the cohort comparison's input (the `clusters` outcome with `of: domains`).

Domains are numbered by size (0 the largest). Visium spots are mixtures, so domains are tissue
regions (cortex, glomeruli, injured regions), not cell states.

**Spatial gradients (E4.7b).** A gradient from domain a to domain b places every spot on the
axis between the two domains' means (in the same depth-corrected space): 0 at a's mean, 1 at
b's, a straight-line projection, then averaged with its neighbours' mean `steps` times (half
its own value, half theirs). It is a **gradient of mixtures** across the tissue (how far a spot's
transcriptome has moved from healthy cortex towards the injured region), not a trajectory of
cells. Values outside 0–1 are kept: beyond either mean.
"""
from __future__ import annotations

import numpy as np
import scipy.sparse as sp

VAR_FLOOR = 1e-3                    # of each dimension's overall variance


def _log_gauss(Y, mu, var):
    """n × K log densities of diagonal Gaussians; var is K × d, or n × K × d (per spot)."""
    out = np.empty((len(Y), len(mu)))
    for k in range(len(mu)):
        v = var[k] if var.ndim == 2 else var[:, k]
        out[:, k] = -0.5 * (np.log(2 * np.pi * v) + ((Y - mu[k]) ** 2) / v).sum(-1)
    return out


def _softmax(A):
    A = A - A.max(1, keepdims=True)
    E = np.exp(A)
    return E / E.sum(1, keepdims=True)


def _free_energy(q, logp, beta, W) -> float:
    """The objective the mean-field updates raise: expected log density, entropy and the prior."""
    out = float((q * (logp - np.log(np.clip(q, 1e-300, None)))).sum())
    return out + 0.5 * beta * float((q * (W @ q)).sum()) if beta > 0 else out


def _init(Y, K, seed):
    from ..integrate.niches import kmeans
    centres, lab, _ = kmeans(Y, K, seed=seed)
    q = np.zeros((len(Y), K))
    q[np.arange(len(Y)), np.asarray(lab, int)] = 1.0
    return q


def fit(Y, W, K, smoothing=1.0, seed=0, iterations=200, inner=3, tol=1e-6, depth=None, init=None) -> dict:
    """Fit the domain model. Y: spots × dims; W: spots × spots neighbour weights (binary,
    symmetric; empty for none); depth: the spots' relative depths (total counts over their
    median), or None. With depth, a spot's variance in domain k is σ²_k + t / depth (t, per
    dimension, the technical noise at the median depth), so a shallow spot's transcriptome counts
    for less and its neighbours for more. Returns q (spots × K), pi, mu, var, t, the
    log-likelihood (of the mixture, without the prior), the objective, iterations, whether it
    converged, and the start used (`spots` or `neighbours`, see the module's text).
    `init`: starting labels (spots), instead of k-means (V&V's oracle starts from the truth)."""
    Y = np.asarray(Y, float)
    n = len(Y)
    if K < 2 or K > n:
        raise ValueError(f"domains: n must be between 2 and the number of spots ({n})")
    W = sp.csr_matrix(W) if W is not None else sp.csr_matrix((n, n))
    deg = np.asarray(W.sum(1)).ravel()
    W = sp.diags(np.divide(1.0, deg, out=np.zeros_like(deg), where=deg > 0)) @ W      # row means
    if init is not None:
        q = np.zeros((n, K))
        q[np.arange(n), np.asarray(init, int)] = 1.0
        starts = {"given": q}
    else:
        starts = {"spots": _init(Y, K, seed)}
        if smoothing > 0 and W.nnz:
            starts["neighbours"] = _init(np.where(deg[:, None] > 0, 0.5 * Y + 0.5 * (W @ Y), Y), K, seed)
    fits = [{**_fit(Y, W, K, float(smoothing), q, iterations, inner, tol, depth), "start": s} for s, q in starts.items()]
    return max(fits, key=lambda f: f["objective"])                     # the first of equals


def _fit(Y, W, K, beta, q, iterations, inner, tol, depth) -> dict:
    """One fit, from the starting probabilities q. W: row means."""
    n, d = Y.shape
    floor = VAR_FLOOR * np.maximum(Y.var(0), 1e-12)
    inv = None if depth is None else 1.0 / np.clip(np.asarray(depth, float), 1e-3, None)
    t = np.zeros(d)
    var = None
    converged, steps, ll = False, 0, float("nan")
    for _ in range(iterations):
        steps += 1
        nk = q.sum(0) + 1e-12
        pi = nk / n
        if inv is None:
            mu = (q.T @ Y) / nk[:, None]
            var = np.maximum((q.T @ (Y ** 2)) / nk[:, None] - mu ** 2, floor)
            V = var
        else:
            if var is None:                           # start: homoscedastic moments
                mu = (q.T @ Y) / nk[:, None]
                var = np.maximum((q.T @ (Y ** 2)) / nk[:, None] - mu ** 2, floor)
            V = var[None] + inv[:, None, None] * t[None, None]          # n × K × d
            w = q[:, :, None] / V                                       # precision weights
            mu = (w * Y[:, None]).sum(0) / w.sum(0)
            var, t = _variances(Y, q, mu, V, inv, floor)
            V = var[None] + inv[:, None, None] * t[None, None]
        logp = _log_gauss(Y, mu, V) + np.log(pi)
        m = logp.max(1, keepdims=True)
        ll = float((m.ravel() + np.log(np.exp(logp - m).sum(1))).sum())
        new = q
        for _ in range(inner if beta > 0 else 1):
            new = _softmax(logp + beta * (W @ new)) if beta > 0 else _softmax(logp)
        change = float(np.abs(new - q).max())
        q = new
        if change < tol:
            converged = True
            break
    objective = _free_energy(q, logp, beta, W)
    order = np.argsort(-q.sum(0), kind="stable")             # 0 = the largest domain
    q, mu, var, pi = q[:, order], mu[order], var[order], pi[order]
    return {"q": q, "pi": pi, "mu": mu, "var": var, "t": t, "log_likelihood": ll, "objective": objective, "iterations": steps,
            "converged": converged}


def _variances(Y, q, mu, V, inv, floor):
    """One weighted least-squares step for σ²_k and t per dimension: the squared residuals'
    expectation is σ²_k + t·inv_i, weighted by q_ik / V_ik² (the Gaussian variance's
    information)."""
    n, K = q.shape
    d = Y.shape[1]
    var, t = np.empty((K, d)), np.empty(d)
    for j in range(d):
        r2 = (Y[:, j][:, None] - mu[None, :, j]) ** 2               # n × K
        w = q / V[:, :, j] ** 2
        # normal equations over the unknowns (σ²_1..σ²_K, t)
        A = np.zeros((K + 1, K + 1))
        b = np.zeros(K + 1)
        sw = w.sum(0)
        swi = (w * inv[:, None]).sum(0)
        A[np.arange(K), np.arange(K)] = sw
        A[:K, K] = A[K, :K] = swi
        A[K, K] = (w * inv[:, None] ** 2).sum()
        b[:K] = (w * r2).sum(0)
        b[K] = (w * r2 * inv[:, None]).sum()
        x = np.linalg.lstsq(A, b, rcond=None)[0]
        t[j] = max(x[K], 0.0)
        if x[K] < 0:                                  # no technical term: plain weighted moments
            x[:K] = (q * r2).sum(0) / q.sum(0)
        var[:, j] = np.maximum(x[:K], floor[j])
    return var, t


def regress_depth(Y, totals) -> np.ndarray:
    """Y with its linear dependence on log(1 + total counts) removed (a spot's depth otherwise
    takes the first principal component and a domain of its own)."""
    Y = np.asarray(Y, float)
    z = np.log1p(np.asarray(totals, float))
    if np.ptp(z) == 0:
        return Y.copy()
    Z = np.column_stack([np.ones(len(z)), z])
    coef, *_ = np.linalg.lstsq(Z, Y, rcond=None)
    return Y - Z @ coef + Y.mean(0)


def section_weights(xy, sections, radius_um) -> sp.csr_matrix:
    """Neighbour weights within `radius_um`, within each section only."""
    from ..stats.spot_spatial import weights
    xy = np.asarray(xy, float)
    sections = np.asarray(sections)
    n = len(xy)
    rows, cols = [], []
    for s in sorted(set(sections.tolist())):
        idx = np.flatnonzero(sections == s)
        w = weights(xy[idx], radius_um).tocoo()
        rows.append(idx[w.row])
        cols.append(idx[w.col])
    r = np.concatenate(rows) if rows else np.array([], int)
    c = np.concatenate(cols) if cols else np.array([], int)
    return sp.coo_matrix((np.ones(len(r)), (r, c)), shape=(n, n)).tocsr()


def gradient(Y, q, W, start, end, steps=2) -> tuple[np.ndarray, dict]:
    """Each spot's position on the axis from domain `start`'s mean to domain `end`'s (0 → 1),
    the means weighted by the domains' probabilities q, then smoothed over the neighbours W
    `steps` times (a spot without neighbours keeps its own value)."""
    Y, q = np.asarray(Y, float), np.asarray(q, float)
    wa, wb = q[:, start], q[:, end]
    if wa.sum() <= 0 or wb.sum() <= 0:
        raise ValueError(f"domain {start if wa.sum() <= 0 else end} has no spots")
    mu_a, mu_b = wa @ Y / wa.sum(), wb @ Y / wb.sum()
    v = mu_b - mu_a
    if not np.any(v):
        raise ValueError(f"domains {start} and {end} have the same mean")
    g = (Y - mu_a) @ v / (v @ v)
    if W is not None and steps:
        deg = np.asarray(W.sum(1)).ravel()
        Wn = sp.diags(np.where(deg > 0, 1 / np.maximum(deg, 1e-12), 0.0)) @ W
        for _ in range(int(steps)):
            g = np.where(deg > 0, 0.5 * g + 0.5 * (Wn @ g), g)
    return g, {"start": int(start), "end": int(end), "steps": int(steps), "distance": float(np.sqrt(v @ v))}


def calibration(p_max, correct, bins=(0.0, 0.5, 0.6, 0.7, 0.8, 0.9, 0.95, 1.0001)) -> list[dict]:
    """Per bin of the most likely domain's probability: spots, mean probability, share correct."""
    p_max, correct = np.asarray(p_max, float), np.asarray(correct, bool)
    out = []
    for lo, hi in zip(bins[:-1], bins[1:], strict=True):
        m = (p_max >= lo) & (p_max < hi)
        if m.any():
            out.append({"bin": f"{lo:.2f}–{min(hi, 1):.2f}", "spots": int(m.sum()), "mean_p": float(p_max[m].mean()),
                        "correct": float(correct[m].mean())})
    return out
