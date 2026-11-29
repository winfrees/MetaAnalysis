"""Least squares for unit-level responses, with contrast tests, limma-style empirical Bayes
moderation and leave-one-unit-out influence.

`ols(Y, X)` fits each column of Y (e.g. one per cell type) on the same design. `moderate`
squeezes the residual variances towards a common prior as limma's `eBayes` does (non-robust,
no trend): the prior degrees of freedom d0 and scale s0² are estimated from the variances by the
method of moments on their logs (limma's `fitFDist`).
"""
from __future__ import annotations

from dataclasses import dataclass

import numpy as np
from scipy import special, stats


@dataclass
class Fit:
    beta: np.ndarray        # p × m
    sigma2: np.ndarray      # m residual variances
    df: int                 # residual degrees of freedom
    xtx_inv: np.ndarray     # p × p
    df_prior: float = 0.0   # 0 = no moderation; inf = all variances set to the prior
    s2_prior: float = np.nan

    @property
    def s2_post(self):
        if self.df_prior == 0:
            return self.sigma2
        if np.isinf(self.df_prior):
            return np.full_like(self.sigma2, self.s2_prior)
        return (self.df_prior * self.s2_prior + self.df * self.sigma2) / (self.df_prior + self.df)

    @property
    def df_total(self):
        return self.df + self.df_prior

    def contrast(self, c, level=0.95):
        """Per response: estimate, SE, t (or z), p, CI for the contrast c·beta."""
        c = np.asarray(c, float)
        est = c @ self.beta
        se = np.sqrt(self.s2_post * float(c @ self.xtx_inv @ c))
        with np.errstate(divide="ignore", invalid="ignore"):
            t = est / se
        dft = self.df_total
        if np.isinf(dft):
            p = 2 * stats.norm.sf(np.abs(t))
            q = stats.norm.ppf(0.5 + level / 2)
        else:
            p = 2 * stats.t.sf(np.abs(t), dft)
            q = stats.t.ppf(0.5 + level / 2, dft)
        return {"estimate": est, "se": se, "statistic": t, "p": p, "ci_low": est - q * se,
                "ci_high": est + q * se, "df": np.full_like(est, dft)}


def ols(Y, X) -> Fit:
    Y = np.asarray(Y, float)
    if Y.ndim == 1:
        Y = Y[:, None]
    X = np.asarray(X, float)
    n, p = X.shape
    if n <= p:
        raise ValueError(f"{n} units for {p} model terms: no residual degrees of freedom")
    xtx_inv = np.linalg.inv(X.T @ X)
    beta = xtx_inv @ X.T @ Y
    resid = Y - X @ beta
    sigma2 = (resid ** 2).sum(0) / (n - p)
    return Fit(beta, sigma2, n - p, xtx_inv)


def trigamma_inverse(x):
    """y with trigamma(y) = x (limma's Newton iteration)."""
    x = np.asarray(x, float)
    y = 0.5 + 1 / x
    for _ in range(50):
        tri = special.polygamma(1, y)
        dif = tri * (1 - tri / x) / special.polygamma(2, y)
        y = y + dif
        if np.all(-dif / y < 1e-8):
            break
    return y


def fit_f_dist(s2, df):
    """limma's fitFDist (no covariate): the prior (s0², d0) of the variances."""
    s2 = np.asarray(s2, float)
    ok = np.isfinite(s2) & (s2 > 0)
    s2 = s2[ok]
    if len(s2) < 2:
        return np.nan, 0.0
    z = np.log(s2)
    e = z - special.digamma(df / 2) + np.log(df / 2)
    emean = e.mean()
    evar = ((e - emean) ** 2).sum() / (len(e) - 1) - special.polygamma(1, df / 2)
    if evar > 0:
        d0 = 2 * float(trigamma_inverse(evar))
        s20 = float(np.exp(emean + special.digamma(d0 / 2) - np.log(d0 / 2)))
    else:
        d0, s20 = np.inf, float(np.exp(emean))
    return s20, d0


def moderate(fit: Fit) -> Fit:
    s20, d0 = fit_f_dist(fit.sigma2, fit.df)
    return Fit(fit.beta, fit.sigma2, fit.df, fit.xtx_inv, d0, s20)


def influence(Y, X, c):
    """Leave-one-unit-out: per unit, how much the contrast estimate moves (per response)."""
    Y = np.asarray(Y, float)
    if Y.ndim == 1:
        Y = Y[:, None]
    X = np.asarray(X, float)
    full = np.asarray(c) @ ols(Y, X).beta
    out = np.full((X.shape[0], Y.shape[1]), np.nan)
    for i in range(X.shape[0]):
        keep = np.arange(X.shape[0]) != i
        try:
            if np.linalg.matrix_rank(X[keep]) == X.shape[1] and keep.sum() > X.shape[1]:
                out[i] = np.asarray(c) @ ols(Y[keep], X[keep]).beta - full
        except np.linalg.LinAlgError:
            pass
    return out
