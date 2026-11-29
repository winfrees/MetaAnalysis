"""Feature models (task M5.2): is a marker (or size, shape …) different between groups, per cell type?

Responses are on the log scale, so effects are log fold changes (reported also as fold changes).
The donor, not the cell, is the unit of replication (PLAN §6):

- **donor-mean**: one value per unit (the mean over its cells), ordinary least squares with
  covariates and batch. Used when each unit has one dataset.
- **mixed**: one value per dataset (the mean over its cells), a linear mixed model with the
  donor as a random intercept (REML, statsmodels MixedLM), for donors with several datasets.
  The Wald statistic is referred to a t distribution with (donors − fixed effects) degrees of
  freedom. A random-effect variance at zero is reported as a singular fit.
- **auto** (default): mixed when some donor has more than one dataset, else donor-mean.

A test on all cells pooled (cells as replicates) is not offered: it ignores the donor variance
and finds differences that are not there (requirement VV-STAT-02 shows how often).
"""
from __future__ import annotations

import warnings

import numpy as np
import pandas as pd
from scipy import stats

from . import linear
from .design import Design


def _log(x):
    x = np.asarray(x, float)
    with np.errstate(divide="ignore", invalid="ignore"):
        return np.where(x > 0, np.log(x), np.nan)


def donor_mean(values: pd.Series, design: Design, a, b, level=0.95) -> dict:
    """values: unit -> mean. One response."""
    y = _log(values.reindex(design.units).to_numpy())
    ok = np.isfinite(y)
    X = design.X.to_numpy()[ok]
    warn = []
    if (~ok).any():
        warn.append(f"{int((~ok).sum())} unit(s) without a (positive) value left out")
    fit = linear.ols(y[ok], X)
    r = fit.contrast(design.contrast(a, b), level)
    return {k: float(v[0]) for k, v in r.items()} | {"model": "donor-mean", "warnings": "; ".join(warn)}


def mixed(values: pd.DataFrame, design: Design, a, b, level=0.95) -> dict:
    """values: rows of (dataset, donor, mean). A random intercept per donor."""
    import statsmodels.api as sm
    from statsmodels.tools.sm_exceptions import ConvergenceWarning
    d = values.copy()
    d["y"] = _log(d["mean"])
    d = d[np.isfinite(d["y"]) & d["donor"].isin(design.units)]
    X = design.X.set_index(pd.Index(design.units)).loc[d["donor"]].to_numpy()
    warn = []
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        res = sm.MixedLM(d["y"].to_numpy(), X, groups=d["donor"].to_numpy()).fit(reml=True)
    for w in caught:
        if issubclass(w.category, ConvergenceWarning) or "converge" in str(w.message).lower():
            warn.append(f"mixed model: {str(w.message).splitlines()[0]}")
    if not res.converged:
        warn.append("mixed model did not converge")
    re_var = float(np.asarray(res.cov_re).ravel()[0]) if np.size(res.cov_re) else 0.0
    boundary = any("boundary" in str(w.message).lower() for w in caught)
    if re_var < 1e-8 or boundary:
        warn.append("singular fit: the donor variance is estimated at 0 (the model reduces to pooling datasets)")
    c = design.contrast(a, b)
    p = X.shape[1]
    beta = np.asarray(res.fe_params)[:p]
    cov = np.asarray(res.cov_params())[:p, :p]
    est = float(c @ beta)
    se = float(np.sqrt(c @ cov @ c))
    z = est / se
    # a t reference with the between-donor residual df (donors − fixed effects): the group is a
    # donor-level term, and with few donors a normal reference is anticonservative (VV-STAT-01)
    df = max(1, int(d["donor"].nunique()) - p)
    q = stats.t.ppf(0.5 + level / 2, df)
    return {"estimate": est, "se": se, "statistic": z, "p": float(2 * stats.t.sf(abs(z), df)),
            "ci_low": est - q * se, "ci_high": est + q * se, "df": float(df), "model": "mixed",
            "donor_variance": re_var, "warnings": "; ".join(dict.fromkeys(warn))}


def choose(dataset_values: pd.DataFrame | None) -> str:
    if dataset_values is None or dataset_values.empty:
        return "donor-mean"
    return "mixed" if dataset_values.groupby("donor")["dataset"].nunique().max() > 1 else "donor-mean"
