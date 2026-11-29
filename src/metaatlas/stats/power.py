"""Power by simulation (task M5.5): how many donors per group a design needs.

    from metaatlas.stats.power import power
    power("feature", n_per_group=[8, 15, 30], effect=0.2, donor_sd=0.15, reps=500)

Estimate the effect and the donor standard deviation from a pilot (the log fold change and the
residual SD of a feature model, or the logit difference and SD of a composition model). The
simulation fits the same model the analysis uses; for the feature model the analytic power of
the t-test is given alongside (`analytic`).
"""
from __future__ import annotations

import numpy as np
import pandas as pd
from scipy import stats

from . import composition, features, simulate
from .design import build


def analytic_t(n_per_group, effect, sd, alpha=0.05, extra_terms=0):
    """Power of a two-sided two-sample t-test on unit-level values (noncentral t)."""
    n = 2 * n_per_group
    df = n - 2 - extra_terms
    se = sd * np.sqrt(2 / n_per_group)
    nc = effect / se
    crit = stats.t.ppf(1 - alpha / 2, df)
    return float(stats.nct.sf(crit, df, nc) + stats.nct.cdf(-crit, df, nc))


def _one(kind, rng, n, effect, sd, model, alpha):
    if kind == "feature":
        s = simulate.features(rng, n, effect, donor_sd=sd, datasets=(1, 1), dataset_sd=0.0)
        d = build(s.design, ["REF", "AKI"], reference="REF")
        r = features.donor_mean(s.unit_values, d, "AKI", "REF")
        return r["p"] < alpha, r["estimate"]
    s = simulate.composition_logit(rng, n, effect, sd=sd)
    d = build(s.design, ["REF", "AKI"], reference="REF")
    r = composition.fit(model, s.counts, d, "AKI", "REF")
    row = r[r["cell_type"] == s.target].iloc[0]
    hit = bool(row["credible"]) if model == "bayesian" else row["p"] < alpha
    return hit, row["estimate"]


def power(kind="feature", n_per_group=(8, 15, 30), effect=0.2, donor_sd=0.15, reps=500, alpha=0.05,
          model="propeller", seed=0) -> pd.DataFrame:
    rows = []
    for n in np.atleast_1d(n_per_group):
        rng = np.random.default_rng([seed, int(n)])
        hits, ests = zip(*(_one(kind, rng, int(n), effect, donor_sd, model, alpha) for _ in range(reps)), strict=True)
        p = float(np.mean(hits))
        rows.append({"kind": kind, "model": model if kind == "composition" else "donor-mean", "n_per_group": int(n),
                     "effect": effect, "donor_sd": donor_sd, "reps": reps, "power": p,
                     "power_se": float(np.sqrt(p * (1 - p) / reps)), "mean_estimate": float(np.mean(ests)),
                     "analytic": analytic_t(int(n), effect, donor_sd, alpha) if kind == "feature" else np.nan})
    return pd.DataFrame(rows)
