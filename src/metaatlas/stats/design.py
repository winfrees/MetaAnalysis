"""Design matrices for the unit-level models (M5): group, covariates and batch.

The groups are coded against a reference group (treatment coding), categorical covariates
and batch variables as indicator columns against their first level (sorted), and numeric
covariates as they are. Units with a missing covariate or batch value are left out of the
model, and counted. A contrast "A vs B" is the difference of the two groups' coefficients
(the reference group's coefficient is 0).
"""
from __future__ import annotations

from dataclasses import dataclass, field

import numpy as np
import pandas as pd


@dataclass
class Design:
    X: pd.DataFrame                    # units × columns (Intercept, group[A], …)
    units: list                        # the units in the model, in row order
    groups: pd.Series                  # each unit's group
    reference: str
    dropped: dict = field(default_factory=dict)   # unit -> why it is not in the model
    notes: list = field(default_factory=list)

    def contrast(self, a: str, b: str) -> np.ndarray:
        c = np.zeros(self.X.shape[1])
        for g, sign in ((a, 1.0), (b, -1.0)):
            if g == self.reference:
                continue
            col = f"group[{g}]"
            if col not in self.X.columns:
                raise ValueError(f"group {g!r} has no units in the model")
            c[list(self.X.columns).index(col)] += sign
        return c

    def n_per_group(self, *groups):
        return {g: int((self.groups == g).sum()) for g in groups}


def _numeric(s: pd.Series) -> bool:
    """Numbers (e.g. eGFR) are numeric; text such as an age band "40-49" is a category."""
    v = pd.to_numeric(s, errors="coerce")
    return bool(s.notna().any()) and int(v.notna().sum()) == int(s.notna().sum())


def build(design: pd.DataFrame, groups: list[str], covariates=(), batch=(), reference: str | None = None,
          unit_col="unit", group_col="group") -> Design:
    d = design.copy()
    dropped = {}
    terms = list(covariates) + list(batch)
    for t in terms:
        if t not in d.columns:
            raise ValueError(f"the design has no column {t!r}")
    keep = d[group_col].isin(groups)
    for u in d.loc[~keep, unit_col]:
        dropped[u] = "not in a compared group"
    d = d[keep]
    missing = d[terms].isna().any(axis=1) if terms else pd.Series(False, index=d.index)
    for _, row in d[missing].iterrows():
        dropped[row[unit_col]] = "missing " + ", ".join(t for t in terms if pd.isna(row[t]))
    d = d[~missing].sort_values(unit_col).reset_index(drop=True)
    present = [g for g in groups if (d[group_col] == g).any()]
    reference = reference if reference in present else (present[0] if present else groups[0])
    cols = {"Intercept": np.ones(len(d))}
    for g in present:
        if g != reference:
            cols[f"group[{g}]"] = (d[group_col] == g).astype(float).to_numpy()
    notes = []
    for t in terms:
        s = d[t]
        if _numeric(s):
            cols[t] = pd.to_numeric(s).astype(float).to_numpy()
            continue
        levels = sorted(s.astype(str).unique())
        if len(levels) < 2:
            notes.append(f"{t} has one level ({levels[0] if levels else 'none'}) in the model: left out")
            continue
        for lev in levels[1:]:
            cols[f"{t}[{lev}]"] = (s.astype(str) == lev).astype(float).to_numpy()
    X = pd.DataFrame(cols)
    rank = np.linalg.matrix_rank(X.to_numpy()) if len(X) else 0
    if rank < X.shape[1]:
        # Drop columns that are linear combinations of earlier ones (e.g. a batch level that only
        # occurs in one group, confounded with it), keeping the group columns.
        kept = []
        for c in X.columns:
            trial = kept + [c]
            if np.linalg.matrix_rank(X[trial].to_numpy()) == len(trial):
                kept.append(c)
            else:
                notes.append(f"{c} is confounded with other terms (not estimable): left out")
        X = X[kept]
    return Design(X, list(d[unit_col]), d[group_col].reset_index(drop=True), reference, dropped, notes)
