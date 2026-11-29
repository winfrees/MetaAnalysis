"""The model agreement view (task M5.1a, decision D4): the composition models side by side.

For each contrast and cell type, each model's estimate (on its own scale), its direction and
whether it is significant (q < alpha; for the Bayesian model, a credible effect). A cell type is
flagged when the models disagree on the direction of a significant effect, or on significance.
Directions are compared only where an effect is significant somewhere, since the sign of a
near-zero estimate means nothing.
"""
from __future__ import annotations

import numpy as np
import pandas as pd


def significant(row, alpha):
    if row.get("model") == "bayesian":
        return bool(row.get("credible"))
    q = row.get("q", row.get("p"))
    return bool(np.isfinite(q) and q < alpha)


def agreement(results: pd.DataFrame, alpha=0.05) -> pd.DataFrame:
    """results: rows with contrast, cell_type, model, estimate, q (or credible)."""
    comp = results[results["kind"] == "composition"] if "kind" in results.columns else results
    rows = []
    for (outcome, contrast, ct), part in comp.groupby(["outcome", "contrast", "cell_type"], sort=True):
        part = part[~part.get("reference", pd.Series(False, index=part.index)).fillna(False).astype(bool)]
        if part["model"].nunique() < 2:
            continue
        row = {"outcome": outcome, "contrast": contrast, "cell_type": ct}
        sig, signs = {}, {}
        for _, r in part.iterrows():
            m = r["model"]
            row[f"{m}: estimate"] = r["estimate"]
            sig[m] = significant(r, alpha)
            signs[m] = int(np.sign(r["estimate"])) if np.isfinite(r["estimate"]) else 0
            row[f"{m}: significant"] = sig[m]
        significant_signs = {signs[m] for m in sig if sig[m] and signs[m] != 0}
        row["disagree_direction"] = len(significant_signs) > 1 or (
            any(sig.values()) and len({s for s in signs.values() if s != 0}) > 1)
        row["disagree_significance"] = len(set(sig.values())) > 1
        row["flagged"] = row["disagree_direction"] or row["disagree_significance"]
        rows.append(row)
    return pd.DataFrame(rows)
