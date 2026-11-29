"""Cross-modal concordance (task M6.3): do two modalities agree on a donor's cell type abundance?

For each node of the hierarchy present in both modalities, over the donors measured in both:

- **Lin's concordance correlation coefficient** (CCC) between the two modalities' values,
  2 s_xy / (s_x² + s_y² + (x̄ − ȳ)²), with the population (1/n) moments as Lin (1989) defines
  it, and a confidence interval from Fisher's z (Lin 1989, eq. 5 approximation);
- **Bland–Altman**: the bias (mean of b − a), the SD of the differences, the 95% limits of
  agreement, and a t-test of bias 0 (with a 95% CI of the bias);
- Pearson's r, for comparison: a high r with a low CCC means "related, but not on the same scale".

The values are proportions, or logits of proportions (scale: logit) with the pseudocount
propeller uses, so a bias on the logit scale reads as a log odds ratio.
"""
from __future__ import annotations

import numpy as np
import pandas as pd
from scipy import stats


def lin_ccc(x, y, level=0.95) -> dict:
    x, y = np.asarray(x, float), np.asarray(y, float)
    n = len(x)
    if n < 3:
        return {"ccc": np.nan, "ccc_low": np.nan, "ccc_high": np.nan}
    mx, my = x.mean(), y.mean()
    sx2, sy2 = ((x - mx) ** 2).mean(), ((y - my) ** 2).mean()
    sxy = ((x - mx) * (y - my)).mean()
    denom = sx2 + sy2 + (mx - my) ** 2
    if denom == 0:
        return {"ccc": np.nan, "ccc_low": np.nan, "ccc_high": np.nan}
    rc = 2 * sxy / denom
    r = sxy / np.sqrt(sx2 * sy2) if sx2 > 0 and sy2 > 0 else np.nan
    u = (mx - my) / (sx2 * sy2) ** 0.25 if sx2 > 0 and sy2 > 0 else np.nan
    if abs(rc) >= 1 or not np.isfinite(r) or abs(r) >= 1:
        return {"ccc": float(rc), "ccc_low": np.nan, "ccc_high": np.nan}
    # Lin (1989): the variance of z = atanh(rc)
    var_z = ((1 - r ** 2) * rc ** 2 / ((1 - rc ** 2) * r ** 2)
             + 2 * rc ** 3 * (1 - rc) * u ** 2 / (r * (1 - rc ** 2) ** 2)
             - rc ** 4 * u ** 4 / (2 * r ** 2 * (1 - rc ** 2) ** 2)) / (n - 2)
    q = stats.norm.ppf(0.5 + level / 2)
    z = np.arctanh(rc)
    se = np.sqrt(max(var_z, 0.0))
    return {"ccc": float(rc), "ccc_low": float(np.tanh(z - q * se)), "ccc_high": float(np.tanh(z + q * se))}


def bland_altman(a, b, level=0.95) -> dict:
    a, b = np.asarray(a, float), np.asarray(b, float)
    d = b - a
    n = len(d)
    if n < 2:
        return {"bias": float(d.mean()) if n else np.nan, "sd": np.nan, "loa_low": np.nan, "loa_high": np.nan,
                "bias_low": np.nan, "bias_high": np.nan, "t": np.nan, "p": np.nan}
    bias, sd = float(d.mean()), float(d.std(ddof=1))
    q = stats.norm.ppf(0.5 + level / 2)
    se = sd / np.sqrt(n)
    tq = stats.t.ppf(0.5 + level / 2, n - 1)
    t = bias / se if se > 0 else np.inf * np.sign(bias) if bias else np.nan
    p = float(2 * stats.t.sf(abs(t), n - 1)) if np.isfinite(t) else (0.0 if bias else np.nan)
    return {"bias": bias, "sd": sd, "loa_low": bias - q * sd, "loa_high": bias + q * sd,
            "bias_low": bias - tq * se, "bias_high": bias + tq * se, "t": float(t), "p": p}


def logit(count, total, k):
    """propeller's transform: logit((count + 0.5) / (total + 0.5 k))."""
    p = (np.asarray(count, float) + 0.5) / (np.asarray(total, float) + 0.5 * k)
    return np.log(p / (1 - p))


def concordance(long: pd.DataFrame, a: str, b: str, scale="proportion", level=0.95) -> pd.DataFrame:
    """long: donor, modality, depth, node, count, total, proportion (present cells only).
    One row per (depth, node) in both modalities."""
    rows = []
    for (depth, node), part in long[long["modality"].isin([a, b])].groupby(["depth", "node"], sort=True):
        k = long[(long["depth"] == depth)].groupby("modality")["node"].nunique()
        wide = part.pivot_table(index="donor", columns="modality",
                                values=["count", "total", "proportion"], aggfunc="first")
        if a not in wide["proportion"].columns or b not in wide["proportion"].columns:
            continue
        both = wide["proportion"][[a, b]].dropna().index
        if scale == "logit":
            x = logit(wide["count"][a].loc[both], wide["total"][a].loc[both], k.get(a, 1))
            y = logit(wide["count"][b].loc[both], wide["total"][b].loc[both], k.get(b, 1))
        else:
            x = wide["proportion"][a].loc[both].to_numpy(float)
            y = wide["proportion"][b].loc[both].to_numpy(float)
        r = stats.pearsonr(x, y)[0] if len(both) >= 3 and np.std(x) > 0 and np.std(y) > 0 else np.nan
        rows.append({"a": a, "b": b, "depth": int(depth), "node": node, "scale": scale, "n_donors": len(both),
                     "mean_a": float(np.mean(x)) if len(both) else np.nan,
                     "mean_b": float(np.mean(y)) if len(both) else np.nan,
                     **lin_ccc(x, y, level), "pearson_r": float(r), **bland_altman(x, y, level)})
    return pd.DataFrame(rows)
