"""One trajectory seen by several technologies (E4.10, integrated deliverables 3 and 4).

A trajectory, such as PT repair, is fitted in each technology on states defined in that
technology's own space (E4.15): snRNA-seq and Xenium on genes, imaging on protein markers and
morphology. Visium sees it through the state fractions of its spots (E4.7b). Each technology then
gives every donor a **progression**:

- `mean pseudotime`: the mean over the donor's cells in the trajectory (Visium: over its spots,
  each weighted by its share of the trajectory's type);
- `share <end>`: for a branching trajectory, the share of the donor's cells past the branch point
  that are on the lineage ending in `<end>` (Visium: from the fractions of the states past the
  branch point).

**Concordance between technologies** is computed like M6's concordance of proportions (Lin's CCC,
Bland–Altman), with one difference. Pseudotime has no common unit across technologies: each is
scaled 0–1 within its own run, over cells whose spread differs between technologies (a Visium
spot averages several cells). So `mean pseudotime` is compared after standardising each
technology's values across the donors measured in both, and its CCC then equals Pearson's r.
Lineage shares are proportions on the same scale everywhere, and are compared as they are.

**Expected agreement under sampling.** A donor's value is estimated from a finite number of cells
(or spots), so even two technologies measuring exactly the same donor values would not agree
perfectly. Each donor's sampling variance is estimated by a bootstrap over its cells. The expected
range of the CCC is then simulated: shared donor values (the two technologies' mean, shrunk to the
between-donor variance each technology shows beyond its sampling variance) plus each technology's
sampling noise. A
pair whose CCC is below that range disagrees beyond sampling.

**Trajectories in the tissue** (`by_region`): per donor and spatial unit (an E3 niche, an E4.7
domain, or any label of cells or spots), the mean pseudotime and the lineage shares.
"""
from __future__ import annotations

import numpy as np
import pandas as pd

from ..integrate.concordance import bland_altman, lin_ccc

PSEUDOTIME = "mean pseudotime"


def past_branch(t: pd.DataFrame, info: dict) -> tuple[np.ndarray, np.ndarray, list[str]]:
    """For a Slingshot trajectory with several declared ends: which cells are past the trunk (one
    declared lineage's weight clearly, by 0.5, above another's), the end of each cell's main
    lineage, and the ends. Empty for other trajectories."""
    lin = info.get("lineage_of_end") or {}
    if info.get("method") != "slingshot" or len(lin) < 2:
        return np.zeros(len(t), bool), np.array([], dtype=object), []
    wcols = {e: f"weight_{j}" for e, j in lin.items() if j and f"weight_{j}" in t.columns}
    if not wcols:
        return np.zeros(len(t), bool), np.array([], dtype=object), []
    W = t[list(wcols.values())].to_numpy(float)
    top = W.max(1)
    off = (W < top[:, None] - 0.5).any(1)
    main = np.array(list(wcols), dtype=object)[W.argmax(1)]
    return off, main, list(wcols)


def donor_progression(t: pd.DataFrame, info: dict, unit="unit", min_cells=1) -> tuple[pd.DataFrame, list[str]]:
    """Per unit: `mean pseudotime` and, for Slingshot with several declared ends, `share <end>`
    among the cells past the trunk. `t`: a trajectory table (pseudotime, weights) with a `unit`
    column. Units with fewer than `min_cells` cells are left out (noted)."""
    t = t[t["pseudotime"].notna()]
    notes = []
    n = t.groupby(unit).size()
    few = sorted(n[n < min_cells].index)
    if few:
        notes.append(f"{len(few)} unit(s) with fewer than {min_cells} cells in the trajectory are left out")
    t = t[~t[unit].isin(few)]
    rows = [{"unit": u, "measure": PSEUDOTIME, "value": float(g["pseudotime"].mean()), "cells": len(g)}
            for u, g in t.groupby(unit)]
    off, main, ends = past_branch(t, info)
    if ends:
        for u, g in t.assign(_off=off, _main=main).groupby(unit):
            past = g[g["_off"]]
            for e in ends:
                rows.append({"unit": u, "measure": f"share {e}",
                             "value": float((past["_main"] == e).mean()) if len(past) else np.nan,
                             "cells": len(past)})
    return pd.DataFrame(rows, columns=["unit", "measure", "value", "cells"]), notes


def _boot_cells(t, info, unit, reps, rng) -> pd.DataFrame:
    """Bootstrap variance of each unit's measures, resampling its cells."""
    off, main, ends = past_branch(t, info)
    pt = t["pseudotime"].to_numpy(float)
    rows = []
    for u, ix in t.groupby(unit).indices.items():
        ix = np.asarray(ix)
        draws = rng.integers(0, len(ix), (reps, len(ix)))
        sel = ix[draws]
        rows.append({"unit": u, "measure": PSEUDOTIME, "var": float(pt[sel].mean(1).var(ddof=1))})
        for e in ends:
            o, hit = off[sel], (main[sel] == e) & off[sel]
            with np.errstate(invalid="ignore", divide="ignore"):
                v = hit.sum(1) / o.sum(1)
            rows.append({"unit": u, "measure": f"share {e}", "var": float(np.nanvar(v, ddof=1))})
    return pd.DataFrame(rows)


def cells_progression(trajectory: pd.DataFrame, info: dict, technology: str, unit_of=None, reps=200,
                      min_cells=20, seed=0) -> pd.DataFrame:
    """Per donor (or `unit_of`: dataset -> unit) of one technology's trajectory table: technology,
    unit, measure, value, cells, var (the bootstrap variance)."""
    t = trajectory[trajectory["pseudotime"].notna()].copy()
    t["unit"] = t["dataset"].map(unit_of) if unit_of is not None else t["donor"]
    t = t[t["unit"].notna()]
    n = t.groupby("unit").size()
    t = t[t["unit"].isin(n[n >= min_cells].index)]
    out, _ = donor_progression(t, info)
    v = _boot_cells(t.reset_index(drop=True), info, "unit", reps, np.random.default_rng(seed))
    return out.merge(v, on=["unit", "measure"], how="left").assign(technology=technology)


def spots_progression(spots: pd.DataFrame, reference: dict, technology="visium", unit_of=None, reps=200,
                      min_share=0.05, min_spots=10, seed=0) -> pd.DataFrame:
    """Per donor of Visium spot states (`deconvolution.spot_states` frames with `dataset`, and
    `donor` or `unit_of`). A spot counts by its share of the trajectory's type. `share <end>`:
    the summed fractions of the states on that end's lineage over those of every lineage past the
    branch point."""
    split = reference["states"]
    typ = split["type"]
    cols = {c: v for c, v in split["columns"].items() if c in spots.columns}
    s = spots.copy()
    s["unit"] = s["dataset"].map(unit_of) if unit_of is not None else s["donor"]
    s = s[s["unit"].notna() & np.isfinite(s["pseudotime"].to_numpy(float)) & (s[typ] >= min_share)]
    ends = sorted({v["lineage"] for v in cols.values() if v.get("lineage")})
    rng = np.random.default_rng(seed)
    rows = []
    for u, g in s.groupby("unit"):
        if len(g) < min_spots:
            continue
        w = g[typ].to_numpy(float)
        pt = g["pseudotime"].to_numpy(float)
        lin = {e: (g[[c for c, v in cols.items() if v.get("lineage") == e]].fillna(0).to_numpy(float).sum(1) * w)
               for e in ends}
        past = sum(lin.values()) if ends else None
        est = _spot_measures(np.arange(len(g)), pt, w, lin, past)
        boot = [_spot_measures(rng.integers(0, len(g), len(g)), pt, w, lin, past) for _ in range(reps)]
        for k, v in est.items():
            rows.append({"unit": u, "measure": k, "value": v, "cells": len(g),
                         "var": float(np.nanvar([b[k] for b in boot], ddof=1))})
    return pd.DataFrame(rows, columns=["unit", "measure", "value", "cells", "var"]).assign(technology=technology)


def _spot_measures(ix, pt, w, lin, past) -> dict:
    m = {PSEUDOTIME: float((pt[ix] * w[ix]).sum() / w[ix].sum())}
    for e, v in lin.items():
        d = past[ix].sum()
        m[f"share {e}"] = float(v[ix].sum() / d) if d > 0 else np.nan
    return m


def _expected(x, y, vx, vy, standardise, reps=1000, seed=0, level=0.95) -> dict:
    """The CCC's and Pearson's ranges if both technologies measured the same donor values, with
    their own donor-level error variances (see the module docstring)."""
    rng = np.random.default_rng(seed)
    m = (x + y) / 2
    # under agreement both share the donors' values: their variance is each technology's spread
    # across donors less its error variance (not the pair's covariance, which is what is tested)
    s_between = max(float(np.mean([x.var(ddof=1) - np.mean(vx), y.var(ddof=1) - np.mean(vy)])), 0.0)
    v_m = float(m.var(ddof=1))
    k = np.sqrt(s_between / v_m) if v_m > 0 else 0.0
    mu = m.mean() + k * (m - m.mean())
    cs, rs = [], []
    for _ in range(reps):
        a = mu + rng.normal(0, np.sqrt(np.maximum(vx, 0)))
        b = mu + rng.normal(0, np.sqrt(np.maximum(vy, 0)))
        if a.std() == 0 or b.std() == 0:
            continue
        rs.append(float(np.corrcoef(a, b)[0, 1]))
        if standardise:
            a, b = (a - a.mean()) / a.std(), (b - b.mean()) / b.std()
        cs.append(lin_ccc(a, b)["ccc"])
    cs, rs = np.array([v for v in cs if np.isfinite(v)]), np.array(rs)
    q = (1 - level) / 2
    if not len(cs):
        return dict.fromkeys(("expected_ccc", "expected_low", "expected_high", "expected_r", "expected_r_low"), np.nan)
    return {"expected_ccc": float(np.median(cs)), "expected_low": float(np.quantile(cs, q)),
            "expected_high": float(np.quantile(cs, 1 - q)), "expected_r": float(np.median(rs)),
            "expected_r_low": float(np.quantile(rs, q))}


def replicate_variance(per_dataset: pd.DataFrame, donor_of: dict) -> dict:
    """Donor-level technical variance per technology and measure, from donors measured in more
    than one dataset (section) of a technology: the mean within-donor variance of the datasets'
    values less their mean bootstrap variance (at least 0). `per_dataset`: a progression table
    whose units are datasets. Returns {technology: {measure: variance}} (only where replicates
    exist)."""
    d = per_dataset.assign(donor=per_dataset["unit"].map(donor_of)).dropna(subset=["donor", "value"])
    out = {}
    for (tech, meas), g in d.groupby(["technology", "measure"]):
        reps = g.groupby("donor").filter(lambda x: len(x) > 1)
        if reps.empty:
            continue
        within = float(reps.groupby("donor")["value"].var(ddof=1).mean())
        out.setdefault(tech, {})[meas] = max(within - float(reps["var"].mean()), 0.0)
    return out


def concordance(long: pd.DataFrame, pairs=None, level=0.95, reps=1000, seed=0, technical=None) -> pd.DataFrame:
    """Per technology pair and measure, over the donors with both: Lin's CCC (mean pseudotime
    standardised), Bland–Altman, Pearson and Spearman, and the expected CCC and Pearson with their
    ranges. Each donor's error variance is its bootstrap variance plus, where given, the
    technology's donor-level technical variance (`technical`: {technology: {measure: variance}},
    e.g. from `replicate_variance`). `verdict`: `agree` (CCC within or above its range), `biased`
    (Pearson within its range, CCC below: the same ordering of donors on different levels; see
    the Bland–Altman bias), `disagree` (Pearson below its range)."""
    from scipy import stats
    technical = technical or {}
    techs = list(dict.fromkeys(long["technology"]))
    pairs = pairs or [(a, b) for i, a in enumerate(techs) for b in techs[i + 1:]]
    rows = []
    for a, b in pairs:
        for meas in sorted(set(long["measure"])):
            w = long[long["measure"] == meas].pivot_table(index="unit", columns="technology",
                                                          values=["value", "var"], aggfunc="first")
            if a not in w["value"].columns or b not in w["value"].columns:
                continue
            both = w["value"][[a, b]].dropna().index
            if len(both) < 3:
                continue
            x, y = w["value"][a].loc[both].to_numpy(float), w["value"][b].loc[both].to_numpy(float)
            ta = float(technical.get(a, {}).get(meas, 0.0))
            tb = float(technical.get(b, {}).get(meas, 0.0))
            vx = w["var"][a].loc[both].to_numpy(float) + ta
            vy = w["var"][b].loc[both].to_numpy(float) + tb
            std = meas == PSEUDOTIME
            if std:
                if x.std() == 0 or y.std() == 0:
                    continue
                vx, vy = vx / x.var(), vy / y.var()
                xs, ys = (x - x.mean()) / x.std(), (y - y.mean()) / y.std()
            else:
                xs, ys = x, y
            e = _expected(xs, ys, vx, vy, std, reps, seed, level)
            c = lin_ccc(xs, ys, level)
            r = float(stats.pearsonr(x, y)[0])
            verdict = ("agree" if np.isfinite(e["expected_low"]) and c["ccc"] >= e["expected_low"] else
                       "biased" if np.isfinite(e["expected_r_low"]) and r >= e["expected_r_low"] else "disagree")
            rows.append({"a": a, "b": b, "measure": meas, "scale": "standardised" if std else "share",
                         "donors": len(both), **c, **bland_altman(xs, ys, level),
                         "pearson_r": r, "spearman_rho": float(stats.spearmanr(x, y)[0]), **e,
                         "technical_a": ta, "technical_b": tb, "verdict": verdict})
    return pd.DataFrame(rows)


def by_region(t: pd.DataFrame, info: dict | None = None, region="region", unit="donor", weight=None) -> pd.DataFrame:
    """Per unit and spatial region (a niche, a domain, a label): cells (or the weights' sum), the
    mean pseudotime and, for a branching trajectory (`info`, cells only), the share of each end's
    lineage among the cells past the branch point."""
    t = t[t["pseudotime"].notna() & t[region].notna()]
    w = t[weight].to_numpy(float) if weight else np.ones(len(t))
    t = t.assign(_w=w, _wp=w * t["pseudotime"].to_numpy(float))
    g = t.groupby([unit, region])
    out = g.agg(cells=("_w", "sum"), _wp=("_wp", "sum")).reset_index()
    out[PSEUDOTIME] = out.pop("_wp") / out["cells"]
    if info is not None and weight is None:
        off, main, ends = past_branch(t, info)
        if ends:
            tt = t.assign(_off=off, _main=main)
            for e in ends:
                s = tt[tt["_off"]].groupby([unit, region])["_main"].apply(lambda m, e=e: float((m == e).mean()))
                out = out.merge(s.rename(f"share {e}").reset_index(), on=[unit, region], how="left")
    return out
