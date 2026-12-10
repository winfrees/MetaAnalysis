"""Visium spots as neighbourhoods (extension E3, task E3.2), with the optional
deconvolution-bias correction (E3.5).

A Visium spot is already a window: a 55 µm disc in a ~10 µm section. Its composition comes
from deconvolution (`metaatlas.deconvolution`: a stored `method@reference`, run as a
pipeline or imported). It is a **probability**, not counted cells (§0 of the plan: Visium
neighbourhoods are probability based). A spot window carries **expected counts**: the spot's
proportions times its expected number of cells. The niche mixture (`integrate.niches`) then
reads those like counted cells:
- its likelihood weighs a spot by its cells, as it weighs a 6-cell window against a 20-cell
  one;
- its G-test of fit uses the same expected counts.

**Cells per spot** (`cells`):
- a number (default 8, cell2location's usual prior for kidney-like tissue);
- or `"abundance"`: the result's own per-spot total, for abundance results such as
  cell2location's.

The number sets how much one spot weighs against the niche's prior. It does not change which
niche fits best when the prior is flat, but it does change confidence and the test of fit.
Count nuclei in the H&E of your tissue to choose it.

**Smoothing** (`smooth`, 0 by default; §0 says smoothing is reasonable): each spot's
composition becomes (1 − s) × its own + s × the mean of its neighbours (centres within
`smooth_um`, by default 150 µm: Visium's six nearest at 100 µm). This borrows strength from
the neighbours against deconvolution noise, at the cost of blurring niche borders. Both
settings are recorded with every result.

**Types.** Deconvolved columns are mapped onto the hierarchy (with the result's mapping) and
summed to `depth`. A column mapped to a node shallower than `depth` (such as one labelled
"Immune" when the depth splits immune cells) cannot be split. Its mass is kept on that node,
and it counts for no niche type at `depth`. Its share is reported.

**Bias correction** (E3.5, optional): deconvolution under- or over-recovers some types, such as
fragile podocytes. M6 concordance shows this per type, against a cell-resolved modality of the
same donors. The correction divides each spot's proportion of a type by that type's factor,
then renormalises the spot. The factors come from one of two places:
- calibrated (`bias_factors`), so that the corrected spots' mean composition matches the
  cell-resolved modality's over the shared donors;
- given, such as from a larger study.

The factors then also carry the sections' own differences. With few donors, those are large
for patchy types: 0.71 for podocytes on tier S3b's 10 donors with no bias planted. So results
are always reported with and without the correction. The corrected spots are a modality of
their own, `<modality>:corrected`.
"""
from __future__ import annotations

from dataclasses import asdict, dataclass

import numpy as np
import pandas as pd

SECTION_UM = 10.0      # a Visium section's thickness, recorded with each spot window


@dataclass(frozen=True)
class SpotSpec:
    cells: float | str = 8.0          # expected cells per spot, or "abundance"
    smooth: float = 0.0               # 0..1: the neighbours' weight
    smooth_um: float = 150.0          # neighbours: centres within this distance

    def __post_init__(self):
        if isinstance(self.cells, str):
            if self.cells != "abundance":
                raise ValueError(f"cells {self.cells!r}: a number, or 'abundance'")
        elif not self.cells > 0:
            raise ValueError("cells per spot must be positive")
        if not 0 <= self.smooth <= 1:
            raise ValueError("smooth must be between 0 and 1")
        if self.smooth_um <= 0:
            raise ValueError("smooth_um must be positive")

    def record(self) -> dict:
        return asdict(self)


def at_depth(nodes: pd.DataFrame, hierarchy, depth) -> tuple[pd.DataFrame, float]:
    """Spot × node proportions summed to `depth`. Returns them and the mean share on nodes
    shallower than `depth` (unresolved: kept on that node)."""
    cols = [c for c in nodes.columns if c != "barcode"]
    target = {c: hierarchy.at_depth(c, depth) if depth else c for c in cols}
    out = pd.DataFrame(index=nodes.index)
    for c in cols:
        t = target[c]
        out[t] = out[t] + nodes[c] if t in out.columns else nodes[c].astype(float)
    shallow = [t for t in set(target.values()) if depth and hierarchy.depth(t) < depth and hierarchy.children(t)]
    share = float(out[shallow].sum(axis=1).mean()) if shallow and len(out) else 0.0
    return out[sorted(out.columns)], share


def smooth(props: np.ndarray, xy: np.ndarray, s: float, radius: float) -> np.ndarray:
    """(1 − s) × each row + s × the mean of the rows whose positions are within `radius` (not
    itself). A spot without neighbours keeps its own."""
    if s == 0 or len(props) < 2:
        return props
    from scipy.spatial import cKDTree
    tree = cKDTree(xy)
    out = props.copy()
    for i, nb in enumerate(tree.query_ball_point(xy, radius)):
        nb = [j for j in nb if j != i]
        if nb:
            out[i] = (1 - s) * props[i] + s * props[nb].mean(axis=0)
    return out


def correct(props: pd.DataFrame, factors: dict[str, float]) -> pd.DataFrame:
    """Divide each type's proportion by its bias factor (types without one: 1), renormalise
    each row."""
    f = np.array([float(factors.get(c, 1.0)) for c in props.columns])
    if (f <= 0).any() or not np.isfinite(f).all():
        raise ValueError("bias factors must be positive and finite")
    x = props.to_numpy(float) / f
    s = x.sum(1, keepdims=True)
    return pd.DataFrame(np.divide(x, s, out=np.zeros_like(x), where=s > 0), index=props.index,
                        columns=props.columns)


def bias_factors(spot_props: dict, long: pd.DataFrame, against: str, depth: int, min_proportion: float = 0.005,
                 iters: int = 500, tol: float = 1e-9, boot: int = 100, seed: int = 0, level: float = 0.95) -> pd.DataFrame:
    """Per type: the deconvolution bias factor of a spot modality, calibrated against a
    cell-resolved modality of the same donors (E3.5).

    `spot_props`: {donor: spots × types proportions (DataFrame)}; `long`: the integration's
    proportions (donor, modality, depth, node, proportion).

    The factors β (one per type, scale-free: geometric mean 1) are those for which the corrected
    spots (each spot's p / β, renormalised) have the same mean composition, over the donors
    measured in both, as `against`. They are found by a fixed-point iteration:
    β_t ← β_t × (corrected mean_t / target mean_t).

    A ratio of the two modalities' means is not enough. A spot's proportions are renormalised
    after the bias acts, so a type that clusters in some spots (podocytes in glomerular spots)
    shows a weaker bias in the means than it has per spot. On tier S3b, a planted ×0.5 shows as
    0.70 in the means. The ratio of means is reported beside the factor (`ratio_of_means`).

    Types rarer than `min_proportion` in `against`, or absent from the spots, keep factor 1.

    **Uncertainty.** The factors also carry the sections' own differences, which are large for
    patchy types when there are few donors. So the donors are resampled `boot` times, giving a
    `level` interval per factor (`low`, `high`). `supported` is false where the interval holds
    1, meaning a bias that cannot be told from the donors' variation."""
    tgt = long[(long["depth"] == depth) & (long["modality"] == against)].pivot_table(
        index="donor", columns="node", values="proportion")
    donors = sorted(set(spot_props) & set(tgt.index[tgt.notna().any(axis=1)]))
    if not donors:
        raise ValueError(f"no donor has both the spots and {against} at depth {depth}")
    types = sorted(set().union(*(spot_props[d].columns for d in donors)))
    P = {d: spot_props[d].reindex(columns=types, fill_value=0.0).to_numpy(float) for d in donors}
    T = tgt.reindex(index=donors, columns=types).fillna(0.0)
    target = T.mean(axis=0).to_numpy()
    raw = np.mean([P[d].mean(axis=0) for d in donors], axis=0)
    use = (target >= min_proportion) & (raw > 0)
    beta, it, final = _calibrate([P[d] for d in donors], target, use, iters, tol)
    low = high = np.full(len(types), np.nan)
    if boot and len(donors) > 1:
        rng = np.random.default_rng(seed)
        draws = []
        for _ in range(boot):
            pick = rng.integers(0, len(donors), len(donors))
            tb = T.iloc[pick].mean(axis=0).to_numpy()
            ub = use & (tb >= min_proportion)
            b, _, _ = _calibrate([P[donors[i]] for i in pick], tb, ub, iters, 1e-6)
            draws.append(np.where(ub, b, np.nan))
        a = (1 - level) / 2
        low, high = np.nanquantile(draws, a, axis=0), np.nanquantile(draws, 1 - a, axis=0)
    with np.errstate(divide="ignore", invalid="ignore"):
        rom = np.where(use, raw / target, np.nan)
    rom = rom / np.exp(np.nanmean(np.log(rom[use]))) if use.any() else rom
    supported = use & ~((low <= 1) & (high >= 1))
    return pd.DataFrame({"type": types, "spot_mean": raw, "against_mean": target, "corrected_mean": final,
                         "factor": np.where(use, beta, 1.0), "low": np.where(use, low, np.nan),
                         "high": np.where(use, high, np.nan), "supported": supported, "ratio_of_means": rom,
                         "applied": use, "donors": len(donors), "iterations": it})


def _calibrate(P: list, target, use, iters, tol):
    """The fixed point of `bias_factors`: (factors, iterations, the corrected mean)."""
    beta = np.ones(len(target))

    def corrected_mean(b):
        out = []
        for x in P:
            x = x / b
            s = x.sum(1, keepdims=True)
            out.append(np.divide(x, s, out=np.zeros_like(x), where=s > 0).mean(axis=0))
        return np.mean(out, axis=0)
    it = 0
    while it < iters:
        it += 1
        m = corrected_mean(beta)
        step = np.ones(len(target))
        step[use] = m[use] / target[use]
        beta = np.clip(beta * step, 1e-3, 1e3)       # a type a resample barely has cannot run away
        beta = beta / np.exp(np.log(beta[use]).mean()) if use.any() else beta
        if np.max(np.abs(np.log(step))) < tol:
            break
    return beta, it, corrected_mean(beta)


def spot_windows(deconv, objects, dataset, dec, hierarchy, depth, spec: SpotSpec = SpotSpec(),
                 factors: dict[str, float] | None = None) -> tuple[pd.DataFrame, dict]:
    """One Visium dataset's spots as windows: window, barcode, x, y (µm), covered (1),
    thickness_um, cells (expected), and `n:<type>` expected counts at `depth`.

    `deconv`: the DeconvolutionStore; `objects`: the ObjectStore (the spots' positions);
    `dec`: the integration's `deconvolution` entry (result, mapping); `hierarchy`: the
    Hierarchy. Returns the windows and a report."""
    from ..deconvolution import spot_nodes
    nodes, rep = spot_nodes(deconv, dataset, dec.result, hierarchy, dec.mapping)
    props, shallow = at_depth(nodes, hierarchy, depth)
    if factors:
        props = correct(props, factors)
    o = objects.read(dataset)
    pos = pd.DataFrame({"barcode": o["spots: barcode"].astype(str).to_numpy(),
                        "x": o["centroid_x_um"].to_numpy(float), "y": o["centroid_y_um"].to_numpy(float)})
    pos = pos.drop_duplicates("barcode").set_index("barcode")
    bc = nodes["barcode"].astype(str).to_numpy()
    missing = int((~pd.Index(bc).isin(pos.index)).sum())
    keep = pd.Index(bc).isin(pos.index)
    bc, P = bc[keep], props.to_numpy(float)[keep]
    xy = pos.loc[bc, ["x", "y"]].to_numpy(float)
    P = smooth(P, xy, spec.smooth, spec.smooth_um)
    if spec.cells == "abundance":
        meta = deconv.meta(dataset, dec.result)
        if meta["kind"] != "abundances":
            raise ValueError(f"{dataset}: cells 'abundance' needs an abundance result; {dec.result} gives proportions")
        raw = deconv.values(dataset, dec.result).set_index("barcode")
        mapped = list(rep.loc[rep["mapped"], "label"])
        n = raw.loc[bc, mapped].sum(axis=1).to_numpy(float)
    else:
        n = np.full(len(bc), float(spec.cells))
    w = pd.DataFrame({"window": np.arange(len(bc)), "barcode": bc, "slab": 0, "x": xy[:, 0], "y": xy[:, 1],
                      "z_lo": None, "z_hi": None, "thickness_um": SECTION_UM, "covered": 1.0, "cells": n})
    for j, t in enumerate(props.columns):
        w[f"n:{t}"] = P[:, j] * n
    report = {"dataset": dataset, "result": dec.result, "spots": int(len(w)), "spots_without_position": missing,
              "unresolved_share": round(shallow, 6), "corrected": bool(factors), "spot": spec.record()}
    return w, report
