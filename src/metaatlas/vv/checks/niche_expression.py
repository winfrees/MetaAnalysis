"""Checks for E3.7's expression parts: niche pseudobulk (Visium) and niche protein profiles
(imaging) as experiment outcomes, VV-NBH-07.

Run on the catalogue of VV-NBH-13: the niche tier and tier S3b, whose sections follow the same
donors' planted niches. S3b plants `HAVCR1` ×3 in PT cells of the injury niche in AKI donors
only. The niches come from the integration run of VV-NBH-13 with the perfect table.
"""
from __future__ import annotations

import json
import pathlib

import numpy as np
import pandas as pd

from ...objects import ObjectStore
from ..synth import visium as sv
from . import Context, Result
from .nbh_visium import _run, setup


def _experiment(ctx, cat, vis, niche_ds, integration):
    from ...experiments.run import Experiments
    from ...experiments.spec import ExperimentSpec
    if "nbh07-exp" not in ctx.memo:
        src = {"integration": integration}
        spec = ExperimentSpec(
            name="vv-nbh07", release="r1", source={"objects": "ingested"},
            select={"cohorts": ["REF", "AKI", "CKD"], "datasets": vis + niche_ds},
            design={"outcomes": [{"expression": {"by": "niche", "niches": src, "min_cells": 5}},
                                 {"feature": {"name": "area_um2", "by": "niche", "niches": src}}],
                    "contrasts": [["AKI", "REF"], ["CKD", "REF"]]}, seed=ctx.spec.seed)
        ex = Experiments(cat)
        ctx.memo["nbh07-exp"] = ex.run(ex.plan(spec))
    return ctx.memo["nbh07-exp"]


def nbh07_niche_expression(ctx: Context) -> Result:
    from ...expression import ExpressionStore
    res = Result()
    lim = ctx.limits
    folder, cat, niche_ds, vis = setup(ctx)
    run = _run(ctx, "e3v-perfect", "synthetic@perfect")
    integration = run["integration"]
    rec = _experiment(ctx, cat, vis, [d for d in niche_ds if d.endswith("-niche2d")], integration)
    f = pathlib.Path(rec["folder"])
    win = pd.read_csv(pathlib.Path(run["folder"]) / "niche_windows.csv", dtype={"barcode": str})
    store, es = ObjectStore.of(cat), ExpressionStore.of(cat)
    units = pd.read_csv(f / "datasets.csv")
    unit_of = dict(zip(units["id"], units["unit"].astype(str), strict=False))
    pb = pd.read_csv(f / "base" / "pseudobulk.csv")
    pb = pb[pb["outcome"] == 0]

    # 1. the niche pseudobulk is the sum of each donor's spot counts under each niche (an independent sum)
    genes = [sv.PLANTED["gene"], "LRP2"]
    worst, cells_ok = 0.0, True
    for d in vis:
        o = store.read(d)
        m = es.matrix(d).tocsr()
        names = es.features(d)["name"].tolist()
        lab = o["spots: barcode"].astype(str).map(
            dict(zip(*win[(win["dataset"] == d) & (win["modality"] == "visium")][["barcode", "niche"]]
                 .astype(str).to_numpy().T, strict=False)))
        for n in lab.dropna().unique():
            rows = np.flatnonzero((lab == n).to_numpy())
            for g in genes:
                if g not in names:
                    continue
                want = float(m[rows][:, names.index(g)].sum())
                got = pb[(pb["unit"].astype(str) == unit_of[d]) & (pb["cell_type"] == n) & (pb["gene"] == g)]
                # a unit with several sections sums them: compare the section's share only when it is alone
                if (units["unit"].astype(str) == unit_of[d]).sum() == 1 and len(got):
                    worst = max(worst, abs(float(got["counts"].iloc[0]) - want))
                    cells_ok &= int(got["n_cells"].iloc[0]) == len(rows)
    res.add("the niche pseudobulk is each donor's spot counts summed under the run's niches (independent sum)",
            worst < 1e-6 and cells_ok, f"largest difference {worst:g}; spots per niche match: {cells_ok}")

    # 2. the planted gene: up in the injury niche of AKI donors, and in no other niche
    st = pd.read_csv(f / "stats" / "results.csv")
    ex = st[(st["outcome"] == 0) & (st["kind"] == "expression")]
    g = sv.PLANTED["gene"]
    hav = ex[(ex["feature"] == g) & (ex["contrast"] == "AKI vs REF")].set_index("cell_type")
    inj = hav.loc[sv.PLANTED["niche"]]
    others = hav.drop(index=[sv.PLANTED["niche"]]).dropna(subset=["p"])
    res.add(f"{g} is up in the {sv.PLANTED['niche']} niche of AKI against REF (the single pre-specified test, 5 %)",
            inj["fold_change"] > 1 and inj["p"] < 0.05,
            f"×{inj['fold_change']:.2f}, p {inj['p']:.3f} ({int(inj['n_measured'])} donors measured)")
    res.add(f"no false niche effect: {g} is not significant in the other niches, nor in CKD against REF",
            (others["p"] >= 0.05).all() and (ex[(ex["feature"] == g) & (ex["contrast"] == "CKD vs REF")]["p"]
                                              .dropna() >= 0.05).all(),
            "; ".join(f"{n}: p {r['p']:.2f}" for n, r in others.iterrows()))
    null = ex[(ex["feature"] != g) & ex["p"].notna()]
    rate = float((null["p"] < 0.05).mean())
    lo, hi = lim["nbh07_band"]
    res.add(f"type I error under the null (every unplanted gene × niche, both contrasts) within [{lo}, {hi}]",
            lo <= rate <= hi, f"{rate:.3f} of {len(null)} tests")

    # 3. niche protein profiles: a feature per unit × niche equals an independent calculation
    ft = pd.read_csv(f / "base" / "features.csv")
    ft = ft[ft["outcome"] == 1]
    worst_f, n_checked = 0.0, 0
    from scipy.spatial import cKDTree
    parts = []
    for d in units.loc[units["selected"].astype(bool), "id"]:
        o = store.read(d)
        if "area_um2" not in o.columns:
            continue
        w = win[win["dataset"] == d]
        w = w[~w["modality"].astype(str).str.endswith(":corrected")]
        if w.empty:
            continue
        if "spots: barcode" in o.columns:
            lab = o["spots: barcode"].astype(str).map(dict(zip(w["barcode"].astype(str), w["niche"], strict=False)))
            lab = lab.to_numpy(object)
        else:
            c = w[["x", "y"]].to_numpy(float)
            sp, _ = cKDTree(c).query(c, k=2)
            dist, idx = cKDTree(c).query(o[["centroid_x_um", "centroid_y_um"]].to_numpy(float))
            lab = np.where(dist <= 1.5 * np.median(sp[:, 1]), w["niche"].to_numpy(object)[idx], None)
        parts.append(pd.DataFrame({"unit": unit_of[d], "n": lab, "x": pd.to_numeric(o["area_um2"], errors="coerce")}))
    t = pd.concat(parts, ignore_index=True).dropna() if parts else pd.DataFrame(columns=["unit", "n", "x"])
    for (u, n), part in t.groupby(["unit", "n"]):
        got = ft[(ft["unit"].astype(str) == u) & (ft["cell_type"] == n)]
        if len(got):
            worst_f = max(worst_f, abs(float(got["mean"].iloc[0]) - part["x"].mean()))
            n_checked += 1
    res.add("niche protein profiles: a cell feature's mean per unit × niche equals an independent calculation "
            "(cells under their nearest window)", n_checked > 0 and worst_f < 1e-9,
            f"{n_checked} unit × niche values; largest difference {worst_f:g}")
    nr = rec["variants"]["base"].get("niche_runs", {})
    res.add("the experiment records the integration run whose niches it used",
            nr.get("0") == f"{integration}/{pathlib.Path(run['folder']).name}" and "1" in nr, json.dumps(nr))
    res.metrics.update({"planted_fold": round(float(inj["fold_change"]), 3), "type1": round(rate, 4)})
    return res


CHECKS = {"nbh07_niche_expression": nbh07_niche_expression}
