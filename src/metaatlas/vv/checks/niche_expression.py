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
                                 {"feature": {"name": "area_um2", "by": "niche", "niches": src}},
                                 # spots with no neighbour of another niche: no spill-over across a border
                                 {"expression": {"by": "niche", "niches": {**src, "interior": True}, "min_cells": 5}}],
                    "contrasts": [["AKI", "REF"], ["CKD", "REF"]]}, seed=ctx.spec.seed)
        ex = Experiments(cat)
        ctx.memo["nbh07-exp"] = ex.run(ex.plan(spec))
    return ctx.memo["nbh07-exp"]


def holm(p) -> np.ndarray:
    """Holm-adjusted p-values."""
    p = np.asarray(p, float)
    o = np.argsort(p)
    adj = np.empty(len(p))
    adj[o] = np.minimum(1, np.maximum.accumulate(p[o] * (len(p) - np.arange(len(p)))))
    return adj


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
    inner = st[(st["outcome"] == 2) & (st["kind"] == "expression") & (st["feature"] == g)].dropna(subset=["p"])
    false = inner[(inner["contrast"] == "CKD vs REF") | (inner["cell_type"] != sv.PLANTED["niche"])]
    # a niche with one or two donors in a group says nothing about a difference between groups
    group = units.assign(unit=units["unit"].astype(str)).drop_duplicates("unit").set_index("unit")["group"]
    ib = pd.read_csv(f / "base" / "pseudobulk.csv")
    ib = ib[(ib["outcome"] == 2) & (ib["gene"] == g) & (ib["n_cells"] >= 5)]
    n_of = ib.groupby([ib["cell_type"], ib["unit"].astype(str).map(group)]).size()
    enough = np.array([all(n_of.get((r.cell_type, c), 0) >= lim["nbh07_donors"] for c in r.contrast.split(" vs "))
                       for r in false.itertuples()], bool)
    few = false[~enough]
    false = false[enough]
    # the quick atlas has one AKI donor with Visium: there this criterion cannot be tested, and says so
    donors = group[[unit_of[d] for d in vis]].value_counts()
    untestable = donors.reindex(["REF", "AKI", "CKD"]).fillna(0).min() < lim["nbh07_donors"]
    adjusted = holm(false["p"].to_numpy(float))
    res.add(f"{g} is up in the {sv.PLANTED['niche']} niche of AKI against REF (the single pre-specified test, 5 %)",
            inj["fold_change"] > 1 and inj["p"] < 0.05,
            f"×{inj['fold_change']:.2f}, p {inj['p']:.3f} ({int(inj['n_measured'])} donors measured)")
    res.add(f"no false niche effect: inside the other niches, and in CKD against REF, {g} is not significant "
            f"(Holm-adjusted; niches with at least {lim['nbh07_donors']} donors in each group)",
            (len(false) > 0 or untestable) and (adjusted >= 0.05).all(),
            ("NOT TESTED, too few donors with Visium in this atlas" if untestable and not len(false) else "") + "; ".join(f"{r.cell_type}, {r.contrast}: ×{r.fold_change:.2f}, p {r.p:.3f}, adjusted {q:.3f}"
                      for r, q in zip(false.itertuples(), adjusted, strict=True))
            + ("; too few donors: " + ", ".join(f"{r.cell_type} {r.contrast}" for r in few.itertuples()) if len(few) else ""),
            "adjusted p ≥ 0.05")
    border = ex[(ex["feature"] == g) & (ex["contrast"] == "AKI vs REF") & (ex["cell_type"] != sv.PLANTED["niche"])]
    res.metrics["spill_over"] = {r.cell_type: [round(float(r.fold_change), 3), float(r.p)]
                                 for r in border.dropna(subset=["p"]).itertuples()}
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
            nr.get("0") == f"{integration}/{pathlib.Path(run['folder']).name}" and {"1", "2"} <= set(nr), json.dumps(nr))
    res.metrics.update({"planted_fold": round(float(inj["fold_change"]), 3), "type1": round(rate, 4)})
    return res


CHECKS = {"nbh07_niche_expression": nbh07_niche_expression}
