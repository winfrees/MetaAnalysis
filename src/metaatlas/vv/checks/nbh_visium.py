"""Checks for extension E3's Visium parts: VV-NBH-13, Visium spots as neighbourhoods (E3.2)
and the deconvolution-bias correction (E3.5); the Visium half of VV-NBH-05.

The niche tier (2D sections and volumes in planted niches) and tier S3b (Visium sections laid
out in the same donors' planted niche proportions) are imported into one catalogue. The
niches are defined on the 2D windows and named as in VV-NBH-05, then transferred to the spots
through an integration: once with S3b's perfect deconvolution tables, once with its noisy ones
(Podocyte × 0.5, Macrophage × 1.3, renormalised, with Dirichlet noise).
"""
from __future__ import annotations

import shutil
from pathlib import Path

import numpy as np
import pandas as pd

from ...objects import ObjectStore
from ..synth import niches as sn
from ..synth import visium as sv
from . import Context, Result

SPOT_CELLS = 8.0


def setup(ctx: Context):
    if "e3v" in ctx.memo:
        return ctx.memo["e3v"]
    from ...deconvolution import DeconvolutionStore
    folder = ctx.scratch("e3v-truth")
    shutil.copytree(ctx.truth, folder, dirs_exist_ok=True)
    sn.add(folder)
    sv.add(folder)                    # after the niche tier: the same donors' niche proportions
    cat = ctx.new_catalog("e3v")
    rep = cat.import_manifest(folder / "manifest")
    if not rep.ok:
        raise RuntimeError("the manifest with the niche tier and S3b does not import")
    cat.freeze("synthetic-kidney", "r1")
    recs = cat.records("dataset")
    niche_ds = sorted(d["id"] for d in recs if d["id"].endswith(("-niche2d", "-niche3d")))
    vis = sorted(d["id"] for d in recs if d["modality"] == "visium")
    res = ObjectStore.of(cat).ingest(cat, niche_ds + vis)
    if any(r.status == "failed" for r in res):
        raise RuntimeError("datasets failed to ingest: " + "; ".join(r.message for r in res if r.status == "failed")[:400])
    st = DeconvolutionStore.of(cat)
    for d in vis:
        for which in ("perfect", "noisy"):
            st.import_table(cat, d, folder / "manifest" / "data" / "visium-deconvolution" / f"{d}.{which}.csv",
                            "synthetic", which)
    ctx.memo["e3v"] = (folder, cat, niche_ds, vis)
    return ctx.memo["e3v"]


def _definition(ctx):
    """The niches defined on the 2D windows of this catalogue, named by their planted niche."""
    if "e3v-def" in ctx.memo:
        return ctx.memo["e3v-def"]
    from ...integrate import niches as N
    from .neighbourhoods import _named_definition
    folder, cat, niche_ds, vis = setup(ctx)
    store = ObjectStore.of(cat)
    from ...integrate import neighbourhoods as nb
    W = []
    for d in niche_ds:
        if d.endswith("-niche2d"):
            w, _ = nb.windows(nb.dataset_cells(store.read(d)))
            W.append(w.assign(dataset=d))
    d = N.NicheRegistry.of(cat).register(_named_definition({"multiplex-if": pd.concat(W, ignore_index=True)},
                                                           ctx.spec.seed, name="kidney-niches-v"))
    ctx.memo["e3v-def"] = d
    return d


def _spec(ctx, result, correction=None, spots=None, name="vv-e3v"):
    from ...integrate.spec import IntegrationSpec
    from ..synth import omics
    folder, cat, niche_ds, vis = setup(ctx)
    d = _definition(ctx)
    donors = pd.read_csv(folder / "truth" / "donors.csv")
    return IntegrationSpec(
        name=name, release="r1", select={"cohorts": sorted(donors["cohort"].unique()),
                                         "datasets": [x for x in niche_ds if x.endswith("-niche2d")] + vis},
        modalities={"if2d": ["multiplex-if"], "visium": ["visium"]},
        hierarchy={"nodes": omics.HIERARCHY, "mappings": omics.MAPPINGS},
        concordance={"pairs": [["visium", "if2d"]]},
        deconvolution={"visium": {"result": result}},
        niches={"definition": d.ref, "spots": spots if spots is not None else {"cells": SPOT_CELLS},
                **({"correction": correction} if correction else {})})


def _run(ctx, key, *a, **kw):
    if key not in ctx.memo:
        from ...integrate.run import Integrations
        folder, cat, niche_ds, vis = setup(ctx)
        ctx.memo[key] = Integrations(cat).run(_spec(ctx, *a, **kw))
    return ctx.memo[key]


def _truth_spots(folder, vis):
    out = []
    for d in vis:
        t = pd.read_csv(folder / "truth" / "visium" / f"{d}.spots.csv")
        out.append(t[(t["in_tissue"] == 1) & (t["cells"] > 0)].assign(dataset=d))
    return pd.concat(out, ignore_index=True)


def _oracle(spots: pd.DataFrame) -> np.ndarray:
    """Each spot's niche from its true cell counts under the planted compositions and base
    proportions: the best any labelling of these spots can do."""
    names = list(sn.NICHES)
    P = np.array([sn.NICHES[k] for k in names]) + 1e-4
    P /= P.sum(1, keepdims=True)
    C = spots[[f"n:{t}" for t in sn.TYPES]].to_numpy(float)
    return np.array(names)[(C @ np.log(P).T + np.log([sn.BASE[k] for k in names])).argmax(1)]


def _donor_props(frame, col):
    """donor × niche proportions of spots, by a label column."""
    vc = frame.groupby(["donor", col]).size().unstack(fill_value=0).reindex(columns=list(sn.NICHES), fill_value=0)
    return vc.div(vc.sum(axis=1), axis=0)


def nbh13_visium(ctx: Context) -> Result:
    from ...deconvolution import DeconvolutionStore
    res = Result()
    folder, cat, niche_ds, vis = setup(ctx)
    d = _definition(ctx)
    perfect = _run(ctx, "e3v-perfect", "synthetic@perfect")
    out = Path(perfect["folder"])
    aw = pd.read_csv(out / "niche_windows.csv")
    sp = aw[aw["modality"] == "visium"]
    truth = _truth_spots(folder, vis)
    dsets = pd.read_csv(out / "datasets.csv")[["id", "donor"]]
    donor_of = dict(zip(dsets["id"], dsets["donor"], strict=True))
    truth["donor"] = truth["dataset"].map(donor_of)
    # 1. every spot is a window, at its place, with the deconvolved composition × cells per spot
    st = DeconvolutionStore.of(cat)
    m = sp.merge(truth, on=["dataset", "barcode"], suffixes=("", "_t"))
    pos_err = float(np.max(np.hypot(m["x"] - sv.OFFSET_UM - m["x_um"], m["y"] - sv.OFFSET_UM - m["y_um"])))
    from ...integrate import spots as SP
    from ...integrate.hierarchy import Hierarchy
    from ...integrate.spec import Deconvolution
    from ..synth import omics
    h = Hierarchy.build(omics.HIERARCHY)
    w0, rep0 = SP.spot_windows(st, ObjectStore.of(cat), vis[0], Deconvolution(result="synthetic@perfect"), h,
                               h.depth(sn.TYPES[0]), SP.SpotSpec(cells=SPOT_CELLS))
    p0 = st.proportions(vis[0], "synthetic@perfect").set_index("barcode")
    got = w0.set_index("barcode")[[f"n:{t}" for t in sn.TYPES]] / SPOT_CELLS
    comp_err = float(np.max(np.abs(got.to_numpy() - p0.loc[got.index, sn.TYPES].to_numpy())))
    res.add("every spot under tissue is a window at its position, its expected counts the deconvolved proportions × "
            "cells per spot", len(m) == len(truth) and pos_err <= 0.01 and comp_err <= 1e-9,
            f"{len(m)} of {len(truth)} spots; position error {pos_err:.1e} µm; composition error {comp_err:.1e}",
            "all; ≤ 0.01 µm; ≤ 1e-9")
    # 2. with the perfect table, per donor niche proportions are as close as the oracle's
    m["oracle"] = _oracle(m)
    real = _donor_props(m, "niche_t" if "niche_t" in m.columns else "niche")
    found = _donor_props(m[m["niche"] != "(unassigned)"], "niche")
    orac = _donor_props(m, "oracle")
    donors = real.index
    mae = (found.reindex(donors) - real).abs().mean()
    omae = (orac.reindex(donors) - real).abs().mean()
    res.tables["nbh13_perfect"] = pd.DataFrame({"mae": mae, "oracle_mae": omae})
    excess = float((mae - omae).max())
    res.add("with the perfect table, each donor's niche proportions from spots are as close to the spots' true "
            "majority niches as the best possible labelling", excess <= ctx.limits.get("nbh05_mae_margin", 0.03),
            f"largest mean absolute error {mae.max():.3f} (oracle {omae.max():.3f}); excess {excess:+.3f}; "
            f"{int((sp['niche'] == '(unassigned)').sum())} of {len(sp)} spots unassigned",
            f"≤ oracle + {ctx.limits.get('nbh05_mae_margin', 0.03)}")
    # 3. the bias. Measured: factors against the 2D sections, with the noisy table and with the
    # perfect one (the sections' own difference, no bias planted); their ratio is the planted bias.
    truth_p = truth[[f"n:{t}" for t in sn.TYPES]].to_numpy(float)
    truth_p /= truth_p.sum(1, keepdims=True)
    b = truth_p * np.array([sv.BIAS.get(t, 1.0) for t in sn.TYPES])
    b /= b.sum(1, keepdims=True)
    planted = pd.Series([sv.BIAS.get(t, 1.0) for t in sn.TYPES], index=sn.TYPES)
    planted = planted / np.exp(np.log(planted).mean())                     # scale-free, as the factors
    noisy = _run(ctx, "e3v-noisy", "synthetic@noisy", correction="if2d", name="vv-e3v-noisy")
    base_run = _run(ctx, "e3v-perfect-c", "synthetic@perfect", correction="if2d", name="vv-e3v-perfect-c")
    f_noisy = pd.read_csv(Path(noisy["folder"]) / "niche_bias_factors.csv").set_index("type")["factor"]
    f_base = pd.read_csv(Path(base_run["folder"]) / "niche_bias_factors.csv").set_index("type")["factor"]
    ratio = (f_noisy / f_base).reindex(sn.TYPES)
    res.tables["nbh13_factors"] = pd.DataFrame({"noisy": f_noisy.reindex(sn.TYPES), "perfect": f_base.reindex(sn.TYPES),
                                                "ratio": ratio, "planted": planted})
    rel = (ratio / planted - 1).abs()
    f_noisy, f_base = (f / np.exp(np.log(f.reindex(sn.TYPES)).mean()) for f in (f_noisy, f_base))
    ratio = (f_noisy / f_base).reindex(sn.TYPES)
    ratio = ratio / np.exp(np.log(ratio).mean())
    res.tables["nbh13_factors"] = pd.DataFrame({"noisy": f_noisy.reindex(sn.TYPES), "perfect": f_base.reindex(sn.TYPES),
                                                "ratio": ratio, "planted": planted})
    rel = (ratio / planted - 1).abs()
    # the noisy table is the biased composition with Dirichlet noise, which lends rare types some mass
    # (not a multiplicative effect): it weakens a downward bias a little, hence 15 %
    res.add("the factors measured by concordance are the planted bias times the sections' own difference",
            float(rel.max()) <= 0.15,
            "noisy ÷ perfect: " + "; ".join(f"{t} {ratio[t]:.2f} (planted {planted[t]:.2f})" for t in sv.BIAS)
            + f"; every type within {rel.max():.0%}. The sections' own difference (perfect table): "
            + ", ".join(f"{t} {f_base[t]:.2f}" for t in sv.BIAS), "within 15 % (the noise is not multiplicative)")
    fb = pd.read_csv(Path(base_run["folder"]) / "niche_bias_factors.csv")
    fn = pd.read_csv(Path(noisy["folder"]) / "niche_bias_factors.csv")
    res.tables["nbh13_intervals"] = pd.concat([fb.assign(table="perfect"), fn.assign(table="noisy")])
    res.add("where no bias is planted, no factor is reported as supported (its donor-bootstrap interval holds 1)",
            not fb["supported"].astype(bool).any(),
            f"perfect table, {int(fb['donors'].iloc[0])} donors: " + "; ".join(
                f"{r.type} {r.factor:.2f} [{r.low:.2f}, {r.high:.2f}]" for r in fb.itertuples()),
            "none supported")
    # the correction with the planted factors brings the noisy spots back to the perfect ones
    given = _run(ctx, "e3v-given", "synthetic@noisy", correction={k: float(v) for k, v in planted.items()},
                 name="vv-e3v-given")
    gw = pd.read_csv(Path(given["folder"]) / "niche_windows.csv")
    pab = pd.read_csv(out / "niches.csv")
    gab = pd.read_csv(Path(given["folder"]) / "niches.csv")

    def piv(ab, mod):
        x = ab[ab["modality"] == mod].pivot(index="donor", columns="niche", values="proportion")
        return x.reindex(columns=list(sn.NICHES))
    base = piv(pab, "visium")
    shift_unc = (piv(gab, "visium").reindex(base.index) - base).mean()
    shift_cor = (piv(gab, "visium:corrected").reindex(base.index) - base).mean()
    res.tables["nbh13_shift"] = pd.DataFrame({"uncorrected": shift_unc, "corrected": shift_cor})
    # per type: the donor-mean composition of the spots, noisy and corrected, against the perfect table
    from ...integrate.spec import Deconvolution as _D
    comp = {}
    for label, res_key, fac in (("perfect", "synthetic@perfect", None), ("noisy", "synthetic@noisy", None),
                                ("corrected", "synthetic@noisy", dict(planted))):
        rows = []
        for dset in vis:
            w, _ = SP.spot_windows(st, ObjectStore.of(cat), dset, _D(result=res_key), h, h.depth(sn.TYPES[0]),
                                   SP.SpotSpec(cells=SPOT_CELLS), fac)
            rows.append(w[[f"n:{t}" for t in sn.TYPES]].mean() / SPOT_CELLS)
        comp[label] = pd.concat(rows, axis=1).mean(axis=1)
    err_unc = float((comp["noisy"] - comp["perfect"]).abs().max())
    err_cor = float((comp["corrected"] - comp["perfect"]).abs().max())
    res.add("with the planted factors, the correction brings the spots' composition back to the perfect table's",
            err_cor <= 0.25 * err_unc, f"largest type error of the mean composition: uncorrected {err_unc:.3f}, "
                                      f"corrected {err_cor:.3f}", "corrected ≤ a quarter of uncorrected")
    res.add("and the niche abundance with it",
            float(shift_cor.abs().max()) <= float(shift_unc.abs().max()),
            f"largest mean shift from the perfect table: uncorrected {shift_unc.abs().max():.3f} "
            f"({shift_unc.abs().idxmax()}), corrected {shift_cor.abs().max():.3f}", "no larger than uncorrected")
    nab = pd.read_csv(Path(noisy["folder"]) / "niches.csv")
    del gw
    conc = pd.read_csv(Path(noisy["folder"]) / "niche_concordance.csv")
    res.tables["nbh13_concordance"] = conc
    mods = set(nab["modality"])
    wide = pd.read_csv(Path(noisy["folder"]) / "donor_table.csv")
    ok_rep = ({"visium", "visium:corrected", "if2d"} <= mods
              and any(c.startswith("visium:corrected:niche:") for c in wide.columns)
              and noisy["niches"]["correction"]["against"] == "if2d"
              and {"visium", "visium:corrected"} <= set(conc["a"]) if len(conc) else False)
    res.add("results are reported with and without the correction (abundance, donor table, concordance), with the "
            "factors", ok_rep, f"modalities {sorted(mods)}", "both, and the factors")
    res.metrics.update(spots=int(len(sp)), donors=int(len(donors)), definition=d.ref)
    return res


# ---- VV-NBH-09 ----------------------------------------------------------------------------


def nbh09_views(ctx: Context) -> Result:
    """The Neighbourhoods views (E3.8) through their web path, on the noisy, corrected run."""
    import inspect

    from ...gui import plotspec
    from ...gui.viewmodels import IntegrationVM
    from ...service import ENDPOINTS, ServiceError, contract
    from ...service.local import LocalService
    res = Result()
    folder, cat, niche_ds, vis = setup(ctx)
    run = _run(ctx, "e3v-noisy", "synthetic@noisy", correction="if2d", name="vv-e3v-noisy")
    svc = LocalService(cat)
    name, rid = "vv-e3v-noisy", run["run_id"]
    ok = "integration_niches" in ENDPOINTS and '("integration_niches"' in inspect.getsource(contract.cases)
    res.add("the endpoint is declared and has contract cases (in-process against REST, run by VV-GUI-04)", ok,
            ENDPOINTS["integration_niches"].path if ok else "missing", "declared, with cases")
    d = svc.integration_niches(name, rid)
    mods = d["modalities"]
    specs, maps = list(d["specs"].values()), {}
    for m in mods:
        specs += list(svc.integration_niches(name, rid, modality=m)["specs"].values())
    for ds in (vis[0], next(r["dataset"] for r in d["datasets"] if r["modality"] != "visium")):
        x = svc.integration_niches(name, rid, dataset=ds)
        maps[ds] = x
        specs.append(x["map_spec"])
    probs = [p for s in specs for p in plotspec.problems(s)]
    res.add("every view is a valid plot specification (composition, abundance per modality, niche maps)",
            not probs, "; ".join(probs[:3]) or f"{len(specs)} valid", "no problems")
    # the views show the run's tables, unchanged
    ab = pd.read_csv(Path(run_folder := d["run"]["folder"]) / "niches.csv")
    bad = []
    for m in mods:
        got = {(r["donor"], r["niche"]): r["proportion"]
               for r in svc.integration_niches(name, rid, modality=m)["specs"]["abundance"]["data"]["values"]}
        want = {(r.donor, r.niche): r.proportion for r in ab[ab["modality"] == m].dropna(subset=["proportion"])
                .itertuples()}
        if set(got) != set(want) or any(abs(got[k] - want[k]) > 1e-12 for k in want):
            bad.append(m)
    windows = pd.read_csv(Path(run_folder) / "niche_windows.csv")
    for ds, x in maps.items():
        w = windows[(windows["dataset"] == ds) & (windows["modality"] == x["map"]["modality"])]
        if len(x["map"]["rows"]) != len(w) or sorted(r["niche"] for r in x["map"]["rows"]) != sorted(w["niche"]):
            bad.append(ds)
    res.add("abundance and maps show the run's tables unchanged (every modality, a Visium and an imaging section)",
            not bad, ", ".join(bad) or f"{len(mods)} modalities, {len(maps)} maps", "identical")
    res.add("results are shown with and without the correction, with the factors",
            any(m.endswith(":corrected") for m in mods) and bool(d["factors"]),
            f"modalities {mods}; {len(d['factors'])} factors", "corrected modality and factors present")
    # drill-down: composition selects a niche, abundance a donor whose section map opens
    sel = {k: (s.get("usermeta") or {}).get("select", {}).get("field") for k, s in d["specs"].items()}
    vm = IntegrationVM(svc)
    vm.niches(name, rid, modality="visium")
    donor = next(r["donor"] for r in d["datasets"] if r["modality"] == "visium")
    ds = vm.dataset_of(donor, "visium:corrected")
    opened = ds is not None and vm.niches(name, rid, modality="visium", dataset=ds)["map"]["rows"]
    conc_ok = True
    try:
        for c in vm.niche_data["concordance"][:2]:
            conc_ok &= not any(plotspec.problems(s) for s in vm.niche_concordance_specs(c["niche"], c["a"], c["b"]))
    except ValueError:
        conc_ok = False
    res.add("drill-down: a niche selects its composition, a donor opens its section's niche map, and a niche its "
            "concordance", sel == {"composition": "niche", "abundance": "donor"} and bool(opened) and conc_ok,
            f"select {sel}; {donor} → {ds}; concordance {'valid' if conc_ok else 'invalid'}", "all")
    errs = []
    for kw, status in (({"modality": "nope"}, 400), ({"dataset": "no-such"}, 404)):
        try:
            svc.integration_niches(name, rid, **kw)
            errs.append(f"{kw}: no error")
        except ServiceError as e:
            if e.status != status:
                errs.append(f"{kw}: {e.status}")
    res.add("bad requests are refused with their status", not errs, "; ".join(errs) or "400, 404", "as declared")
    notes = Path(__file__).resolve().parents[2] / "gui" / "web" / "integration.md"
    listed = f"`{ENDPOINTS['integration_niches'].path}`" in notes.read_text(encoding="utf-8")
    res.add("the web-readiness note lists the endpoint", listed, "listed" if listed else "absent", "listed")
    return res


CHECKS = {f.__name__: f for f in (nbh13_visium, nbh09_views)}
