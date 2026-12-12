"""Checks for E3.11, adjacent sections: VV-NBH-10 and VV-NBH-14.

Run on the niche tier and tier S3b in one catalogue (as VV-NBH-13) with an adjacent
multiplex-IF section for every Visium section (`vv.synth.adjacent`): the same niche layout,
a known affine and warp, a known changed disc, and distances that exercise every status of
the limits (10, 40 and 150 µm). S3b's perfect and noisy deconvolution tables are imported.
"""
from __future__ import annotations

import json
import pathlib
import shutil

import numpy as np
import pandas as pd

from ...objects import ObjectStore
from ..synth import adjacent as sa
from ..synth import niches as sn
from ..synth import visium as sv
from . import Context, Result


def setup(ctx: Context):
    if "e3a" in ctx.memo:
        return ctx.memo["e3a"]
    from ...deconvolution import DeconvolutionStore
    folder = ctx.scratch("e3a-truth")
    shutil.copytree(ctx.truth, folder, dirs_exist_ok=True)
    sn.add(folder)
    sv.add(folder)
    sa.add(folder)
    cat = ctx.new_catalog("e3a")
    rep = cat.import_manifest(folder / "manifest")
    if not rep.ok:
        raise RuntimeError("the manifest with adjacent sections does not import: "
                           + "; ".join(f"{i.sheet}:{i.row} {i.code} {i.message}" for i in rep.issues)[:400])
    cat.freeze("synthetic-kidney", "r1")
    recs = cat.records("dataset")
    vis = sorted(d["id"] for d in recs if d["modality"] == "visium")
    adj = sorted(d["id"] for d in recs if d["id"].endswith("-adjacent-if"))
    res = ObjectStore.of(cat).ingest(cat, vis + adj)
    if any(r.status == "failed" for r in res):
        raise RuntimeError("datasets failed to ingest: " + "; ".join(r.message for r in res if r.status == "failed")[:400])
    st = DeconvolutionStore.of(cat)
    for d in vis:
        for which in ("perfect", "noisy"):
            st.import_table(cat, d, folder / "manifest" / "data" / "visium-deconvolution" / f"{d}.{which}.csv",
                            "synthetic", which)
    ctx.memo["e3a"] = (folder, cat, vis, adj)
    return ctx.memo["e3a"]


def _spec(ctx, result="perfect", name="vv-e3a", **adjacent):
    from ...integrate.spec import IntegrationSpec
    from ..synth import omics
    folder, cat, vis, adj = setup(ctx)
    donors = pd.read_csv(folder / "truth" / "donors.csv")
    return IntegrationSpec(
        name=name, release="r1", select={"cohorts": sorted(donors["cohort"].unique()), "datasets": vis},
        modalities={"visium": ["visium"]},
        hierarchy={"nodes": omics.HIERARCHY, "mappings": omics.MAPPINGS},
        deconvolution={"visium": {"result": f"synthetic@{result}" if "@" not in result else result}},
        adjacent={"modality": "visium", **adjacent})


def _run(ctx, key="perfect", **adjacent):
    """One integration run (memoised): its record and its adjacent tables."""
    from ...integrate import Integrations
    k = ("e3a-run", key, tuple(sorted(adjacent.items())))
    if k not in ctx.memo:
        folder, cat, vis, adj = setup(ctx)
        name = "vv-e3a-" + key + ("-" + "-".join(f"{a}{b:g}" for a, b in sorted(adjacent.items())) if adjacent else "")
        rec = Integrations(cat).run(_spec(ctx, key, name=name, **adjacent))
        f = pathlib.Path(rec["folder"])
        ctx.memo[k] = (rec, pd.read_csv(f / "adjacent_pairs.csv"), pd.read_csv(f / "adjacent_types.csv"),
                       pd.read_csv(f / "adjacent_spots.csv"))
    return ctx.memo[k]


def _truth(folder, did, adj):
    spots = pd.read_csv(folder / "truth" / "visium" / f"{did}.spots.csv")
    spots = spots[spots["in_tissue"] == 1].copy()
    spots["x"], spots["y"] = spots["x_um"] + sv.OFFSET_UM, spots["y_um"] + sv.OFFSET_UM
    vcells = pd.read_csv(folder / "truth" / "visium" / f"{did}.cells.csv")
    vcells["x"], vcells["y"] = vcells["x"] + sv.OFFSET_UM, vcells["y"] + sv.OFFSET_UM
    acells = pd.read_csv(folder / "truth" / "adjacent" / f"{adj}.cells.csv")
    return spots, vcells, acells


def _majority(points, labels, centres, radius):
    from scipy.spatial import cKDTree
    found = cKDTree(points).query_ball_point(centres, radius)
    out = []
    for idx in found:
        out.append(pd.Series(labels[idx]).mode().iloc[0] if len(idx) else None)
    return np.array(out, dtype=object)


def nbh10_adjacent(ctx: Context) -> Result:
    from ...integrate import adjacent as A
    res = Result()
    lim = ctx.limits
    folder, cat, vis, adj = setup(ctx)
    truth = pd.read_csv(folder / "truth" / "adjacent.csv").set_index("visium")
    rec, pairs, types, spots = _run(ctx, "perfect")
    r = A.SPOT_RADIUS_UM
    used = pairs[pairs["status"] != "refused"]

    # 1. registration: the residual beyond the planted warp (which an affine cannot follow)
    excess, unc, given_ok, rows = [], [], True, []
    for _, p in used.iterrows():
        t = truth.loc[p["dataset"]]
        sp = spots[spots["dataset"] == p["dataset"]]
        sxy = sp[["x", "y"]].to_numpy(float)
        Mt = np.array(json.loads(t["matrix"]))
        true = sa.to_adjacent(sxy, Mt)
        est = A.apply(np.array(json.loads(p["matrix"])), sxy)
        rms = float(np.sqrt((np.hypot(*(est - true).T) ** 2).mean()))
        floor = float(np.sqrt((np.hypot(*(A.apply(Mt, sxy) - true).T) ** 2).mean()))
        if p["transform"] == "given":
            given_ok &= bool(np.allclose(np.array(json.loads(p["matrix"])), Mt, atol=1e-6))
            continue
        excess.append(float(np.sqrt(max(rms ** 2 - floor ** 2, 0.0))))
        unc.append(float(p["uncertainty_um"]))
        rows.append(f"{p['dataset']}: rms {rms:.1f} µm (warp {floor:.1f}), uncertainty {p['uncertainty_um']:.1f} µm, "
                    f"score {p['score']:.2f}")
    res.add("every section with a transform file is mapped through it, unchanged", given_ok,
            f"{int((used['transform'] == 'given').sum())} sections")
    res.add(f"registration: residual beyond the planted warp ≤ spot radius / 3 ({lim['nbh10_reg_um']} µm) on average, "
            f"≤ {lim['nbh10_reg_max_um']} µm in every section",
            bool(excess) and np.mean(excess) <= lim["nbh10_reg_um"] and max(excess) <= lim["nbh10_reg_max_um"],
            f"{len(excess)} registered sections: mean {np.mean(excess):.1f} µm, worst {max(excess):.1f} µm "
            f"(the planted warp: {sa.WARP_UM:g} µm amplitude)")
    cover = np.array(excess) / np.maximum(np.array(unc), 1e-9) if excess else np.array([np.inf])
    res.add(f"the reported uncertainty covers that residual: at most ×{lim['nbh10_unc']:g} of it in every section",
            bool(excess) and cover.max() <= lim["nbh10_unc"], f"largest ratio {cover.max():.2f}")
    res.notes.append("; ".join(rows))

    # 2. per spot: the composition is as close as with the true positions (sampling error), away from the change
    mae_est, mae_true, inside, outside, agree = [], [], [], [], []
    from scipy.spatial import cKDTree
    for _, p in used.iterrows():
        t = truth.loc[p["dataset"]]
        sp = spots[spots["dataset"] == p["dataset"]].reset_index(drop=True)
        tsp, vcells, acells = _truth(folder, p["dataset"], p["adjacent"])
        sxy = sp[["x", "y"]].to_numpy(float)
        tys = [c.split(":", 1)[1] for c in sp.columns if c.startswith("deconvolution:")]
        P = sp[[f"deconvolution:{x}" for x in tys]].to_numpy(float)
        Q = sp[[f"adjacent:{x}" for x in tys]].to_numpy(float)
        # oracle: the adjacent cells at their true Visium positions
        found = cKDTree(acells[["x_visium", "y_visium"]].to_numpy()).query_ball_point(sxy, r)
        Ot = np.zeros_like(Q)
        n_true = np.zeros(len(sxy))
        ti = {x: j for j, x in enumerate(tys)}
        at = acells["type"].map(ti).to_numpy()
        for s, idx in enumerate(found):
            idx = np.asarray(idx, int)
            idx = idx[~pd.isna(at[idx])]
            if len(idx):
                np.add.at(Ot[s], at[idx].astype(int), 1)
                n_true[s] = len(idx)
        Ot = np.divide(Ot, n_true[:, None], out=np.zeros_like(Ot), where=n_true[:, None] > 0)
        dch = np.hypot(sxy[:, 0] - t["change_x_um"], sxy[:, 1] - t["change_y_um"])
        unchanged = dch > t["change_r_um"] + r
        ch = dch < t["change_r_um"] - r
        ok = sp["compared"].to_numpy(bool) & (n_true >= 1)
        e = np.abs(P - Q).mean(1)
        mae_est += list(e[ok & unchanged])
        mae_true += list(np.abs(P - Ot).mean(1)[ok & unchanged])
        inside += list(e[ok & ch])
        outside += list(e[ok & unchanged])
        # niches: the adjacent cells mapped through the estimate, against the Visium spot's true niche,
        # away from niche borders (one niche within two spot radii) and from the change
        M = np.array(json.loads(p["matrix"]))
        back = A.to_visium(M)(acells[["x", "y"]].to_numpy(float))
        an = _majority(back, acells["niche"].to_numpy(object), sxy, r)
        vt = cKDTree(vcells[["x", "y"]].to_numpy())
        vn = vcells["niche"].to_numpy(object)
        pure = np.array([len(set(vn[i])) == 1 if len(i) else False for i in vt.query_ball_point(sxy, 2 * r)])
        tn = _majority(vcells[["x", "y"]].to_numpy(), vn, sxy, r)
        sel = pure & unchanged & (an != None)  # noqa: E711
        agree += list(an[sel] == tn[sel])
    rel = float(np.mean(mae_est) / np.mean(mae_true))
    res.add(f"per spot, the composition from the adjacent cells is as close to the deconvolution as with the true "
            f"positions (the sampling error): mean absolute error within ×{1 + lim['nbh10_excess']:g} of it",
            rel <= 1 + lim["nbh10_excess"],
            f"{len(mae_est)} spots away from the change: {np.mean(mae_est):.3f} against {np.mean(mae_true):.3f} "
            f"(×{rel:.2f})")
    res.add(f"niche agreement per spot ≥ {lim['nbh10_niche']:.0%} away from niche borders and the change",
            bool(agree) and np.mean(agree) >= lim["nbh10_niche"], f"{np.mean(agree):.1%} of {len(agree)} spots")
    res.add("the planted change between sections shows: spots inside it disagree more than spots away from it",
            bool(inside) and np.mean(inside) > np.mean(outside),
            f"mean absolute error {np.mean(inside):.3f} inside ({len(inside)} spots) against {np.mean(outside):.3f}")

    # 3. edge spots: the coverage flag finds the spots whose footprint leaves the adjacent tissue
    flagged_inner, n_inner = 0, 0
    for _, p in used.iterrows():
        sp = spots[spots["dataset"] == p["dataset"]]
        field = float(pd.read_csv(folder / "truth" / "visium.csv").set_index("dataset").loc[p["dataset"], "field_um"])
        sxy = sp[["x", "y"]].to_numpy(float) - sv.OFFSET_UM
        d_in = np.minimum(sxy, field - sxy).min(1)          # distance from the field's edge
        inner = d_in >= r + 2 * 15.0
        n_inner += int(inner.sum())
        flagged_inner += int((sp["coverage"].to_numpy() < 0.8)[inner].sum())
    res.add(f"edge spots: at most {lim['nbh10_edge']:.0%} of spots well inside the adjacent tissue are flagged",
            n_inner > 0 and flagged_inner / n_inner <= lim["nbh10_edge"],
            f"{flagged_inner} of {n_inner}; {int(used['edge_spots'].sum())} edge spots in all")
    res.metrics.update({"registration_excess_um": round(float(np.mean(excess)), 2), "mae_ratio": round(rel, 3),
                        "niche_agreement": round(float(np.mean(agree)), 3)})
    return res


def nbh14_limits(ctx: Context) -> Result:
    from pydantic import ValidationError

    from ...catalog.manifest import read_affine
    from ...catalog.models import Dataset
    from ...integrate.spec import Adjacent
    res = Result()
    folder, cat, vis, adj = setup(ctx)
    truth = pd.read_csv(folder / "truth" / "adjacent.csv").set_index("visium")
    rec, pairs, types, spots = _run(ctx, "perfect")

    def expected(d, flag, refuse):
        return "ok" if d <= flag else ("flagged" if d <= refuse else "refused")
    exp = [expected(truth.loc[d, "distance_um"], 20, 100) for d in pairs["dataset"]]
    got = pairs["status"].tolist()
    # a low registration score may flag an 'ok' pair; it never lifts a pair
    match = all(g == e or (e == "ok" and g == "flagged" and "score" in str(n))
                for g, e, n in zip(got, exp, pairs["note"], strict=True))
    res.add("pairs within flag_um are compared, between flag_um and refuse_um compared and flagged, beyond refuse_um "
            "refused", match and set(got) == {"ok", "flagged", "refused"},
            ", ".join(f"{s}: {got.count(s)}" for s in ("ok", "flagged", "refused")))
    refused = set(pairs.loc[pairs["status"] == "refused", "dataset"])
    compared = set(pairs.loc[pairs["status"] != "refused", "dataset"])
    res.add("refused pairs have no per-spot or per-type results; the others have both",
            not (refused & set(spots["dataset"])) and not (refused & set(types["dataset"]))
            and compared <= set(spots["dataset"]) and compared <= set(types["dataset"]),
            f"{len(refused)} refused, {len(compared)} compared")
    fl = pairs[pairs["status"] == "flagged"]
    res.add("flagged and refused pairs say why", bool(len(fl)) and pairs.loc[pairs["status"] != "ok", "note"]
            .fillna("").str.len().gt(0).all() and types.loc[types["dataset"].isin(fl["dataset"]), "status"]
            .eq("flagged").all(), "; ".join(sorted(set(pairs["note"].dropna())))[:300])
    lim_rec = rec.get("adjacent", {}).get("limits", {})
    res.add("the limits used are recorded with the result", lim_rec.get("flag_um") == 20.0
            and lim_rec.get("refuse_um") == 100.0, json.dumps(lim_rec))
    rec2, pairs2, _, spots2 = _run(ctx, "perfect", flag_um=50.0, refuse_um=200.0)
    exp2 = [expected(truth.loc[d, "distance_um"], 50, 200) for d in pairs2["dataset"]]
    got2 = pairs2["status"].tolist()
    match2 = all(g == e or (e == "ok" and g == "flagged" and "score" in str(n))
                 for g, e, n in zip(got2, exp2, pairs2["note"], strict=True))
    res.add("the study's own limits are used: with flag 50 µm and refuse 200 µm, 40 µm pairs are compared and 150 µm "
            "pairs flagged", match2 and rec2["adjacent"]["limits"]["flag_um"] == 50.0 and "refused" not in got2,
            ", ".join(f"{s}: {got2.count(s)}" for s in ("ok", "flagged", "refused")))
    try:
        Adjacent(modality="visium", flag_um=100, refuse_um=20)
        bad_limits = False
    except ValidationError:
        bad_limits = True
    # the catalogue's link: checked at import
    base = {"id": "D1-visium", "specimen": "S1", "modality": "visium"}
    refused_links = 0
    for extra in ({"adjacent": "D1-visium", "adjacent_distance_um": 10}, {"adjacent": "D2-if"},
                  {"adjacent_distance_um": 10}, {"adjacent": "D2-if", "adjacent_distance_um": -5}):
        try:
            Dataset(**base, **extra)
        except ValidationError:
            refused_links += 1
    bad_files = 0
    tmp = ctx.scratch("e3a-affine")
    for i, body in enumerate(({"matrix": [[1, 0], [0, 1]]}, {"matrix": [[1, 0, 0], [2, 0, 0]]},
                              {"matrix": [[1, 0, 0], [0, 1, 0], [1, 0, 1]]}, {"no": 1})):
        f = tmp / f"bad{i}.json"
        f.write_text(json.dumps(body), encoding="utf-8")
        try:
            read_affine(f)
        except ValueError:
            bad_files += 1
    res.add("bad limits and bad links are refused: refuse_um below flag_um, a section adjacent to itself, a link "
            "without a distance, a negative distance, malformed or singular transforms",
            bad_limits and refused_links == 4 and bad_files == 4,
            f"limits refused: {bad_limits}; links refused: {refused_links}/4; transform files refused: {bad_files}/4")
    return res


CHECKS = {
    "nbh10_adjacent": nbh10_adjacent,
    "nbh14_limits": nbh14_limits,
}
