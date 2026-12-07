"""Checks for extension E3: the window engine (VV-NBH-01, 02, 11) and niche types (VV-NBH-03,
04, 08).

They use the niche tier (`vv.synth.niches`): imaging sections and 50 µm volumes laid out in
planted niches. Window counts are checked against a brute-force count of every cell, covered
fractions against an independent grid estimate, and the effect of slab thickness against
Poisson expectations from the planted densities.
"""
from __future__ import annotations

import json
import shutil

import numpy as np
import pandas as pd

from ...integrate import neighbourhoods as nb
from ...objects import ObjectStore
from ..synth import niches as sn
from . import Context, Result


def setup(ctx: Context):
    if "e3" in ctx.memo:
        return ctx.memo["e3"]
    folder = ctx.scratch("e3-truth")
    shutil.copytree(ctx.truth, folder, dirs_exist_ok=True)
    info = sn.add(folder)
    cat = ctx.new_catalog("e3")
    if not cat.import_manifest(folder / "manifest").ok:
        raise RuntimeError("the manifest with the niche tier does not import")
    cat.freeze("synthetic-kidney", "r1")
    ds = sorted(d["id"] for d in cat.records("dataset") if d["id"].endswith(("-niche2d", "-niche3d")))
    res = ObjectStore.of(cat).ingest(cat, ds)
    if any(r.status == "failed" for r in res):
        raise RuntimeError("niche datasets failed to ingest")
    ctx.memo["e3"] = (folder, cat, ds, info)
    return ctx.memo["e3"]


def _brute(cells, w, r):
    """Counts per window and type by distance to every cell (no tree), with the same slab rule."""
    x, y = cells["x"].to_numpy(), cells["y"].to_numpy()
    z = cells["z"].to_numpy() if "z" in cells.columns else None
    types = cells["type"].to_numpy()
    out = []
    for row in w.itertuples():
        inside = (x - row.x) ** 2 + (y - row.y) ** 2 <= r * r
        if z is not None and row.z_lo is not None and not pd.isna(row.z_lo):
            inside &= (z >= row.z_lo) & (z < row.z_hi)
        out.append(pd.Series(types[inside]).value_counts().to_dict())
    return out


def nbh01_windows_exact(ctx: Context) -> Result:
    res = Result()
    folder, cat, ds, info = setup(ctx)
    store = ObjectStore.of(cat)
    bad, n_windows, edge_err, n_edge = [], 0, 0.0, 0
    rng = np.random.default_rng([ctx.spec.seed, 3])
    for d in ds:
        cells = nb.dataset_cells(store.read(d))
        for spec in (nb.WindowSpec(), nb.WindowSpec(slab="stack", slab_um=10), nb.WindowSpec(edge="keep",
                                                                                              min_covered=0.0)):
            if "z" not in cells.columns and spec.slab != "whole":
                continue
            w, m = nb.windows(cells, spec)
            n_windows += len(w)
            ref = _brute(cells, w, spec.radius)
            types = [c[2:] for c in w.columns if c.startswith("n:")]
            for row, rc in zip(w.itertuples(), ref, strict=True):
                got = {t: int(w.at[row.Index, f"n:{t}"]) for t in types}
                if {k: v for k, v in got.items() if v} != {k: int(v) for k, v in rc.items() if v}:
                    bad.append(f"{d}:{row.window}")
            # members are the cells counted
            if not (m.groupby("window").size().reindex(w["window"], fill_value=0).to_numpy() == w["cells"].to_numpy()).all():
                bad.append(f"{d}: members")
            # covered fractions of edge windows against a fine grid inside each disc
            x0, x1, y0, y1 = cells["x"].min(), cells["x"].max(), cells["y"].min(), cells["y"].max()
            edge = w[w["covered"] < 1 - 1e-9]
            for row in edge.sample(min(len(edge), 5), random_state=int(rng.integers(1 << 30))).itertuples():
                g = np.linspace(-spec.radius, spec.radius, 1201)
                gx, gy = np.meshgrid(row.x + g, row.y + g)
                disc = (gx - row.x) ** 2 + (gy - row.y) ** 2 <= spec.radius ** 2
                inside = disc & (gx >= x0) & (gx <= x1) & (gy >= y0) & (gy <= y1)
                edge_err = max(edge_err, abs(inside.sum() / disc.sum() - row.covered))
                n_edge += 1
            if not np.allclose(w.loc[w["covered"] >= 1 - 1e-9, "covered"], 1.0, atol=1e-9):
                bad.append(f"{d}: interior coverage")
    res.add("every window's counts equal a brute-force count of the cells inside its disc / cylinder", not bad,
            f"{n_windows - len(bad)} of {n_windows} windows" + (f"; {bad[:3]}" if bad else ""), "all")
    res.add("covered fractions of edge windows equal an independent grid estimate", edge_err < 2e-3,
            f"largest difference {edge_err:.1e} over {n_edge} edge windows", "< 2e-3 (grid resolution)")
    return res


def nbh02_geometry(ctx: Context) -> Result:
    from scipy.spatial import cKDTree
    res = Result()
    spec = nb.WindowSpec()
    pts = nb.hex_lattice(0, 1000, 0, 1000, spec.spacing_um)
    d, _ = cKDTree(pts).query(pts, k=7)
    nn = d[:, 1:]
    interior = (pts[:, 0] > 150) & (pts[:, 0] < 850) & (pts[:, 1] > 150) & (pts[:, 1] < 850)
    six = np.allclose(nn[interior], spec.spacing_um, rtol=0, atol=1e-9)
    res.add("the lattice is Visium's: every interior centre has six neighbours at exactly the spacing", six,
            f"spacing {np.median(nn[interior]):.9f} µm", f"{spec.spacing_um} µm, 6 neighbours")
    # the boundary: on the radius is in, just past it is out; the slab is [lo, hi)
    r = spec.radius
    probe = pd.DataFrame({"x": [500.0, 500.0 + r, 500.0 + r + 1e-6, 500.0, 500.0], "y": [500.0] * 5,
                          "z": [5.0, 5.0, 5.0, 0.0, 10.0], "type": ["a", "on", "past", "z_lo", "z_hi"]})
    cells = pd.concat([probe, pd.DataFrame({"x": [0.0, 1000.0], "y": [0.0, 1000.0], "z": [0.0, 20.0],
                                            "type": ["corner", "corner"]})], ignore_index=True)
    w, m = nb.windows(cells, nb.WindowSpec(layout="cells", slab="stack", slab_um=10), z_extent=(0.0, 20.0))
    at = w[(w["x"] == 500.0) & (w["y"] == 500.0) & (w["slab"] == 0)].iloc[0]
    got = {t: int(at.get(f"n:{t}", 0)) for t in ("a", "on", "past", "z_lo", "z_hi")}
    want = {"a": 1, "on": 1, "past": 0, "z_lo": 1, "z_hi": 0}
    res.add("a cell on the radius is in, one 1 µm × 10⁻⁶ past it is out; a slab holds [z_lo, z_hi)",
            got == want, str(got), str(want))
    th = w["thickness_um"].dropna()
    w1, _ = nb.windows(cells, nb.WindowSpec(slab="single", slab_um=10), z_extent=(0.0, 50.0))
    res.add("diameter, slab thickness and stacking are as set", spec.diameter_um == 55.0 and np.allclose(th, 10.0)
            and set(w["slab"]) == {0, 1} and np.allclose(w1["thickness_um"], 10.0)
            and np.allclose(w1["z_lo"], 20.0), f"stack slabs {sorted(set(w['slab']))}, thickness {th.iloc[0]:.1f}; "
            f"single slab {w1['z_lo'].iloc[0]:.1f}–{w1['z_hi'].iloc[0]:.1f} µm", "55 µm; 10 µm slabs; centred")
    return res


def nbh11_slab_thickness(ctx: Context) -> Result:
    res = Result()
    folder, cat, ds, info = setup(ctx)
    store = ObjectStore.of(cat)
    rare_t, rare_n = "T cell", "healthy cortex"
    p_rare = sn.NICHES[rare_n][sn.TYPES.index(rare_t)]
    r = nb.WindowSpec().radius
    rows, comp_err = [], []
    for d in (x for x in ds if x.endswith("-niche3d")):
        o = store.read(d)
        cells = nb.dataset_cells(o)
        niche = pd.read_csv(folder / "truth" / "niches" / f"{d}.csv").set_index("label")["niche"]
        cells["niche"] = niche.reindex(o["object_id"].to_numpy()).to_numpy() if "object_id" in o.columns else niche.to_numpy()
        truth = cells["type"].value_counts(normalize=True)
        for label, spec in (("whole (50 µm)", nb.WindowSpec()), ("10 µm slab", nb.WindowSpec(slab="single",
                                                                                              slab_um=10))):
            w, m = nb.windows(cells, spec, z_extent=(0.0, sn.DEPTH_UM))
            tot = w[[c for c in w.columns if c.startswith("n:")]].sum()
            est = (tot / tot.sum()).rename(lambda c: c[2:])
            comp_err.append({"dataset": d, "slab": label, "windows": len(w),
                             "max abs error": float((est.reindex(truth.index, fill_value=0) - truth).abs().max()),
                             "cells": int(tot.sum())})
            # windows wholly inside healthy cortex: how often they hold a rare T cell
            mm = m.assign(niche=cells["niche"].to_numpy()[m["cell"].to_numpy(int)])
            pure = mm.groupby("window")["niche"].agg(lambda s: s.nunique() == 1 and s.iloc[0] == rare_n)
            pw = w[w["window"].isin(pure[pure].index)]
            thick = float(pw["thickness_um"].iloc[0]) if len(pw) else np.nan
            rows.append({"dataset": d, "slab": label, "windows": len(pw), "with T": int((pw[f"n:{rare_t}"] > 0).sum()
                         if f"n:{rare_t}" in pw else 0), "thickness": thick})
    comp = pd.DataFrame(comp_err)
    res.tables["nbh11_composition"] = comp
    # sampling error of a proportion from the windows' cells (windows overlap little at 100 µm)
    worst = comp.assign(se=np.sqrt(0.25 / comp["cells"])).eval("z = `max abs error` / se")["z"].max()
    res.add("both the whole volume and a 10 µm slab recover each section's cell type composition",
            worst <= 4.0, f"largest error {comp['max abs error'].max():.3f} ({worst:.1f} SE)", "≤ 4 SE")
    t = pd.DataFrame(rows).groupby("slab").agg(windows=("windows", "sum"), with_t=("with T", "sum"),
                                               thickness=("thickness", "median")).reset_index()
    # expected P(≥ 1 T cell) in a pure healthy-cortex window, by thickness: Poisson
    lam = sn.DENSITY_3D * np.pi * r * r * p_rare
    t["expected"] = 1 - np.exp(-lam * t["thickness"])
    t["observed"] = t["with_t"] / t["windows"]
    t["z"] = (t["observed"] - t["expected"]) / np.sqrt(t["expected"] * (1 - t["expected"]) / t["windows"])
    res.tables["nbh11_rare"] = t
    ok = (t["windows"] >= 20).all() and (t["z"].abs() <= 3).all()
    res.add("rare types are found more often in thicker windows, as the planted density predicts",
            ok and t.set_index("slab").loc["whole (50 µm)", "observed"] > t.set_index("slab").loc["10 µm slab", "observed"],
            "; ".join(f"{r.slab}: {r.observed:.3f} vs {r.expected:.3f} expected ({r.windows} windows)"
                      for r in t.itertuples()), "|z| ≤ 3 each; thicker > thinner")
    res.notes.append("Niche tier: " + json.dumps({k: info[k] for k in ("datasets", "cells", "field_um", "depth_um")}))
    return res


# ---- niche types (step 2) --------------------------------------------------------------------


def _truth_windows(ctx):
    """Every niche dataset's lattice windows, with the planted niche of windows wholly inside one
    niche (`truth`, else None). {modality: frame}."""
    if "e3-windows" in ctx.memo:
        return ctx.memo["e3-windows"]
    folder, cat, ds, info = setup(ctx)
    store = ObjectStore.of(cat)
    out = {}
    for d in ds:
        o = store.read(d)
        cells = nb.dataset_cells(o)
        niche = pd.read_csv(folder / "truth" / "niches" / f"{d}.csv").set_index("label")["niche"]
        cells["niche"] = niche.reindex(o["object_id"].to_numpy()).to_numpy()
        w, m = nb.windows(cells, z_extent=(0.0, sn.DEPTH_UM) if "z" in cells.columns else None)
        mm = m.assign(n=cells["niche"].to_numpy()[m["cell"].to_numpy(int)])
        pure = mm.groupby("window")["n"].agg(lambda x: x.iloc[0] if x.nunique() == 1 else None)
        mod = "3d-cytometry" if d.endswith("-niche3d") else "multiplex-if"
        out.setdefault(mod, []).append(w.assign(truth=w["window"].map(pure), dataset=d))
    ctx.memo["e3-windows"] = {k: pd.concat(v, ignore_index=True) for k, v in out.items()}
    return ctx.memo["e3-windows"]


def _oracle(W):
    """The best any method can do: each pure window's niche by its multinomial likelihood under
    the true compositions and proportions. Returns (ARI, accuracy)."""
    from ...integrate import niches as N
    names = list(sn.NICHES)
    P = np.array([sn.NICHES[k] for k in names]) + 1e-4
    P /= P.sum(1, keepdims=True)
    ok = W["truth"].notna().to_numpy()
    C = N.counts_of(W[ok], sn.TYPES)
    lab = np.array(names)[(C @ np.log(P).T + np.log([sn.BASE[k] for k in names])).argmax(1)]
    return N.ari(lab, W.loc[ok, "truth"]), float((lab == W.loc[ok, "truth"].to_numpy()).mean())


def nbh03_niches_recovered(ctx: Context) -> Result:
    from ...integrate import niches as N
    res = Result()
    W = _truth_windows(ctx)
    d2, t2 = N.define({"multiplex-if": W["multiplex-if"]}, sn.TYPES, seed=ctx.spec.seed)
    res.add("the stability rule finds the planted number of niche types", d2.k == len(sn.NICHES),
            f"k = {d2.k}; stability {d2.stability}", f"{len(sn.NICHES)}")
    ok = t2["truth"].notna()
    a2 = N.ari(t2.loc[ok, "niche"], t2.loc[ok, "truth"])
    o2, _ = _oracle(W["multiplex-if"])
    dj, tj = N.define(W, sn.TYPES, k=len(sn.NICHES), seed=ctx.spec.seed)
    okj = tj["truth"].notna() & (tj["modality"] == "3d-cytometry")
    aj = N.ari(tj.loc[okj, "niche"], tj.loc[okj, "truth"])
    o3, _ = _oracle(W["3d-cytometry"])
    res.metrics.update(ari_2d=a2, oracle_2d=o2, ari_joint_3d=aj, oracle_3d=o3)
    res.add("niches defined on 2D windows recover the planted niches, close to the best possible", a2 >= o2 - 0.1,
            f"ARI {a2:.3f}; oracle {o2:.3f}", "≥ oracle − 0.10")
    res.add("the joint definition (2D and 3D, modality as batch) recovers them on the 3D windows", aj >= o3 - 0.15,
            f"ARI {aj:.3f}; oracle {o3:.3f}", "≥ oracle − 0.15")
    res.add("each niche records the share of its windows from each modality",
            all(abs(sum(x.values()) - 1) < 1e-9 and set(x) <= set(W) for x in dj.modality_share),
            f"{dj.modality_share[0]}", "shares sum to 1")
    return res


def nbh04_transfer(ctx: Context) -> Result:
    from ...integrate import niches as N
    res = Result()
    W = _truth_windows(ctx)
    d2, t2 = N.define({"multiplex-if": W["multiplex-if"]}, sn.TYPES, k=len(sn.NICHES), seed=ctx.spec.seed)
    ok = t2["truth"].notna()
    named = t2[ok].groupby("niche")["truth"].agg(lambda x: x.value_counts().index[0])
    a = N.assign(d2, W["3d-cytometry"], "3d-cytometry")
    ok3 = a["truth"].notna()
    acc = float((a.loc[ok3, "niche"].map(named) == a.loc[ok3, "truth"]).mean())
    _, oacc = _oracle(W["3d-cytometry"])
    res.add("niches defined on 2D sections transfer to 3D volumes: windows wholly inside one niche get its type",
            acc >= oacc - 0.1, f"{acc:.1%} correct; oracle {oacc:.1%}", "≥ oracle − 10 points")
    res.add("transferred windows carry a confidence in [0, 1]", a["confidence"].between(0, 1).all(),
            f"median {a['confidence'].median():.2f}", "[0, 1]")
    # windows unlike any niche: only T cells, or only podocytes and fibroblasts in equal parts
    odd = pd.DataFrame({"cells": [20, 20], **{f"n:{t}": [0, 0] for t in sn.TYPES}})
    odd.loc[0, "n:T cell"] = 20
    odd.loc[1, ["n:Podocyte", "n:Fibroblast"]] = 10
    oa = N.assign(d2, odd, "3d-cytometry")
    normal = float((a["niche"] == "(unassigned)").mean())
    res.add("windows unlike any niche are unassigned, not forced; ordinary windows are not",
            (oa["niche"] == "(unassigned)").all() and normal <= 0.02,
            f"odd windows: {list(oa['niche'])}; ordinary unassigned {normal:.1%}", "odd unassigned; ≤ 2 %")
    return res


def nbh08_versions(ctx: Context) -> Result:
    from ...integrate import niches as N
    res = Result()
    folder, cat, ds, info = setup(ctx)
    W = _truth_windows(ctx)
    reg = N.NicheRegistry(ctx.scratch("e3-niches"))
    d, _ = N.define(W, sn.TYPES, name="kidney-niches", k=len(sn.NICHES), seed=ctx.spec.seed)
    v1 = reg.register(d)
    again = reg.register(N.define(W, sn.TYPES, name="kidney-niches", k=len(sn.NICHES), seed=ctx.spec.seed)[0])
    named = reg.register(d.rename(["healthy cortex", "fibrotic", "injury", "glomerular"][: d.k]))
    res.add("the same definition registers as the same version; a renamed one as the next",
            v1.version == again.version == 1 and named.version == 2, f"{v1.ref}, {again.ref}, {named.ref}",
            "@1, @1, @2")
    a1 = N.assign(reg.get(v1.ref), W["3d-cytometry"], "3d-cytometry")
    a2 = N.assign(reg.get(named.ref), W["3d-cytometry"], "3d-cytometry")
    a1b = N.assign(reg.get("kidney-niches@1"), W["3d-cytometry"], "3d-cytometry")
    res.add("every result names its definition version", set(a1["definition"]) == {"kidney-niches@1"}
            and set(a2["definition"]) == {"kidney-niches@2"}, f"{set(a1['definition'])}, {set(a2['definition'])}",
            "name@version")
    res.add("an earlier version stays reproducible after a new one is registered", a1["niche"].equals(a1b["niche"])
            and reg.get("kidney-niches").version == 2, "identical assignments from @1; latest is @2", "identical")
    return res


CHECKS = {f.__name__: f for f in (nbh01_windows_exact, nbh02_geometry, nbh11_slab_thickness, nbh03_niches_recovered,
                                  nbh04_transfer, nbh08_versions)}
