"""Checks for extension E2, the Visium steps: VV-VIZ-03 (E2.4, E2.7, E2.8), and VV-VIZ-04 and
05 (deconvolution import, mapping and recovery, E2.5).

They use tier S3b (Space Ranger output folders over the synthetic donors, in both position
file layouts), imported and ingested, through `LocalService`, against the truth written by
the generator and an independent reading of the `.h5` matrices with h5py.
"""
from __future__ import annotations

import base64
import io
import json
import shutil
from pathlib import Path

import numpy as np
import pandas as pd

from ...objects import ObjectStore
from ..synth import visium as sv
from . import Context, Result


def setup(ctx: Context):
    """The synthetic atlas with tier S3b, imported, frozen as r1, its Visium datasets ingested."""
    if "e2v" in ctx.memo:
        return ctx.memo["e2v"]
    folder = ctx.scratch("e2v-truth")
    shutil.copytree(ctx.truth, folder, dirs_exist_ok=True)
    sv.add(folder)
    cat = ctx.new_catalog("e2v")
    rep = cat.import_manifest(folder / "manifest")
    if not rep.ok:
        raise RuntimeError("the manifest with tier S3b does not import: " + "; ".join(map(str, rep.errors))[:500])
    cat.freeze("synthetic-kidney", "r1")
    ds = sorted(d["id"] for d in cat.records("dataset") if d["modality"] == "visium")
    res = ObjectStore.of(cat).ingest(cat, ds)
    if any(r.status == "failed" for r in res):
        raise RuntimeError("Visium datasets failed to ingest: " + "; ".join(r.message for r in res
                                                                            if r.status == "failed")[:500])
    from ...service.local import LocalService
    ctx.memo["e2v"] = (folder, cat, ds, LocalService(cat))
    return ctx.memo["e2v"]


def _pixels(url):
    from PIL import Image
    with Image.open(io.BytesIO(base64.b64decode(url.split(";base64,", 1)[1]))) as im:
        return np.asarray(im.convert("RGB"), float)


def _h5_gene(path, gene):
    """A gene's counts per barcode, read independently with h5py (features × barcodes, CSC)."""
    import h5py
    with h5py.File(path, "r") as f:
        g = f["matrix"]
        names = [x.decode() for x in g["features"]["name"][:]]
        j = names.index(gene)
        bcs = [x.decode() for x in g["barcodes"][:]]
        data, idx, ptr = g["data"][:], g["indices"][:], g["indptr"][:]
        shape = g["shape"][:]
    col = np.zeros(shape[1])
    for b in range(shape[1]):           # column b holds barcode b's counts: rows are features
        lo, hi = ptr[b], ptr[b + 1]
        hit = np.flatnonzero(idx[lo:hi] == j)
        if len(hit):
            col[b] = data[lo + hit[0]]
    return pd.Series(col, index=bcs)


def _darkness(img, x_px, y_px, r_px):
    """The mean darkness (255 − grey) of the image within r_px of each (x_px, y_px)."""
    grey = 255.0 - img.mean(2)
    h, w = grey.shape
    out = []
    for x, y in zip(x_px, y_px, strict=True):
        x0, x1 = max(0, int(np.floor(x - r_px))), min(w, int(np.ceil(x + r_px)) + 1)
        y0, y1 = max(0, int(np.floor(y - r_px))), min(h, int(np.ceil(y + r_px)) + 1)
        yy, xx = np.mgrid[y0:y1, x0:x1]
        m = (xx - x) ** 2 + (yy - y) ** 2 <= r_px ** 2
        out.append(grey[y0:y1, x0:x1][m].mean() if m.any() else np.nan)
    return np.array(out)


class _FakeViewer:
    """Records what `napari_bridge.open_dataset` adds (napari is not needed for the check)."""

    class Layer:
        def __init__(self, name, data, kw):
            self.name, self.data, self.kw = name, data, kw

    def __init__(self):
        self.layers = []

    def add_image(self, data, name=None, **kw):
        self.layers.append(self.Layer(name, data, {**kw, "kind": "image"}))
        return self.layers[-1]

    def add_points(self, data, name=None, **kw):
        self.layers.append(self.Layer(name, data, {**kw, "kind": "points"}))
        return self.layers[-1]


def viz03_spot_geometry(ctx: Context) -> Result:
    from scipy.stats import spearmanr

    from ...gui import mplrender, napari_bridge, plotspec
    res = Result()
    folder, cat, ds, svc = setup(ctx)
    info = json.loads((folder / "truth" / "visium.json").read_text(encoding="utf-8"))
    per = pd.read_csv(folder / "truth" / "visium.csv").set_index("dataset")
    scalef = info["scalefactors"]
    err = {"hires": [], "lowres": []}
    err_um, diam, napari_err, napari_size, drawn, rho, rho_shift, gene_bad, spots_n = [], [], [], [], [], [], [], [], 0
    layouts = set()
    rows = []
    for d in ds:
        truth = pd.read_csv(folder / "truth" / "visium" / f"{d}.spots.csv")
        truth = truth[truth["in_tissue"] == 1].set_index("barcode")
        sp = svc.dataset_spots(d, res="none")
        got = pd.DataFrame(sp["rows"]).set_index("barcode")
        if set(got.index) != set(truth.index):
            res.notes.append(f"{d}: the spots read differ from the spots under tissue")
            err_um.append(np.inf)
            continue
        got = got.loc[truth.index]
        spots_n += len(got)
        layouts.add(per.loc[d, "layout"])
        # µm in the tissue's frame: the image's origin is OFFSET_UM from the tissue's corner
        err_um.append(float(np.max(np.hypot(got["x"] - sv.OFFSET_UM - truth["x_um"],
                                            got["y"] - sv.OFFSET_UM - truth["y_um"]))))
        diam.append(sp["spot_diameter_um"])
        for r in ("hires", "lowres"):
            im = sp["images"][r]
            # where the spot map puts the spot on the image, against Space Ranger's pixel × scalef
            px, py = got["x"] / im["um_per_px"], got["y"] / im["um_per_px"]
            tx, ty = truth["pxl_col_in_fullres"] * scalef[r], truth["pxl_row_in_fullres"] * scalef[r]
            err[r].append(float(np.max(np.hypot(px - tx, py - ty))))
        # the image under the spots is registered: darkness (nuclei) follows the spot's cells
        tile = svc.dataset_image(d, "hires")
        img = _pixels(tile["url"])
        u = tile["um_per_px"]
        x0, y0 = tile["extent_um"][0] + u / 2, tile["extent_um"][2] + u / 2      # pixel 0's centre
        dk = _darkness(img, (got["x"] - x0) / u, (got["y"] - y0) / u, sp["spot_diameter_um"] / 2 / u)
        dk_shift = _darkness(img, (got["x"] + sv.SPACING_UM / 2 - x0) / u, (got["y"] - y0) / u,
                             sp["spot_diameter_um"] / 2 / u)
        if truth["cells"].nunique() > 1:
            rho.append(spearmanr(dk, truth["cells"]).statistic)
            rho_shift.append(spearmanr(dk_shift, truth["cells"]).statistic)
        # the drawing: spots as ellipses of the true diameter in µm, over the image's extent
        spec = svc.dataset_spots(d, res="lowres")["spec"]
        from matplotlib.collections import EllipseCollection
        from matplotlib.figure import Figure
        fig = Figure(figsize=(4, 4))
        dr = mplrender.draw(spec, fig)
        ell = [a for a, _ in dr.hits if isinstance(a, EllipseCollection)]
        ims = dr.ax.get_images()
        ok_draw = bool(ell) and np.allclose(np.asarray(ell[0]._widths) * 2, sp["spot_diameter_um"]) \
            and np.allclose(np.asarray(ell[0].get_offsets()), got[["x", "y"]].to_numpy()) and len(ims) == 1 \
            and np.allclose(ims[0].get_extent(), [sp["images"]["lowres"]["extent_um"][i] for i in (0, 1, 3, 2)]) \
            and not plotspec.problems(spec)
        drawn.append(ok_draw)
        # IBIF napari: the spots (µm) and the image pixel they fall on (via the layer's scale)
        req = {"dataset": d, "visium": cat_geometry(cat, d)}
        v = _FakeViewer()
        napari_bridge.open_dataset(v, req, objects=ObjectStore.of(cat).read(d))
        img_l = next(ly for ly in v.layers if ly.kw["kind"] == "image")
        pts_l = next(ly for ly in v.layers if ly.kw["kind"] == "points")
        su = np.asarray(img_l.kw["scale"], float)
        tr = np.asarray(img_l.kw.get("translate", (0.0, 0.0)), float)
        pts = pd.DataFrame(np.asarray(pts_l.data), columns=["y", "x"], index=got.index)
        pix_x, pix_y = (pts["x"] - tr[1]) / su[1], (pts["y"] - tr[0]) / su[0]
        napari_err.append(float(np.max(np.hypot(pix_x - truth["pxl_col_in_fullres"] * scalef["hires"],
                                                pix_y - truth["pxl_row_in_fullres"] * scalef["hires"]))))
        napari_size.append(float(pts_l.kw["size"]))
        # the spot map's gene colours are the file's counts
        g = svc.dataset_spots(d, color=f"gene:{sv.PLANTED['gene']}", res="none")
        gv = pd.Series({r["barcode"]: r["value"] for r in g["rows"]})
        h5 = _h5_gene(folder / "manifest" / "data" / "visium" / d / "filtered_feature_bc_matrix.h5",
                      sv.PLANTED["gene"])
        if not np.array_equal(gv.loc[truth.index].to_numpy(float), h5.loc[truth.index].to_numpy(float)):
            gene_bad.append(d)
        rows.append({"dataset": d, "layout": per.loc[d, "layout"], "spots": len(got),
                     "hires_err_px": err["hires"][-1], "lowres_err_px": err["lowres"][-1], "um_err": err_um[-1],
                     "napari_err_px": napari_err[-1], "rho": rho[-1] if rho else None,
                     "rho_shifted": rho_shift[-1] if rho_shift else None})
    res.tables["viz03_spots"] = pd.DataFrame(rows)
    hi, lo = max(err["hires"] or [np.inf]), max(err["lowres"] or [np.inf])
    res.metrics.update(datasets=len(ds), spots=spots_n, layouts=sorted(layouts), hires_max_err_px=hi,
                       lowres_max_err_px=lo, um_max_err=max(err_um or [np.inf]),
                       median_rho=float(np.median(rho)) if rho else None,
                       median_rho_shifted=float(np.median(rho_shift)) if rho_shift else None)
    res.add("every spot under tissue is read, from both position file layouts (Space Ranger 1.x and ≥ 2)",
            bool(ds) and np.isfinite(max(err_um or [np.inf])) and layouts == {"sr1", "sr2"},
            f"{spots_n} spots in {len(ds)} datasets; layouts {sorted(layouts)}", "all; both layouts")
    lim = 1.0
    res.add("spot centres on the hires image are within 1 image pixel of Space Ranger's (pixel × scalef)", hi <= lim,
            f"max {hi:.2e} px", f"≤ {lim} px")
    res.add("and on the lowres image", lo <= lim, f"max {lo:.2e} px", f"≤ {lim} px")
    res.add("positions in µm are the planted positions", max(err_um or [np.inf]) <= 0.01,
            f"max {max(err_um or [np.inf]):.2e} µm", "≤ 0.01 µm")
    dd = max((abs(x / sv.SPOT_UM - 1) for x in diam), default=np.inf)
    res.add("the spot diameter is within 2 % of 55 µm", dd <= 0.02, f"max {100 * dd:.2f} %", "≤ 2 %")
    res.add("the spot map draws every spot at that diameter (µm) over the image at its extent", all(drawn) and drawn,
            f"{sum(drawn)} of {len(drawn)} datasets", "all")
    ne = max(napari_err or [np.inf])
    ns = max((abs(s / sv.SPOT_UM - 1) for s in napari_size), default=np.inf)
    res.add("IBIF napari: spots fall on their image pixel (within 1 px) and are 55 µm across (within 2 %)",
            ne <= lim and ns <= 0.02, f"max {ne:.2e} px; size {100 * ns:.2f} %", f"≤ {lim} px; ≤ 2 %")
    mr, ms = (float(np.median(rho)) if rho else np.nan), (float(np.median(rho_shift)) if rho_shift else np.nan)
    res.add("the image is registered: nuclei darkness under a spot follows its cells (median Spearman), "
            "and half a spot spacing off it does not", mr >= 0.5 and mr - ms >= 0.2,
            f"ρ {mr:.2f}; shifted {ms:.2f}", "ρ ≥ 0.5; ≥ 0.2 above shifted")
    res.add("gene colours are the matrix's counts (h5py)", not gene_bad and bool(ds),
            ", ".join(gene_bad) or f"{len(ds)} datasets exact", "exact")
    return res


def cat_geometry(cat, dataset):
    nap = ObjectStore.of(cat).meta(dataset).get("napari")
    return nap.get("visium") if isinstance(nap, dict) else None


# ---- deconvolution (E2.5): VV-VIZ-04 and 05 ------------------------------------------------


def _types():
    from ..synth import niches as sn
    return list(sn.TYPES)


def _deconv_import(ctx, which):
    """Import S3b's `perfect` or `noisy` tables for every Visium dataset (once)."""
    from ...deconvolution import DeconvolutionStore
    folder, cat, ds, svc = setup(ctx)
    memo = f"e2v-deconv-{which}"
    if memo not in ctx.memo:
        st = DeconvolutionStore.of(cat)
        metas = [st.import_table(cat, d, folder / "manifest" / "data" / "visium-deconvolution" / f"{d}.{which}.csv",
                                 "synthetic", which, replace=True) for d in ds]
        ctx.memo[memo] = metas
    return ctx.memo[memo]


def _integration(ctx, result, name, mapping=None):
    from ...integrate import Integrations, IntegrationSpec
    from ..synth.omics import HIERARCHY
    folder, cat, ds, svc = setup(ctx)
    donors = pd.read_csv(folder / "truth" / "donors.csv")
    cohorts = sorted(donors["cohort"].unique())
    spec = IntegrationSpec(name=name, release="r1", select={"cohorts": cohorts},
                           modalities={"visium": ["visium"]}, hierarchy={"nodes": HIERARCHY, "mappings": []},
                           deconvolution={"visium": {"result": result, "mapping": mapping or {}}})
    run = Integrations(cat).run(spec)
    return run, pd.read_csv(Path(run["folder"]) / "proportions.csv"), pd.read_csv(Path(run["folder"]) / "labels.csv")


def viz04_deconvolution_import(ctx: Context) -> Result:
    from ...deconvolution import DeconvolutionError, DeconvolutionStore
    res = Result()
    folder, cat, ds, svc = setup(ctx)
    metas = _deconv_import(ctx, "perfect")
    st = DeconvolutionStore.of(cat)
    tables = {d: pd.read_csv(folder / "manifest" / "data" / "visium-deconvolution" / f"{d}.perfect.csv") for d in ds}
    worst = max(float(np.max(np.abs(st.proportions(d, "synthetic@perfect").drop(columns="barcode").sum(1) - 1)))
                for d in ds)
    res.add("every table imports, and every spot's proportions sum to 1",
            len(metas) == len(ds) and all(m["kind"] == "proportions" for m in metas) and worst <= 1e-9,
            f"{len(metas)} tables; max |Σ − 1| {worst:.1e}", "all; ≤ 1e-9")
    # donor sums against an independent sum of the files
    run, long, labels = _integration(ctx, "synthetic@perfect", "vv-viz04")
    donor_of = {d["id"]: d["donor"] for d in svc.datasets()}
    indep = pd.concat([t.assign(donor=donor_of[d]) for d, t in tables.items()])
    tys = _types()
    norm = indep[tys].div(indep[tys].sum(1), axis=0)
    ind = norm.assign(donor=indep["donor"].to_numpy()).groupby("donor")[tys].sum()
    got = long[(long["modality"] == "visium") & long["node"].isin(tys)].pivot_table(index="donor", columns="node",
                                                                                   values="count")
    diff = float(np.max(np.abs(got.reindex(index=ind.index, columns=tys).to_numpy() - ind.to_numpy())))
    res.add("donor sums (spot-equivalents) equal an independent sum of the files", diff <= 1e-9,
            f"{len(ind)} donors; max |Δ| {diff:.1e}", "≤ 1e-9")
    # unmapped types are listed, and left out (not folded into another type)
    d0 = ds[0]
    t = tables[d0].copy()
    rng = np.random.default_rng(4)
    t["Mystery"] = rng.uniform(0, 0.2, len(t))
    t["background"] = rng.uniform(0, 0.1, len(t))
    t[[*tys, "Mystery", "background"]] = t[[*tys, "Mystery", "background"]].div(
        t[[*tys, "Mystery", "background"]].sum(1), axis=0)
    path = ctx.scratch("viz04") / f"{d0}.extra.csv"
    t.to_csv(path, index=False)
    st.import_table(cat, d0, path, "synthetic", "extra", mapping={"background": None}, replace=True)
    for d in ds[1:]:
        st.import_table(cat, d, folder / "manifest" / "data" / "visium-deconvolution" / f"{d}.perfect.csv",
                        "synthetic", "extra", replace=True)
    _, long_x, lab = _integration(ctx, "synthetic@extra", "vv-viz04-extra")
    lab = lab[lab["dataset"] == d0].set_index("label")
    listed = (not bool(lab.loc["Mystery", "mapped"]) and lab.loc["Mystery", "reason"] == "no mapping"
              and not bool(lab.loc["background", "mapped"]) and "not a cell type" in lab.loc["background", "reason"])
    a = long[(long["depth"] == 2)].set_index(["donor", "node"])["proportion"]
    b = long_x[(long_x["depth"] == 2)].set_index(["donor", "node"])["proportion"]
    same = float(np.nanmax(np.abs(a - b.reindex(a.index))))
    res.add("unmapped type columns are listed with the reason, and left out of the proportions",
            listed and same <= 1e-9, f"listed: {listed}; proportions unchanged within {same:.1e}", "listed; ≤ 1e-9")
    # invalid tables are refused
    bad = {"a negative value": t.assign(PT=-t["PT"]), "a barcode not of the dataset": pd.concat(
        [t, t.iloc[[0]].assign(barcode="NOT-A-SPOT")]), "a barcode twice": pd.concat([t, t.iloc[[0]]]),
        "a non-numeric column": t.assign(PT="x")}
    refused = []
    for why, frame in bad.items():
        p = ctx.scratch("viz04") / "bad.csv"
        frame.to_csv(p, index=False)
        try:
            st.import_table(cat, d0, p, "synthetic", "bad", replace=True)
        except DeconvolutionError:
            refused.append(why)
    res.add("invalid tables are refused", len(refused) == len(bad), f"{len(refused)} of {len(bad)} refused",
            "all")
    # abundances (estimated cells, as cell2location gives): the kind, proportions, and weight: total
    cells = pd.read_csv(folder / "truth" / "visium" / f"{d0}.spots.csv").set_index("barcode")
    ab = tables[d0].set_index("barcode")[tys].mul(cells["cells"].reindex(tables[d0]["barcode"]).to_numpy(), axis=0)
    p_ab = ctx.scratch("viz04") / f"{d0}.abundance.csv"
    ab.reset_index().to_csv(p_ab, index=False)
    m = st.import_table(cat, d0, p_ab, "synthetic", "abundance", replace=True)
    pa = st.proportions(d0, "synthetic@abundance").set_index("barcode")
    pp = st.proportions(d0, "synthetic@perfect").set_index("barcode").loc[pa.index]
    ok_ab = m["kind"] == "abundances" and float(np.max(np.abs(pa[tys].to_numpy() - pp[tys].to_numpy()))) <= 1e-6
    res.add("abundance tables are recognised, and their proportions are the rows over their totals", ok_ab,
            f"kind {m['kind']}", "abundances; ≤ 1e-6")
    res.metrics.update(datasets=len(ds), donors=int(len(ind)), spots=int(sum(m["rows"] for m in metas)))
    return res


def viz05_deconvolution_truth(ctx: Context) -> Result:
    from ...integrate.concordance import concordance
    res = Result()
    folder, cat, ds, svc = setup(ctx)
    _deconv_import(ctx, "perfect")
    _deconv_import(ctx, "noisy")
    tys = _types()
    donor_of = {d["id"]: d["donor"] for d in svc.datasets()}
    # the truth: each donor's mean over its spots under tissue (with cells) of the true composition
    rows, exp_rows = [], []
    for d in ds:
        t = pd.read_csv(folder / "truth" / "visium" / f"{d}.spots.csv")
        t = t[(t["in_tissue"] == 1) & (t["cells"] > 0)]
        p = t[[f"n:{ty}" for ty in tys]].to_numpy(float)
        p = p / p.sum(1, keepdims=True)
        b = p * np.array([sv.BIAS.get(ty, 1.0) for ty in tys])
        b = b / b.sum(1, keepdims=True)
        rows.append(pd.DataFrame(p, columns=tys).assign(donor=donor_of[d]))
        exp_rows.append(pd.DataFrame(b, columns=tys).assign(donor=donor_of[d]))
    truth = pd.concat(rows).groupby("donor")[tys].mean()
    expect = pd.concat(exp_rows).groupby("donor")[tys].mean()
    _, perfect, _ = _integration(ctx, "synthetic@perfect", "vv-viz05-perfect")
    _, noisy, _ = _integration(ctx, "synthetic@noisy", "vv-viz05-noisy")
    got = perfect[(perfect["depth"] == 2) & perfect["node"].isin(tys)].pivot_table(index="donor", columns="node",
                                                                                   values="proportion")
    err = float(np.max(np.abs(got.reindex(index=truth.index, columns=tys).to_numpy() - truth.to_numpy())))
    res.add("with the perfect table, every donor's proportions are the truth", err <= 1e-5,
            f"{len(truth)} donors × {len(tys)} types; max |Δ| {err:.1e}", "≤ 1e-5 (the tables have 6 decimals)")
    both = pd.concat([perfect.assign(modality="perfect"), noisy.assign(modality="noisy")])
    conc = concordance(both[both["depth"] == 2], "perfect", "noisy")
    conc = conc[conc["node"].isin(tys)].set_index("node")
    known = (expect - truth).mean()
    gap = (conc["bias"] - known.reindex(conc.index)).abs()
    tab = pd.DataFrame({"node": conc.index, "planted_bias": known.reindex(conc.index).to_numpy(),
                        "recovered_bias": conc["bias"].to_numpy(), "bias_low": conc["bias_low"].to_numpy(),
                        "bias_high": conc["bias_high"].to_numpy(), "ccc": conc["ccc"].to_numpy(),
                        "n_donors": conc["n_donors"].to_numpy()})
    res.tables["viz05_bias"] = tab
    lim = 0.02
    res.add("with the noisy table, concordance recovers the planted bias of every type", bool(len(gap))
            and float(gap.max()) <= lim, f"max |recovered − planted| {float(gap.max()):.3f}", f"≤ {lim}")
    shown = [ty for ty in conc.index if not (conc.loc[ty, "bias_low"] <= 0 <= conc.loc[ty, "bias_high"])]
    res.add("the biased types are flagged: the bias CI excludes 0 for Podocyte and Macrophage",
            set(sv.BIAS) <= set(shown), ", ".join(shown) or "none",
            ", ".join(sv.BIAS) + " (others may shift by renormalisation)")
    res.metrics.update(donors=int(len(truth)), **{f"bias_{k}": round(float(v), 4) for k, v in conc["bias"].items()})
    return res


CHECKS = {f.__name__: f for f in (viz03_spot_geometry, viz04_deconvolution_import, viz05_deconvolution_truth)}
