"""Checks for E3.3's gene programmes: VV-NBH-12.

The niche tier and tier S3b in one catalogue, S3b written with `visium.PROGRAMME`: in every
Visium section, half the healthy-cortex patches are an "injured cortex" niche with the same
composition, whose PT cells express an injury programme (20 genes, ×4). The niche tier's imaging
sections have no such niche (and no RNA). A curated programme of the planted genes is registered.
"""
from __future__ import annotations

import shutil

import numpy as np
import pandas as pd

from ...objects import ObjectStore
from ..synth import niches as sn
from ..synth import visium as sv
from . import Context, Result

SPOT_CELLS = 10


def setup(ctx: Context):
    if "e3p" in ctx.memo:
        return ctx.memo["e3p"]
    import json

    from ...deconvolution import DeconvolutionStore
    from ...integrate.programmes import Programme, ProgrammeRegistry
    folder = ctx.scratch("e3p-truth")
    shutil.copytree(ctx.truth, folder, dirs_exist_ok=True)
    sn.add(folder)
    sv.add(folder, programme=sv.PROGRAMME)
    cat = ctx.new_catalog("e3p")
    if not cat.import_manifest(folder / "manifest").ok:
        raise RuntimeError("the manifest with the programme niche does not import")
    cat.freeze("synthetic-kidney", "r1")
    recs = cat.records("dataset")
    niche_ds = sorted(d["id"] for d in recs if d["id"].endswith("-niche2d"))
    vis = sorted(d["id"] for d in recs if d["modality"] == "visium")
    res = ObjectStore.of(cat).ingest(cat, niche_ds + vis)
    if any(r.status == "failed" for r in res):
        raise RuntimeError("datasets failed to ingest: " + "; ".join(r.message for r in res if r.status == "failed")[:400])
    st = DeconvolutionStore.of(cat)
    for d in vis:
        st.import_table(cat, d, folder / "manifest" / "data" / "visium-deconvolution" / f"{d}.perfect.csv",
                        "synthetic", "perfect")
    planted = json.loads((folder / "truth" / "visium_programme.json").read_text(encoding="utf-8"))
    prog = ProgrammeRegistry.of(cat).register(Programme(name=planted["name"], genes={g: 1.0 for g in planted["genes"]},
                                                         source="curated", description="VV-NBH-12's planted programme"))
    ctx.memo["e3p"] = (folder, cat, niche_ds, vis, planted, prog)
    return ctx.memo["e3p"]


def _spec(ctx, definition="none", programmes=(), name="vv-e3p"):
    from ...integrate.spec import IntegrationSpec
    from ..synth import omics
    folder, cat, niche_ds, vis, planted, prog = setup(ctx)
    donors = pd.read_csv(folder / "truth" / "donors.csv")
    return IntegrationSpec(
        name=name, release="r1", select={"cohorts": sorted(donors["cohort"].unique()), "datasets": niche_ds + vis},
        modalities={"if2d": ["multiplex-if"], "visium": ["visium"]},
        hierarchy={"nodes": omics.HIERARCHY, "mappings": omics.MAPPINGS},
        deconvolution={"visium": {"result": "synthetic@perfect"}},
        niches={"definition": definition, "spots": {"cells": SPOT_CELLS}, "programmes": list(programmes)})


def _truth_spots(folder, vis):
    out = []
    for d in vis:
        t = pd.read_csv(folder / "truth" / "visium" / f"{d}.spots.csv")
        t = t[(t["in_tissue"] == 1) & (t["cells"] > 0)]
        out.append(t.assign(dataset=d)[["dataset", "barcode", "niche", "pure", "cells"]])
    return pd.concat(out, ignore_index=True)


def nbh12_programmes(ctx: Context) -> Result:
    from ...expression import ExpressionStore
    from ...integrate import niches as N
    from ...integrate.programmes import Programme, ProgrammeRegistry, dataset_scores
    from ...integrate.run import Integrations
    res = Result()
    lim = ctx.limits
    folder, cat, niche_ds, vis, planted, prog = setup(ctx)
    es = ExpressionStore.of(cat)
    reg = ProgrammeRegistry.of(cat)

    # 1. scores: an independent calculation; NA where too few of the genes are measured
    d0 = vis[0]
    f = es.features(d0)
    gene = (f["type"] == "Gene Expression").to_numpy() if "type" in f.columns else np.ones(len(f), bool)
    m = es.matrix(d0).toarray().astype(float)[:, gene]
    names = f["name"].to_numpy()[gene].tolist()
    lib = m.sum(1)
    cols = [names.index(g) for g in planted["genes"]]
    with np.errstate(divide="ignore", invalid="ignore"):
        want = np.log1p(m[:, cols].mean(1) / lib * 1e4)
    got = dataset_scores(es, d0, [prog])[prog.name].to_numpy()
    off = Programme(name="off-panel", genes={**{g: 1.0 for g in planted["genes"][:3]},
                                             **{f"NOTAGENE{i}": 1.0 for i in range(5)}})
    na = dataset_scores(es, d0, [off])["off-panel"]
    res.add("a spot's programme score is log1p of the weighted mean CP10k of its genes (independent calculation); "
            "a programme with too few of its genes measured is NA, not 0",
            np.allclose(got, want, atol=1e-9, equal_nan=True) and na.isna().all(),
            f"largest difference {np.nanmax(np.abs(got - want)):.2g}; 3 of 8 genes measured (min 50%): "
            f"{'NA' if na.isna().all() else 'scored'}")
    again = reg.register(Programme(name=prog.name, genes=dict(prog.genes), source="curated",
                                   description=prog.description))
    changed = reg.register(Programme(name=prog.name, genes={**prog.genes, planted["genes"][0]: 2.0}, source="curated"))
    res.add("programmes are versioned records: the same content keeps its version, a change makes a new one",
            again.version == prog.version and changed.version == prog.version + 1,
            f"{prog.ref}, again {again.ref}, changed {changed.ref}")

    # 2. definitions on Visium spots and imaging windows, jointly; k as the planted compositions.
    # The composition clustering is the same with or without the programme; with it, the niche
    # holding healthy and injured cortex is split by the programme score.
    integ = Integrations(cat)
    w_prog = integ.windows(_spec(ctx, programmes=[prog.ref]))
    k = len(sn.NICHES)
    types = sorted(sn.TYPES)
    d_prog, train = N.define(w_prog, types, name="vv-e3p", k=k, seed=ctx.spec.seed, programmes=[prog.ref])
    d_comp, train_c = N.define({m: w.drop(columns=[c for c in w.columns if c.startswith("p:")])
                                for m, w in w_prog.items()}, types, name="vv-e3p-comp", k=k, seed=ctx.spec.seed)
    truth = _truth_spots(folder, vis)
    pure = truth[truth["pure"].astype(bool)]
    healthy, injured = planted["from"], planted["niche"]

    def best(tr):
        """Each planted niche's commonest definition niche (pure Visium spots)."""
        t = tr[tr["modality"] == "visium"].merge(pure, on=["dataset", "barcode"], suffixes=("", "_true"))
        return pd.crosstab(t["niche_true"], t["niche"]).idxmax(axis=1)
    bp, bc = best(train), best(train_c)
    splits = d_prog.settings.get("splits", [])
    low, high = (splits[0]["niche"], splits[0]["high"]) if len(splits) == 1 else (None, None)
    expect = {healthy: low, injured: high}

    def pair_accuracy(t):
        """Balanced accuracy over the pair's pure spots that fall in either half."""
        t = t.merge(pure, on=["dataset", "barcode"], suffixes=("", "_true"))
        t = t[t["niche_true"].isin(expect) & t["niche"].isin([low, high])]
        return float(np.mean([(t.loc[t["niche_true"] == n, "niche"] == expect[n]).mean() for n in expect])) \
            if len(t) else 0.0, len(t)
    acc, n_acc = pair_accuracy(train[train["modality"] == "visium"])
    res.add(f"with the programme, the one composition niche holding both is split in two in Visium "
            f"(one split, healthy → low half, injured → high half), balanced accuracy ≥ {lim['nbh12_split']:.0%}",
            len(splits) == 1 and bp.get(healthy) == low and bp.get(injured) == high and acc >= lim["nbh12_split"],
            f"splits {[(s['niche'], round(s['separation'], 2), round(s['share_high'], 2)) for s in splits]}; "
            f"{healthy} → {bp.get(healthy)}, {injured} → {bp.get(injured)}; accuracy {acc:.1%} of {n_acc} spots")
    res.add("without it (composition alone), they are not: both fall in one niche",
            bc[healthy] == bc[injured], f"{healthy} → {bc[healthy]}, {injured} → {bc[injured]}")
    others = [n for n in sn.NICHES if n != healthy]
    res.add("the other planted niches are found as by composition alone, each a niche of its own",
            all(bp[n] == bc[n] for n in others) and len({bp[n] for n in others} | {low, high}) == k + 1,
            "; ".join(f"{n} → {bp[n]}" for n in others))

    # 3. transfer: imaging has no RNA, so the two halves are one composition-equivalent group there
    d_prog = N.NicheRegistry.of(cat).register(d_prog)
    run = integ.run(_spec(ctx, definition=d_prog.ref, programmes=[prog.ref], name="vv-e3p-run"))
    import pathlib
    aw = pd.read_csv(pathlib.Path(run["folder"]) / "niche_windows.csv")
    group = N.group_name(d_prog, sorted([d_prog.names.index(low), d_prog.names.index(high)])) if low else None
    img = aw[aw["modality"] == "if2d"]
    vis_w = aw[aw["modality"] == "visium"]
    in_group = img["niche"].isin([group, low, high])
    grouped_share = float((img.loc[in_group, "niche"] == group).mean()) if in_group.any() else 0.0
    res.add(f"in imaging, the two are merged into one composition-equivalent group, reported as such "
            f"(≥ {lim['nbh12_group']:.0%} of the windows there)",
            grouped_share >= lim["nbh12_group"] and img.loc[img["niche"] == group, "equivalent_group"].all(),
            f"group {group!r}: {grouped_share:.1%} of {int(in_group.sum())} windows")
    others_grouped = img.loc[~in_group & img["niche"].str.contains(" | ", regex=False), "niche"].unique()
    res.add("no other niche is grouped; Visium spots are never grouped",
            len(others_grouped) == 0 and not vis_w["niche"].str.contains(" | ", regex=False).any(),
            f"other groups: {list(others_grouped)}")
    tr_acc, n_tr = pair_accuracy(vis_w)
    res.add(f"in Visium, transfer keeps them apart: balanced accuracy ≥ {lim['nbh12_split']:.0%} over their pure spots",
            tr_acc >= lim["nbh12_split"], f"{tr_acc:.1%} of {n_tr} spots")
    ab = pd.read_csv(pathlib.Path(run["folder"]) / "niches.csv")
    res.add("abundance reports the group as its own row for imaging",
            ((ab["modality"] == "if2d") & (ab["niche"] == group) & (ab["windows"] > 0)).any(),
            f"{int(ab.loc[(ab['modality'] == 'if2d') & (ab['niche'] == group), 'windows'].sum())} windows")
    res.add("the definition records its programmes, their weight and scale",
            d_prog.programmes == [prog.ref] and "programme_adjust" in d_prog.settings and "splits" in d_prog.settings,
            f"{d_prog.ref}: {d_prog.programmes}")
    res.metrics.update({"split": round(acc, 3), "grouped": round(grouped_share, 3), "transfer": round(tr_acc, 3)})
    return res


CHECKS = {"nbh12_programmes": nbh12_programmes}
