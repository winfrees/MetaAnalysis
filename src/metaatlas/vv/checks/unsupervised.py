"""Checks for extension E4, unsupervised analysis: VV-UNS-01 to 06, 08 and 11 on tier S5.

One catalogue holds S5's snRNA-seq datasets (with planted site and dataset batch effects); a
control catalogue holds the same nuclei without them (`trajectories.add(batch=False)`). The
main analysis clusters every nucleus and fits two trajectories between states written as
marker rules (PT: healthy → repaired / failed; endothelium: resting → activated). VV-UNS-08
analyses S5's Visium sections for spatial domains and gradients in a catalogue of their own,
with S5's snRNA-seq as the deconvolution reference whose PT is split into trajectory states.
"""
from __future__ import annotations

import shutil
from pathlib import Path

import numpy as np
import pandas as pd

from ...objects import ObjectStore
from ..synth import trajectories as T
from . import Context, Result

STATES, TRAJECTORIES = T.ANALYSIS_STATES, T.ANALYSIS_TRAJECTORIES


def _catalog(ctx, key, batch=True, technologies=("snrnaseq",), ingest=None, **synth):
    folder = ctx.scratch(f"{key}-truth")
    shutil.copytree(ctx.truth, folder, dirs_exist_ok=True)
    summary = T.add(folder, batch=batch, technologies=technologies, **synth)
    cat = ctx.new_catalog(key)
    shutil.copy(folder / "rrid_cache.tsv", cat.store_dir / "rrid_cache.tsv")    # with S5's antibodies
    rep = cat.import_manifest(folder / "manifest")
    if not rep.ok:
        raise RuntimeError("the manifest with tier S5 does not import: " + "; ".join(map(str, rep.errors))[:500])
    cat.freeze("synthetic-kidney", "r1")
    res = ObjectStore.of(cat).ingest(cat, all_datasets(summary) if ingest is None else summary[ingest]["datasets"])
    if any(r.status == "failed" for r in res):
        raise RuntimeError("S5 datasets failed to ingest: " + "; ".join(r.message for r in res
                                                                       if r.status == "failed")[:500])
    return folder, cat, summary


def all_datasets(summary) -> list[str]:
    return list(summary["datasets"]) + [d for k in ("xenium", "imaging", "visium", "post-xenium-if")
                                        if k in summary for d in summary[k]["datasets"]]


def spec(summary, **kw):
    from ...unsupervised.spec import AnalysisSpec
    d = {"name": kw.pop("name", "vv-s5"), "release": "r1",
         "select": {"cohorts": sorted(T.COHORTS), "modality": ["snrnaseq"], "datasets": summary["datasets"]},
         "features": {"hvg": 500}, "reduce": {"pcs": 30}, "integrate": {"method": "harmony", "batch": ["site"]},
         "cluster": {"resolution": [0.1, 0.2, 0.4]}, "states": STATES, "trajectories": TRAJECTORIES, "seed": 0}
    d.update(kw)
    return AnalysisSpec.model_validate(d)


def setup(ctx: Context):
    """S5 (with batches) and its control (without), each analysed once."""
    if "e4" in ctx.memo:
        return ctx.memo["e4"]
    from ...unsupervised import Analyses
    folder, cat, summary = _catalog(ctx, "e4", technologies=("snrnaseq", "xenium", "imaging", "post-xenium-if"))
    run = Analyses(cat).run(spec(summary))
    truth = truth_cells(folder, summary)
    ctx.memo["e4"] = (folder, cat, summary, run, truth)
    return ctx.memo["e4"]


def control(ctx: Context):
    if "e4c" in ctx.memo:
        return ctx.memo["e4c"]
    from ...unsupervised import Analyses
    folder, cat, summary = _catalog(ctx, "e4c", batch=False)
    run = Analyses(cat).run(spec(summary, integrate={"method": "none", "batch": ["site"]}, trajectories=[]))
    ctx.memo["e4c"] = (folder, cat, summary, run)
    return ctx.memo["e4c"]


def truth_cells(folder, summary, datasets=None) -> pd.DataFrame:
    parts = [pd.read_csv(folder / "truth" / "s5" / f"{d}.cells.csv").assign(dataset=d)
             for d in (summary["datasets"] if datasets is None else datasets)]
    return pd.concat(parts, ignore_index=True)


def tech_spec(summary, tech, name, datasets=None, trajectories=True, **kw):
    """An analysis of S5's Xenium sections (harmonised by panel family; the shared genes) or its
    imaging (markers by target, volume, scaled per site; harmonised by staining run)."""
    from ...unsupervised.spec import AnalysisSpec
    states, trajs = (T.XENIUM_STATES, T.XENIUM_TRAJECTORIES) if tech == "xenium" else \
        (T.IMAGING_STATES, T.IMAGING_TRAJECTORIES)
    d = {"name": name, "release": "r1",
         "select": {"cohorts": sorted(T.COHORTS), "datasets": datasets or summary[tech]["datasets"]},
         "reduce": {"pcs": 30}, "cluster": {"resolution": [0.1, 0.2], "stability": {"seeds": 1, "repeats": 1}},
         "states": states if trajectories else {}, "trajectories": trajs if trajectories else [], "seed": 0}
    if tech == "xenium":
        d.update(features={"hvg": 500}, integrate={"method": "harmony", "batch": ["panel_family"]})
    else:
        d.update(features={"morphology": ["volume_um3"]}, integrate={"method": "harmony", "batch": ["run"]})
    d.update(kw)
    return AnalysisSpec.model_validate(d)


def tech_runs(ctx: Context) -> dict:
    """Per technology (E4.1): Xenium v1 and 5K together (with trajectories), each panel alone,
    imaging with Leiden (with trajectories) and with vtea-core's k-means."""
    if "e4t" in ctx.memo:
        return ctx.memo["e4t"]
    from ...unsupervised import Analyses
    folder, cat, summary, _, _ = setup(ctx)
    a = Analyses(cat)
    x = summary["xenium"]
    fam = {o: [d for d, f in zip(x["datasets"], _families(folder, x["datasets"]), strict=True) if f == o]
           for o in ("xenium-v1", "xenium-prime-5k")}
    runs = {"xenium": a.run(tech_spec(summary, "xenium", "vv-s5-xenium")),
            "xenium-v1": a.run(tech_spec(summary, "xenium", "vv-s5-xenium-v1", fam["xenium-v1"], False,
                                         integrate={"method": "none", "batch": []})),
            "xenium-5k": a.run(tech_spec(summary, "xenium", "vv-s5-xenium-5k", fam["xenium-prime-5k"], False,
                                         integrate={"method": "none", "batch": []})),
            "imaging": a.run(tech_spec(summary, "imaging", "vv-s5-imaging")),
            "imaging-kmeans": a.run(tech_spec(summary, "imaging", "vv-s5-imaging-kmeans", None, False,
                                              features={"markers": T.IMAGING_IDENTITY},
                                              cluster={"method": "kmeans", "n": [7],
                                                       "stability": {"seeds": 1, "repeats": 1}})),
            "imaging-kmeans-all": a.run(tech_spec(summary, "imaging", "vv-s5-imaging-kmeans-all", None, False,
                                                  cluster={"method": "kmeans", "n": [7],
                                                           "stability": {"seeds": 0, "repeats": 0}}))}
    truth = {t: truth_cells(folder, summary, summary[t]["datasets"]) for t in ("xenium", "imaging")}
    ctx.memo["e4t"] = (summary, runs, truth)
    return ctx.memo["e4t"]


def _families(folder, datasets):
    t = pd.read_csv(folder / "truth" / "s5.csv").set_index("dataset")
    return [t.at[d, "family"] for d in datasets]


def cells_of(run) -> pd.DataFrame:
    from pathlib import Path
    return pd.read_parquet(Path(run["folder"]) / "cells.parquet")


def trajectory_of(run, name):
    import json
    from pathlib import Path
    f = Path(run["folder"])
    return pd.read_parquet(f / f"trajectory_{name}.parquet"), json.loads((f / f"trajectory_{name}.json").read_text())


def truth_label(t: pd.DataFrame) -> np.ndarray:
    """The planted populations: the types, with the myofibroblasts and the artefact apart."""
    lab = t["type"].astype(str).to_numpy().copy()
    lab[t["myofibroblast"].to_numpy() == 1] = "Myofibroblast"
    lab[t["artefact"].to_numpy() == 1] = "(artefact)"
    return lab


def _quality(run):
    import json
    from pathlib import Path
    return json.loads((Path(run["folder"]) / "quality.json").read_text())


def _matrix(cat, run):
    """The run's log-normalised counts and variable genes, rebuilt from the catalogue."""
    from pathlib import Path

    from ...unsupervised import Analyses
    from ...unsupervised import methods as M
    a = Analyses(cat)
    spec = a.get(run["ref"])
    X, genes, cells = a._cells(spec, a.datasets(spec))
    emb = np.load(Path(run["folder"]) / "embedding.npz", allow_pickle=False)
    gi = {g: j for j, g in enumerate(genes)}
    hv = np.array([gi[g] for g in emb["genes"]])
    return M.log_cp10k(X), hv, cells, emb, spec


def uns01_exact(ctx: Context) -> Result:
    """VV-UNS-01: reduction, integration and clustering equal direct calls of the reference
    implementations, and a rerun is identical."""
    from pathlib import Path

    import harmonypy
    import igraph as ig
    import leidenalg

    from ...unsupervised import Analyses
    from ...unsupervised import methods as M
    res = Result()
    lim = ctx.limits
    folder, cat, summary, run, truth = setup(ctx)
    L, hv, cells, emb, spec = _matrix(cat, run)
    Z = M.scale(L[:, hv])
    # PCA against NumPy's SVD, signs aside
    Zc = Z - Z.mean(0)
    U, S, _ = np.linalg.svd(Zc, full_matrices=False)
    ref = (U * S)[:, : spec.reduce.pcs]
    P = emb["pca"]
    sign = np.sign((ref * P).sum(0))
    d_pca = float(np.abs(P - ref * sign).max() / np.abs(ref).max())
    res.add("PCA equals NumPy's SVD of the scaled variable genes (signs aside)", d_pca <= lim["uns01_pca"],
            f"largest difference {d_pca:.1e} of the largest score (limit {lim['uns01_pca']:g})")
    # Harmony against harmonypy called directly
    meta = cells[spec.integrate.batch].astype(str).reset_index(drop=True)
    h = harmonypy.run_harmony(P, meta, list(spec.integrate.batch), random_state=spec.seed, verbose=False)
    Hd = np.asarray(h.Z_corr)
    Hd = Hd.T if Hd.shape[0] != len(P) else Hd
    d_h = float(np.abs(emb["integrated"] - Hd).max())
    res.add("Harmony equals harmonypy on the same embedding, keys and seed", d_h <= lim["uns01_harmony"],
            f"largest difference {d_h:.1e} (limit {lim['uns01_harmony']:g}; the R package's fixtures are to come)")
    # Leiden against leidenalg on the same graph
    H = emb["integrated"]
    e = M.graph_edges(M.knn(H, spec.cluster.k))
    g = ig.Graph(n=len(H), edges=e.tolist(), directed=False)
    part = leidenalg.find_partition(g, leidenalg.RBConfigurationVertexPartition,
                                    resolution_parameter=run["chosen_resolution"], seed=spec.seed, n_iterations=-1)
    c = cells_of(run)
    same = M.ari(c["cluster"], part.membership)
    res.add("Leiden equals leidenalg on the same graph, resolution and seed", same == 1.0,
            f"ARI {same:.6f} (the same partition, numbered by size)")
    # a rerun is identical
    run2 = Analyses(cat).run(run["ref"])
    f1, f2 = Path(run["folder"]), Path(run2["folder"])
    c2 = cells_of(run2)
    e2 = np.load(f2 / "embedding.npz")
    t1, _ = trajectory_of(run, "pt")
    t2, _ = trajectory_of(run2, "pt")
    ident = (c.equals(c2) and np.array_equal(emb["integrated"], e2["integrated"])
             and t1.equals(t2) and (f1 / "quality.json").read_text() == (f2 / "quality.json").read_text())
    res.add("the same spec, release and seed give identical results", ident,
            f"cells, clusters, embedding, quality and trajectory {'identical' if ident else 'differ'} "
            f"({run['run_id']} vs {run2['run_id']}, the same version {run2['ref']})")
    res.metrics.update({"pca_diff": d_pca, "harmony_diff": d_h, "leiden_ari": same})
    return res


def uns02_integration(ctx: Context) -> Result:
    """VV-UNS-02: Harmony mixes the planted sites as well as a batch-free control, keeps the
    types apart as well as the control, and a run that merges types is flagged."""
    from ...unsupervised import methods as M
    res = Result()
    lim = ctx.limits
    folder, cat, summary, run, truth = setup(ctx)
    cfolder, _, csummary, crun = control(ctx)
    q, qc = _quality(run), _quality(crun)
    i, ic = q["integration"]["site"], qc["integration"]["site"]
    res.add("site mixing (iLISI) after Harmony reaches the batch-free control's",
            i["ilisi_after"] >= ic["ilisi_before"] - lim["uns02_ilisi"],
            f"iLISI {i['ilisi_before']:.2f} → {i['ilisi_after']:.2f} of {i['levels']}; control "
            f"{ic['ilisi_before']:.2f} (within {lim['uns02_ilisi']})")
    res.add("kBET's rejection rate after Harmony reaches the control's",
            i["kbet_after"] <= ic["kbet_before"] + lim["uns02_kbet"],
            f"{i['kbet_before']:.2f} → {i['kbet_after']:.2f}; control {ic['kbet_before']:.2f} "
            f"(within {lim['uns02_kbet']})")
    res.add("without integration the planted sites are not mixed (the test has power)",
            i["ilisi_before"] < ic["ilisi_before"] - lim["uns02_ilisi"],
            f"iLISI before {i['ilisi_before']:.2f} vs control {ic['ilisi_before']:.2f}")
    # label conservation against the control, on the planted populations
    from pathlib import Path
    tl = cells_of(run).merge(truth, on=["dataset", "row"])
    tlc = cells_of(crun).merge(truth_cells(cfolder, csummary), on=["dataset", "row"])
    emb = np.load(Path(run["folder"]) / "embedding.npz")
    embc = np.load(Path(crun["folder"]) / "embedding.npz")
    lab, labc = truth_label(tl), truth_label(tlc)
    k = 30
    a = M.label_conservation(emb["pca"], emb["integrated"], lab, k)
    b = M.label_conservation(embc["pca"], embc["pca"], labc, k)
    for name in ("clisi", "silhouette"):
        d = abs(a[f"{name}_after"] - b[f"{name}_before"])
        res.add(f"{name} of the planted populations within {lim['uns02_labels']} of the control's",
                d <= lim["uns02_labels"], f"{a[f'{name}_after']:.3f} vs control {b[f'{name}_before']:.3f}")
    res.add("the run is not flagged as over-corrected", not q.get("over_corrected", True),
            f"labels before/after {q.get('labels')}")
    # over-correction: a linear correction (each batch centred) by a key that follows the types
    # (PT in one 'batch', endothelium in the other) moves the two onto each other; the flag must
    # show it. (Harmony itself does not merge types even then: its clusters keep them apart.)
    pick = np.isin(lab, ["PT", "Endothelial"])
    Pp = emb["pca"][pick]
    key = lab[pick] == "PT"
    Hbad = Pp.copy()
    for v in (True, False):
        Hbad[key == v] -= Pp[key == v].mean(0)
    bad = M.label_conservation(Pp, Hbad, lab[pick], k)
    good = M.label_conservation(Pp, emb["integrated"][pick], lab[pick], k)
    res.add("a run that merges two planted types is flagged as over-corrected, and the real run is not",
            bad["over_corrected"] and not good["over_corrected"],
            f"each batch centred, by a key confounded with PT vs endothelium: silhouette "
            f"{bad['silhouette_before']:.2f} → {bad['silhouette_after']:.2f}, cLISI {bad['clisi_before']:.2f} → "
            f"{bad['clisi_after']:.2f}; Harmony by site: silhouette {good['silhouette_after']:.2f}")
    res.metrics.update({"ilisi": i, "ilisi_control": ic, "labels": a, "labels_control": b, "over_corrected": bad})
    return res


def uns03_clusters(ctx: Context) -> Result:
    """VV-UNS-03: the chosen clusters recover the planted populations (snRNA-seq)."""
    from ...unsupervised import methods as M
    res = Result()
    lim = ctx.limits
    folder, cat, summary, run, truth = setup(ctx)
    c = cells_of(run).merge(truth, on=["dataset", "row"])
    lab = truth_label(c)
    a = M.ari(c["cluster"], lab)
    res.add(f"ARI of the chosen clusters against the planted types ≥ {lim['uns03_ari']}", a >= lim["uns03_ari"],
            f"{a:.3f} at resolution {run['chosen_resolution']:g}, {run['clusters']} clusters, {len(c)} nuclei")
    tab = pd.crosstab(c["cluster"], lab)
    purity = float((tab.max(axis=1) / tab.sum(axis=1)).min())
    res.add("every cluster is mostly one planted population", purity >= lim["uns03_purity"],
            f"least pure cluster {purity:.1%}")
    res.add("the planted sub-type the hierarchy lacks (myofibroblasts) is its own cluster",
            float(tab["Myofibroblast"].max() / tab["Myofibroblast"].sum()) >= lim["uns03_purity"]
            and float(tab["Myofibroblast"].max() / tab.loc[tab["Myofibroblast"].idxmax()].sum()) >= lim["uns03_purity"],
            f"largest cluster share {tab['Myofibroblast'].max() / tab['Myofibroblast'].sum():.1%}")
    res.tables["uns03_clusters"] = tab.reset_index()
    res.metrics.update({"ari": a, "purity": purity})
    # the other technologies (E4.1)
    from ...unsupervised import methods as M
    summary, runs, ttruth = tech_runs(ctx)
    rows = []
    for key, tech, limit, what in (
            ("xenium-5k", "xenium", "uns03_ari", "Xenium 5K panel"),
            ("xenium-v1", "xenium", "uns03_ari_sparse", "Xenium v1 panel"),
            ("xenium", "xenium", "uns03_ari_sparse", "Xenium v1 and 5K together (shared genes, Harmony on panel family)"),
            ("imaging", "imaging", "uns03_ari_sparse", "3D cytometry, Leiden (markers matched by HGNC target, volume)"),
            ("imaging-kmeans", "imaging", "uns03_ari_sparse",
             "3D cytometry, k-means from vtea-core (k = 7) on the identity markers")):
        r = runs[key]
        cc = cells_of(r).merge(ttruth[tech], on=["dataset", "row"])
        ar = M.ari(cc["cluster"], truth_label(cc))
        res.add(f"{what}: ARI ≥ {lim[limit]}", ar >= lim[limit],
                f"{ar:.3f}, {r['clusters']} clusters, {len(cc)} cells")
        rows.append({"analysis": key, "space": r["space"], "cells": len(cc), "genes": r["genes"],
                     "clusters": r["clusters"], "ari": ar, "excluded": "; ".join(e["feature"] for e in
                                                                                 r["features_excluded"])})
    r = runs["imaging-kmeans-all"]
    cc = cells_of(r).merge(ttruth["imaging"], on=["dataset", "row"])
    ar_all = M.ari(cc["cluster"], truth_label(cc))
    res.notes.append(f"k-means (k = 7) on every imaging feature reaches ARI {ar_all:.2f}: PT spreads along its "
                     "programmes and k-means splits it while merging small types. Centroid methods suit the "
                     "identity markers; Leiden suits the full space.")
    res.metrics["imaging_kmeans_all_ari"] = ar_all
    ex = runs["imaging"]["features_excluded"]
    only = summary["imaging"]["only_at"]
    res.add("a marker on some panels only is left out and listed, not imputed",
            sorted(e["feature"] for e in ex) == sorted(only), f"excluded {[e['feature'] for e in ex]}; "
            f"planted {only}")
    res.tables["uns03_technologies"] = pd.DataFrame(rows)
    res.metrics["technologies"] = rows
    return res


def uns04_flags(ctx: Context) -> Result:
    """VV-UNS-04: the planted artefact is flagged as one donor's cluster; stability is reported and
    the stable resolutions reach ARI ≥ 0.9 across seeds."""
    res = Result()
    lim = ctx.limits
    folder, cat, summary, run, truth = setup(ctx)
    q = _quality(run)
    c = cells_of(run).merge(truth, on=["dataset", "row"])
    art = c["artefact"] == 1
    acl = int(c.loc[art, "cluster"].mode()[0])
    share = float((c.loc[art, "cluster"] == acl).mean())
    flagged = {(f["cluster"], f["key"]) for f in q["flags"]}
    res.add("the planted artefact is (nearly all) one cluster", share >= lim["uns04_artefact"],
            f"{share:.1%} of its {int(art.sum())} nuclei in cluster {acl}")
    res.add("that cluster is flagged as dominated by one donor", (acl, "donor") in flagged,
            f"flags {sorted(flagged)}")
    others = {cl for cl, k in flagged if k == "donor"} - {acl}
    res.add("no planted type is flagged", not others, f"other flagged clusters: {sorted(others) or 'none'}")
    stable = [r for r in q["resolutions"] if r["resolution"] == q["chosen"]][0]
    res.add(f"the chosen resolution is stable across seeds (ARI ≥ {lim['uns04_seeds']}) and with donors left out",
            stable["ari_seeds"] >= lim["uns04_seeds"] and stable["ari_leave_donors_out"] >= lim["uns04_seeds"],
            f"seeds {stable['ari_seeds']:.3f}, donors left out {stable['ari_leave_donors_out']:.3f}")
    res.add("stability is reported for every resolution",
            all(r["ari_seeds"] is not None and r["ari_leave_donors_out"] is not None for r in q["resolutions"]),
            "; ".join(f"{r['resolution']:g}: k={r['clusters']}, seeds {r['ari_seeds']:.3f}, "
                      f"donors {r['ari_leave_donors_out']:.3f}" for r in q["resolutions"]))
    res.metrics.update({"resolutions": q["resolutions"], "artefact_share": share})
    return res


def uns05_trajectories(ctx: Context) -> Result:
    """VV-UNS-05: pseudotime and branches between marker-rule states recover the planted lineages."""
    from scipy.stats import spearmanr
    res = Result()
    lim = ctx.limits
    folder, cat, summary, run, truth = setup(ctx)
    t, info = trajectory_of(run, "pt")
    m = t.merge(truth, on=["dataset", "row"])
    ok = m["s"].notna() & m["pseudotime"].notna()
    given = float(ok.sum() / m["s"].notna().sum())
    res.add(f"PT nuclei given a pseudotime ≥ {lim['uns05_given']:.0%}", given >= lim["uns05_given"],
            f"{given:.2%} of {int(m['s'].notna().sum())}; {info['cells_without_pseudotime']} nuclei in scope without, side-branch clusters {info['side_branches']}")
    rho = float(spearmanr(m.loc[ok, "pseudotime"], m.loc[ok, "s"]).statistic)
    res.add(f"PT (branching, Slingshot): Spearman with the true position ≥ {lim['uns05_rho']}",
            rho >= lim["uns05_rho"], f"{rho:.3f} over {int(ok.sum())} nuclei, {info['lineages']} lineages")
    lin = info["lineage_of_end"]
    res.add("each declared end has its own lineage",
            None not in lin.values() and len(set(lin.values())) == len(lin), f"{lin}")
    past = ok & (m["s"] > T.BRANCH + lim["uns05_margin"]) & (m["branch"] >= 0)
    want = np.where(m.loc[past, "branch"] == 1, lin.get("PT failed"), lin.get("PT repaired"))
    acc = float((m.loc[past, "lineage"].to_numpy() == want).mean())
    res.add(f"branch assignment past the branch point ≥ {lim['uns05_branch']:.0%} correct", acc >= lim["uns05_branch"],
            f"{acc:.1%} of {int(past.sum())} nuclei with s > {T.BRANCH + lim['uns05_margin']:g}")
    te, ie = trajectory_of(run, "ec")
    me = te.merge(truth, on=["dataset", "row"])
    ok = me["a"].notna()
    rho_e = float(spearmanr(me.loc[ok, "pseudotime"], me.loc[ok, "a"]).statistic)
    res.add(f"endothelium (linear, diffusion pseudotime): Spearman ≥ {lim['uns05_rho']}", rho_e >= lim["uns05_rho"],
            f"{rho_e:.3f} over {int(ok.sum())} nuclei")
    res.notes.append("Trajectories run in diffusion-map space of their scope (its own variable genes, PCA and "
                     "Harmony). States are marker rules within the PT and endothelial labels. R Slingshot "
                     "fixtures (verification) are to come.")
    res.metrics.update({"pt_rho": rho, "pt_branch": acc, "ec_rho": rho_e})
    # the other technologies (E4.1): Xenium and imaging, each against its own limit
    summary, runs, ttruth = tech_runs(ctx)
    rows = []
    for tech, limit in (("xenium", "uns05_rho_sparse"), ("imaging", "uns05_rho_imaging")):
        r = runs[tech]
        t, info = trajectory_of(r, "pt")
        m = t.merge(ttruth[tech], on=["dataset", "row"])
        ok = m["s"].notna() & m["pseudotime"].notna()
        rp = float(spearmanr(m.loc[ok, "pseudotime"], m.loc[ok, "s"]).statistic)
        lin = info["lineage_of_end"]
        past = ok & (m["s"] > T.BRANCH + lim["uns05_margin"]) & (m["branch"] >= 0)
        want = np.where(m.loc[past, "branch"] == 1, lin.get("PT failed"), lin.get("PT repaired"))
        ba = float((m.loc[past, "lineage"].to_numpy() == want).mean())
        te, _ = trajectory_of(r, "ec")
        me = te.merge(ttruth[tech], on=["dataset", "row"])
        oke = me["a"].notna()
        re_ = float(spearmanr(me.loc[oke, "pseudotime"], me.loc[oke, "a"]).statistic)
        name = "Xenium (v1 and 5K)" if tech == "xenium" else "3D cytometry"
        res.add(f"{name}, PT: Spearman ≥ {lim[limit]}", rp >= lim[limit],
                f"{rp:.3f} over {int(ok.sum())} cells, {info['lineages']} lineages")
        res.add(f"{name}, PT: branch assignment ≥ {lim['uns05_branch']:.0%} correct", ba >= lim["uns05_branch"],
                f"{ba:.1%} of {int(past.sum())} cells")
        res.add(f"{name}, endothelium: Spearman ≥ {lim[limit]}", re_ >= lim[limit], f"{re_:.3f}")
        rows.append({"technology": tech, "pt_rho": rp, "pt_branch": ba, "ec_rho": re_, "lineages": info["lineages"],
                     "pt_cells_without_pseudotime": int((~m["pseudotime"].notna()).sum())})
    res.notes.append("Xenium and imaging trajectories are fitted on their programmes' genes or markers "
                     "(`trajectories[].features`): Xenium's counts are about ten times sparser than the "
                     "nuclei's, and most imaging markers do not vary within a type. Their limit is 0.8 "
                     "(the plan's draft for imaging; Xenium reached it, not the RNA limit).")
    res.tables["uns05_technologies"] = pd.DataFrame(rows)
    res.metrics["technologies"] = rows
    return res


def _experiment(ctx, cat, summary, run):
    from ...experiments.run import Experiments
    from ...experiments.spec import ExperimentSpec
    if "e4-exp" not in ctx.memo:
        a = {"analysis": run["ref"], "run": run["run_id"]}
        spec = ExperimentSpec(
            name="vv-uns06", release="r1", source={"objects": "ingested"},
            select={"cohorts": sorted(T.COHORTS), "datasets": summary["datasets"]},
            design={"outcomes": [{"progression": {**a, "trajectory": "pt"}},
                                 {"progression": {**a, "trajectory": "ec"}},
                                 {"clusters": a},
                                 {"along_pseudotime": {**a, "trajectory": "pt", "lineage": "PT repaired"}}],
                    "contrasts": [["AKI", "REF"], ["CKD", "REF"]]}, seed=0)
        ex = Experiments(cat)
        ctx.memo["e4-exp"] = ex.run(ex.plan(spec))
    return ctx.memo["e4-exp"]


def uns06_cohorts(ctx: Context) -> Result:
    """VV-UNS-06: cohorts compared along trajectories with the donor as the unit: the per-donor
    progression follows the planted donor positions, the planted shifts are detected, tests on
    donor summaries hold their level under permuted cohorts, and a test pooling cells does not."""
    from pathlib import Path

    from scipy.stats import mannwhitneyu, spearmanr

    from ...stats import linear
    res = Result()
    lim = ctx.limits
    folder, cat, summary, run, truth = setup(ctx)
    rec = _experiment(ctx, cat, summary, run)
    f = Path(rec["folder"])
    donors = pd.read_csv(folder / "truth" / "s5_donors.csv")
    units = pd.read_csv(f / "datasets.csv")
    unit_of = dict(zip(units["id"], units["unit"].astype(str), strict=False))
    donors["unit"] = donors["dataset"].map(unit_of)
    pg = pd.read_csv(f / "base" / "progression.csv")
    pg["unit"] = pg["unit"].astype(str)
    # 1. the per-donor summaries follow the planted donor positions
    rows = []
    for o, measure, col in ((0, "mean pseudotime", "mean_s"), (0, "share PT failed", "failed"),
                            (1, "mean pseudotime", "mean_a")):
        y = pg[(pg["outcome"] == o) & (pg["measure"] == measure)].merge(donors, on="unit")
        rho = float(spearmanr(y["value"], y[col]).statistic)
        rows.append({"outcome": o, "measure": measure, "truth": col, "donors": len(y), "rho": rho})
    tab = pd.DataFrame(rows)
    res.tables["uns06_donor_truth"] = tab
    worst = tab.loc[tab["measure"] == "mean pseudotime", "rho"].min()
    res.add(f"per-donor mean pseudotime follows the planted donor positions (Spearman ≥ {lim['uns06_donor_rho']})",
            worst >= lim["uns06_donor_rho"], "; ".join(f"{r.measure} ({r.truth}): {r.rho:.3f} over {r.donors}"
                                                       for r in tab.itertuples()))
    fr = float(tab.loc[tab["measure"] == "share PT failed", "rho"].iloc[0])
    res.add(f"the per-donor share of failed repair follows the planted share (Spearman ≥ {lim['uns06_share_rho']})",
            fr >= lim["uns06_share_rho"], f"{fr:.3f}")
    # 2. the planted shifts are detected
    r = pd.read_csv(f / "stats" / "results.csv")
    r = r[r["kind"] == "progression"]
    hit = r[(r["contrast"] == "AKI vs REF") & (r["outcome"] == 0) & r["feature"].str.startswith("mean pseudotime")]
    hit_e = r[(r["contrast"] == "AKI vs REF") & (r["outcome"] == 1) & r["feature"].str.startswith("mean pseudotime")]
    ok = len(hit) == 1 and len(hit_e) == 1 and hit["p"].iloc[0] < 0.05 and hit_e["p"].iloc[0] < 0.05 \
        and hit["estimate"].iloc[0] > 0 and hit_e["estimate"].iloc[0] > 0
    res.add("the planted AKI shift along both lineages is detected (AKI vs REF, p < 0.05, positive)", ok,
            f"PT: {hit[['estimate', 'p']].to_dict('records')}; EC: {hit_e[['estimate', 'p']].to_dict('records')}")
    fail = r[(r["contrast"] == "CKD vs REF") & (r["outcome"] == 0) & r["feature"].str.startswith("share PT failed")]
    res.add("the planted CKD excess of failed repair is detected (p < 0.05, positive)",
            len(fail) == 1 and fail["p"].iloc[0] < 0.05 and fail["estimate"].iloc[0] > 0,
            f"{fail[['estimate', 'p']].to_dict('records')}")
    # 3. calibration: cohorts permuted among donors; the donor-level test vs a test pooling cells
    cells = pd.read_csv(f / "base" / "progression_cells.csv")
    cells = cells[cells["outcome"] == 0].assign(unit=lambda d: d["unit"].astype(str))
    y = pg[(pg["outcome"] == 0) & (pg["measure"] == "mean pseudotime")].set_index("unit")["value"]
    ref_aki = donors[donors["cohort"].isin(["REF", "AKI"])]
    ids = ref_aki["unit"].to_numpy()
    n_a = int((ref_aki["cohort"] == "AKI").sum())
    rng = np.random.default_rng(ctx.spec.seed)
    reps = lim["uns06_reps"]
    rej_d = rej_c = 0
    by_unit = {u: g["pseudotime"].to_numpy() for u, g in cells.groupby("unit")}
    for _ in range(reps):
        lab = np.zeros(len(ids), bool)
        lab[rng.choice(len(ids), n_a, replace=False)] = True
        X = np.column_stack([np.ones(len(ids)), lab.astype(float)])
        fit = linear.ols(y.reindex(ids).to_numpy(), X)
        rej_d += fit.contrast(np.array([0.0, 1.0]))["p"][0] < 0.05
        a = np.concatenate([by_unit[u] for u in ids[lab]])
        b = np.concatenate([by_unit[u] for u in ids[~lab]])
        rej_c += mannwhitneyu(a, b).pvalue < 0.05
    lo, hi = lim["uns06_band"]
    res.add(f"under permuted cohorts the donor-level test holds its level ({lo:.1%}–{hi:.1%})",
            lo <= rej_d / reps <= hi, f"{rej_d / reps:.1%} of {reps} permutations rejected at 5 %")
    res.add("a test pooling cells is shown to be anticonservative (as VV-STAT-02)",
            rej_c / reps >= lim["uns06_pooled"],
            f"{rej_c / reps:.1%} rejected (cells as if independent; {sum(len(by_unit[u]) for u in ids)} cells, {len(ids)} donors)")
    # 4. clusters: counts are the run's cells per donor and cluster; the run is recorded
    cl = pd.read_csv(f / "base" / "clusters.csv")
    c = cells_of(run)
    c["unit"] = c["dataset"].map(unit_of)
    want = c.groupby(["unit", "cluster"]).size()
    got = cl.assign(cluster=cl["cell_type"].str.replace("cluster ", "").astype(int),
                    unit=cl["unit"].astype(str)).set_index(["unit", "cluster"])["count"]
    same = bool((got.reindex(want.index).fillna(-1) == want).all() and got.sum() == want.sum())
    res.add("cluster counts per donor equal an independent count of the run's cells, and the run is recorded",
            same and rec["variants"]["base"].get("analysis_runs", {}).get("2", "").endswith(run["run_id"]),
            f"{int(want.sum())} cells; analysis runs {rec['variants']['base'].get('analysis_runs')}")
    # 5. along pseudotime: the planted cohort × pseudotime gene is found; the other genes are not
    gene = T.INTERACTION["gene"]
    ap = pd.read_csv(f / "stats" / "results.csv")
    ap = ap[(ap["kind"] == "along_pseudotime") & ap["p"].notna()]
    hit = ap[(ap["gene"] == gene) & (ap["contrast"] == f"{T.INTERACTION['cohort']} vs REF")]
    res.add(f"along pseudotime: the planted {gene} × AKI interaction is found (q < 0.05, rising)",
            len(hit) == 1 and hit["q"].iloc[0] < 0.05 and hit["estimate"].iloc[0] > 0,
            f"{hit[['estimate', 'p', 'q', 'n_units']].to_dict('records')}")
    null = ap[~((ap["gene"] == gene) & (ap["contrast"] == f"{T.INTERACTION['cohort']} vs REF"))]
    fp = float((null["p"] < 0.05).mean())
    fq = int((null["q"] < 0.05).sum())
    res.add(f"along pseudotime: genes without an interaction are rarely significant (≤ {lim['uns06_along_fp']:.0%} "
            "at p < 0.05)", fp <= lim["uns06_along_fp"],
            f"{fp:.1%} of {len(null)} gene × contrast tests at p < 0.05; {fq} at q < 0.05")
    # permutation calibration of the slope test, all genes but the planted one at once
    from ...experiments.aggregate import pseudotime_slopes
    at = pd.read_csv(f / "base" / "along_pseudotime.csv")
    at = at[at["outcome"] == 3].assign(unit=lambda d: d["unit"].astype(str))
    sl = pseudotime_slopes(at, 10, 3)
    S = sl[sl["gene"] != gene].pivot(index="unit", columns="gene", values="slope").reindex(ids)
    S = S.dropna(axis=0, how="all").dropna(axis=1)            # units with a slope; genes with one in each
    kept = S.index.to_numpy()
    n_k = int(donors.set_index("unit").loc[kept, "cohort"].eq("AKI").sum())
    rej = 0.0
    for _ in range(lim["uns06_reps"]):
        lab = np.zeros(len(kept), bool)
        lab[rng.choice(len(kept), n_k, replace=False)] = True
        X = np.column_stack([np.ones(len(kept)), lab.astype(float)])
        rej += float((linear.ols(S.to_numpy(), X).contrast(np.array([0.0, 1.0]))["p"] < 0.05).mean())
    rate = rej / lim["uns06_reps"]
    res.add(f"along pseudotime: under permuted cohorts the slope test holds its level ({lo:.1%}–{hi:.1%})",
            lo <= rate <= hi, f"{rate:.1%} over {S.shape[1]} genes × {lim['uns06_reps']} permutations of {len(kept)} donors")
    res.metrics.update({"donor_rho": rows, "null_donor": rej_d / reps, "null_cells": rej_c / reps,
                        "along_fp": fp, "along_null": rate})
    return res


def uns11_views(ctx: Context) -> Result:
    """VV-UNS-11: the Analyses views (E4.12) through their web path, on the S5 run."""
    import inspect
    from pathlib import Path

    from ...expression import ExpressionStore
    from ...gui import plotspec
    from ...gui.viewmodels import AnalysesVM
    from ...service import ENDPOINTS, ServiceError, contract
    from ...service.local import LocalService
    res = Result()
    folder, cat, summary, run, truth = setup(ctx)
    svc = LocalService(cat)
    name, rid = run["analysis"], run["run_id"]
    eps = ("analyses", "analysis_run", "analysis_embedding", "analysis_trajectory")
    src = inspect.getsource(contract._analysis_cases)
    ok = all(e in ENDPOINTS and f'("{e}"' in src for e in eps)
    res.add("the endpoints are declared and have contract cases (in-process against REST, run by VV-GUI-04)", ok,
            ", ".join(ENDPOINTS[e].path for e in eps if e in ENDPOINTS), "declared, with cases")
    f = Path(run["folder"])
    cells = pd.read_parquet(f / "cells.parquet")
    emb = np.load(f / "embedding.npz")
    s = svc.analysis_run(name, rid)
    e = svc.analysis_embedding(name, rid, color="cluster", max_points=10 ** 7)
    xy = np.array([[r["x"], r["y"]] for r in e["rows"]])
    same_xy = e["mode"] == "points" and np.array_equal(xy, emb["integrated"][:, :2])
    same_c = [r["value"] for r in e["rows"]] == cells["cluster"].astype(str).tolist()
    # a gene: log1p CP10k from the expression store, computed here independently
    es = ExpressionStore.of(cat)
    g = svc.analysis_embedding(name, rid, color="gene:LRP2", max_points=10 ** 7)
    want = []
    for d, part in cells.groupby("dataset", sort=False):
        m = es.matrix(d).tocsr()
        feats = es.features(d)
        is_gene = (feats["type"] == "Gene Expression").to_numpy()
        lib = np.asarray(m[:, np.flatnonzero(is_gene)].sum(1)).ravel()
        x = np.asarray(m[:, int(np.flatnonzero(feats["name"].to_numpy() == "LRP2")[0])].todense()).ravel()
        want.append(pd.Series(np.log1p(x[part["row"]] / lib[part["row"]] * 1e4), index=part.index))
    want = pd.concat(want).sort_index().to_numpy()
    d_gene = float(np.abs(np.array([r["value"] for r in g["rows"]]) - want).max())
    t, _ = trajectory_of(run, "pt")
    tr = svc.analysis_trajectory(name, rid, "pt", gene="SPP1", bins=8)
    got = {r["donor"]: r["pseudotime"] for r in tr["donors"]}
    ind = t.dropna(subset=["pseudotime"]).groupby("donor")["pseudotime"].mean()
    d_prog = max(abs(got[k] - v) for k, v in ind.items()) if set(got) == set(ind.index) else np.inf
    per = pd.DataFrame(tr["along"])
    line = pd.DataFrame(tr["cohorts"]).set_index(["cohort", "bin"])["value"]
    d_line = float((per.groupby(["cohort", "bin"])["value"].mean() - line).abs().max())
    res.add("the views show the run unchanged: embedding positions and clusters, a gene's log1p CP10k, each donor's "
            "mean pseudotime, cohort lines as the mean of their donors",
            same_xy and same_c and d_gene < 1e-9 and d_prog < 1e-12 and d_line < 1e-12,
            f"positions {'identical' if same_xy else 'differ'}, clusters {'identical' if same_c else 'differ'}; "
            f"gene {d_gene:.1e}; progression {d_prog:.1e}; lines {d_line:.1e}", "identical")
    specs = [*s["specs"].values(), e["spec"], g["spec"], *tr["specs"].values(),
             svc.analysis_embedding(name, rid, color="pseudotime:ec", space="pca", max_points=200, bins=30)["spec"],
             svc.analysis_embedding(name, rid, color="state:PT failed", max_points=200, bins=30)["spec"]]
    probs = [p for x in specs for p in plotspec.problems(x)]
    res.add("every view is a valid plot specification (stability, markers, embeddings, progression, gene along "
            "pseudotime)", not probs, "; ".join(probs[:3]) or f"{len(specs)} valid", "no problems")
    sel = {k: (x.get("usermeta") or {}).get("select", {}).get("field") for k, x in
           {**s["specs"], **tr["specs"]}.items()}
    v = AnalysesVM(svc)
    v.load()
    v.open(name, rid)
    v.color(f"cluster@{s['quality']['resolutions'][-1]['resolution']:g}")
    v.lineage("ec", gene="SELE")
    vm_ok = v.error is None and v.embedding and v.trajectory and v.trajectory["gene"] == "SELE"
    res.add("drill-down: a resolution recolours the embedding by its clusters, a cluster selects its markers, a donor "
            "point selects the donor", sel == {"stability": "resolution", "markers": "cluster", "progression": "donor",
                                               "along": "donor"} and bool(vm_ok),
            f"select {sel}; view-model {'works' if vm_ok else v.error}", "all")
    errs = []
    for fn, kw, status in ((svc.analysis_run, {"name": name, "run": "nope"}, 404),
                           (svc.analysis_embedding, {"name": name, "run": rid, "color": "nope"}, 404),
                           (svc.analysis_embedding, {"name": name, "run": rid, "space": "umap"}, 400),
                           (svc.analysis_trajectory, {"name": name, "run": rid, "trajectory": "pt", "bins": 1}, 400),
                           (svc.analysis_trajectory, {"name": name, "run": rid, "trajectory": "pt",
                                                      "gene": "NOT-A-GENE"}, 404)):
        try:
            fn(**kw)
            errs.append(f"{fn.__name__} {kw}: no error")
        except ServiceError as err:
            if err.status != status:
                errs.append(f"{fn.__name__}: {err.status}")
    res.add("bad requests are refused with their status", not errs, "; ".join(errs) or "404, 400", "as declared")
    note = (Path(__file__).resolve().parents[2] / "gui" / "web" / "analyses.md").read_text(encoding="utf-8")
    listed = all(f"`{ENDPOINTS[x].path}`" in note for x in eps)
    res.add("the web-readiness note lists the endpoints", listed, "listed" if listed else "absent", "listed")
    return res


def domain_spec(summary, name="vv-s5-visium", **kw):
    """S5's Visium sections: log CP10k without z-scores (spots' compositions show in their
    well-expressed genes), no integration (one panel), and four domains."""
    from ...unsupervised.spec import AnalysisSpec
    d = {"name": name, "release": "r1", "select": {"cohorts": sorted(T.COHORTS), "datasets": summary["visium"]["datasets"]},
         "features": {"hvg": 500}, "reduce": {"pcs": 20, "scale": False}, "integrate": {"method": "none", "batch": []},
         "cluster": {"resolution": [0.3], "stability": {"seeds": 0, "repeats": 0}},
         "domains": {"n": len(T.VISIUM_DOMAINS)}, "seed": 0}
    d.update(kw)
    return AnalysisSpec.model_validate(d)


def visium(ctx: Context):
    """S5 with its Visium sections (E4.7), analysed once with domains."""
    if "e4v" in ctx.memo:
        return ctx.memo["e4v"]
    from ...unsupervised import Analyses
    folder, cat, summary = _catalog(ctx, "e4v", technologies=("snrnaseq", "visium"))
    run = Analyses(cat).run(domain_spec(summary))
    ctx.memo["e4v"] = (folder, cat, summary, run)
    return ctx.memo["e4v"]


STATE_BINS, STATE_BRANCH = 4, 0.5


def state_reference(cat, summary, analysis="vv-s5", bins=STATE_BINS):
    """A reference of S5's snRNA-seq with PT split by the analysis' PT trajectory (E4.7b)."""
    from ...references import ReferenceRegistry, ReferenceSpec
    from ..synth.omics import HIERARCHY, MAPPINGS
    have = {(m["source"], m["label"]) for m in MAPPINGS}
    maps = list(MAPPINGS) + [{"source": "anndata:cell_type", "label": x, "to": x} for x in T.TYPES
                             if ("anndata:cell_type", x) not in have]
    spec = ReferenceSpec(name="vv-s5-states", release="r1", select={"modality": ["snrnaseq"],
                                                                    "datasets": summary["datasets"]},
                         hierarchy={"nodes": HIERARCHY, "mappings": maps},
                         states={"analysis": analysis, "trajectory": "pt", "type": "PT", "bins": bins,
                                 "branch": STATE_BRANCH})
    return ReferenceRegistry.of(cat).build(cat, spec)


def visium_states(ctx: Context):
    """The snRNA-seq analysis (with the PT trajectory), the reference with its states, and every
    Visium section deconvolved against it with the built-in nnls through the engine."""
    if "e4vs" in ctx.memo:
        return ctx.memo["e4vs"]
    from ...engine import Engine
    from ...pipelines.spec import PipelineSpec
    from ...unsupervised import Analyses
    folder, cat, summary, run = visium(ctx)
    rna = Analyses(cat).run(spec(summary))
    rec = state_reference(cat, summary)
    ps = PipelineSpec.model_validate({"metaatlas_pipeline_version": 1, "name": "vv-s5-states", "version": 1,
                                      "adapter": "deconvolution", "requires": {"modality": ["visium"]},
                                      "steps": [{"method": "nnls", "reference": rec["ref"]}]})
    cat.register_pipeline(ps)
    eng = Engine(cat)
    out = eng.run(eng.plan(ps.ref))
    ctx.memo["e4vs"] = (rna, rec, out)
    return ctx.memo["e4vs"]


def _expected_calibration(p_max, correct, bins=10) -> float:
    p_max, correct = np.asarray(p_max, float), np.asarray(correct, float)
    edges = np.linspace(0, 1, bins + 1)
    k = np.clip(np.digitize(p_max, edges[1:-1]), 0, bins - 1)
    return float(sum(abs(p_max[k == b].mean() - correct[k == b].mean()) * (k == b).sum()
                     for b in range(bins) if (k == b).any()) / len(p_max))


def uns08_domains(ctx: Context) -> Result:
    """VV-UNS-08 (domains, E4.7): spatial domains recover the planted regions of S5's Visium
    sections, their probabilities are calibrated, smoothing helps the noisy spots, and the donor
    proportions follow the planted ones and reach the cohort comparison."""
    from pathlib import Path

    from ...experiments.run import Experiments
    from ...experiments.spec import ExperimentSpec
    from ...unsupervised import domains as D
    from ...unsupervised import methods as M
    res = Result()
    lim = ctx.limits
    folder, cat, summary, run = visium(ctx)
    f = Path(run["folder"])
    ost = ObjectStore.of(cat)
    tr = pd.concat([pd.read_csv(folder / "truth" / "s5" / f"{d}.spots.csv").assign(dataset=d)
                    for d in summary["visium"]["datasets"]], ignore_index=True)
    bc = pd.concat([ost.read(d)[["spots: barcode"]].rename(columns={"spots: barcode": "barcode"})
                    .assign(dataset=d, row=lambda x: np.arange(len(x))) for d in summary["visium"]["datasets"]])
    dom = pd.read_parquet(f / "domains.parquet")
    t = (dom.merge(bc, on=["dataset", "row"]).merge(tr.drop(columns=["x_um", "y_um"]).rename(columns={"domain": "truth"}),
                                                    on=["dataset", "barcode"]))
    names = list(T.VISIUM_DOMAINS)
    codes = pd.Categorical(t["truth"], categories=names).codes
    a = M.ari(t["domain"], codes)
    mp = pd.crosstab(t["domain"], t["truth"]).idxmax(axis=1)
    found = sorted(set(mp.values)) == sorted(names)
    correct = (t["domain"].map(mp) == t["truth"]).to_numpy()
    res.add(f"the most likely domain recovers the planted regions (ARI ≥ {lim['uns08_ari']}), each region its own "
            "domain", a >= lim["uns08_ari"] and found,
            f"ARI {a:.3f}; {correct.mean():.1%} of {len(t)} spots right; domains → {mp.to_dict()}")
    # the same model on the same embedding: smoothing off, and started from the truth (the oracle)
    cells = pd.read_parquet(f / "cells.parquet")
    H = np.load(f / "embedding.npz")["integrated"]
    dm = domain_spec(summary).domains
    tot = cells["total_counts"].to_numpy(float)
    Y = D.regress_depth(H[:, : dm.dims], tot)
    depth = tot / np.median(tot)
    W = D.section_weights(dom[["x_um", "y_um"]].to_numpy(), dom["dataset"].to_numpy(), dm.radius_um)
    key = cells[["dataset", "row"]].merge(t[["dataset", "row", "truth", "noisy"]], on=["dataset", "row"], how="left")
    kc = pd.Categorical(key["truth"], categories=names).codes
    noisy = key["noisy"].to_numpy() == 1
    oracle = D.fit(Y, W, dm.n, dm.smoothing, 0, dm.iterations, depth=depth, init=kc)
    ao = M.ari(oracle["q"].argmax(1), kc)
    res.add(f"the fit reaches the model's optimum near the truth (ARI within {lim['uns08_oracle']} of the fit "
            "started from the planted regions)", a >= ao - lim["uns08_oracle"], f"{a:.3f} against {ao:.3f}")
    plain = D.fit(Y, W, dm.n, 0.0, 0, dm.iterations, depth=depth)
    none = D.fit(Y, None, dm.n, 0.0, 0, dm.iterations, depth=depth)
    same = bool(np.allclose(plain["q"], none["q"], atol=1e-12))
    smooth = dom.set_index(["dataset", "row"]).loc[list(zip(cells["dataset"], cells["row"], strict=True)), "domain"]
    an_s = M.ari(smooth.to_numpy()[noisy], kc[noisy])
    an_0 = M.ari(plain["q"].argmax(1)[noisy], kc[noisy])
    a_0 = M.ari(plain["q"].argmax(1), kc)
    res.add(f"smoothing helps the noisy spots (ARI on them up by ≥ {lim['uns08_noisy_gain']}); smoothing 0 is the "
            "plain mixture", an_s - an_0 >= lim["uns08_noisy_gain"] and same,
            f"noisy spots ({noisy.sum()}): {an_0:.3f} → {an_s:.3f}; all spots {a_0:.3f} → {a:.3f}; "
            f"smoothing 0 equals no neighbours: {same}")
    # calibration
    ece = _expected_calibration(t["p_max"], correct)
    cal = pd.DataFrame(D.calibration(t["p_max"], correct))
    Wc = D.section_weights(t[["x_um", "y_um"]].to_numpy(), t["dataset"].to_numpy(), dm.radius_um).tocsr()
    tc = pd.Categorical(t["truth"], categories=names).codes
    interior = np.array([bool(np.all(tc[Wc.indices[Wc.indptr[i]:Wc.indptr[i + 1]]] == tc[i])) for i in range(len(t))])
    confident = interior & (t["p_max"].to_numpy() >= 0.95)
    acc_in = float(correct[confident].mean())
    res.add(f"the probabilities are calibrated: expected calibration error ≤ {lim['uns08_ece']}; spots inside a "
            f"region given ≥ 95 % are right ≥ {lim['uns08_interior']:.0%}",
            ece <= lim["uns08_ece"] and acc_in >= lim["uns08_interior"],
            f"ECE {ece:.3f}; inside regions {acc_in:.1%} of {confident.sum()}; per bin "
            + ", ".join(f"{r.bin}: p {r.mean_p:.2f}, right {r.correct:.2f} ({r.spots})" for r in cal.itertuples()))
    res.notes.append("Boundary spots straddle two regions while the truth is the region at the spot's centre; the "
                     "model gives each spot one domain, so their middling probabilities are overconfident "
                     "(see the calibration table). Read a spot's probabilities as its region's evidence.")
    res.tables["uns08_calibration"] = cal
    # donor proportions: expected spots per domain against the planted shares
    tin = tr[tr["in_tissue"] == 1]
    true_share = pd.crosstab(tin["dataset"], tin["domain"], normalize="index")
    pk = dom.groupby("dataset")[[f"p_{k}" for k in range(dm.n)]].sum()
    pk = pk.div(pk.sum(1), axis=0)
    est = pd.DataFrame(0.0, index=pk.index, columns=names)        # a region no domain stands for has share 0
    for k in range(dm.n):
        est[mp[k]] += pk[f"p_{k}"]
    rows = []
    for name in names:
        r_ = float(np.corrcoef(est[name], true_share.loc[est.index, name])[0, 1]) if est[name].std() > 0 else 0.0
        rows.append({"domain": name, "pearson": r_, "true_mean": float(true_share[name].mean()),
                     "estimated_mean": float(est[name].mean())})
    tab = pd.DataFrame(rows)
    res.tables["uns08_donor_shares"] = tab
    varied = tab[tab["domain"].isin(["injury", "fibrosis"])]
    res.add(f"each donor's share of the regions that vary by donor (injury, fibrosis) follows the planted share "
            f"(Pearson ≥ {lim['uns08_share_r']})", bool((varied["pearson"] >= lim["uns08_share_r"]).all()),
            "; ".join(f"{r.domain}: r {r.pearson:.3f}, mean {r.estimated_mean:.3f} (planted {r.true_mean:.3f})"
                      for r in tab.itertuples()))
    # the cohort comparison: expected spots per donor and domain, the run recorded
    a_ref = {"analysis": run["ref"], "run": run["run_id"]}
    spec = ExperimentSpec(name="vv-uns08", release="r1", source={"objects": "ingested"},
                          select={"cohorts": sorted(T.COHORTS), "datasets": summary["visium"]["datasets"]},
                          design={"outcomes": [{"clusters": {**a_ref, "of": "domains"}}],
                                  "contrasts": [["AKI", "REF"], ["CKD", "REF"]]}, seed=0)
    ex = Experiments(cat)
    rec = ex.run(ex.plan(spec))
    ef = Path(rec["folder"])
    units = pd.read_csv(ef / "datasets.csv")
    unit_of = dict(zip(units["id"], units["unit"].astype(str), strict=False))
    cl = pd.read_csv(ef / "base" / "clusters.csv").assign(unit=lambda d: d["unit"].astype(str))
    want = dom.assign(unit=dom["dataset"].map(unit_of)).groupby("unit")[[f"p_{k}" for k in range(dm.n)]].sum()
    got = cl.assign(k=cl["cell_type"].str.replace("domain ", "").astype(int)).pivot(index="unit", columns="k",
                                                                                   values="count")
    eq = bool(np.allclose(got.reindex(want.index).to_numpy(), want.to_numpy(), atol=1e-9))
    stats = pd.read_csv(ef / "stats" / "results.csv")
    stats = stats[stats["kind"] == "clusters"]
    inj = f"domain {int(mp[mp == 'injury'].index[0])}"
    hit = stats[(stats["contrast"] == "AKI vs REF") & (stats["cell_type"] == inj)] if "cell_type" in stats else stats.iloc[:0]
    res.add("the cohort comparison takes each donor's expected spots per domain (sums of probabilities), and the run "
            "is recorded", eq and rec["variants"]["base"].get("analysis_runs", {}).get("0", "").endswith(run["run_id"]),
            f"{len(want)} donors × {dm.n} domains; equal to the domain table's sums: {eq}; injury ({inj}), AKI vs "
            f"REF: {hit[['model', 'estimate', 'p', 'q']].to_dict('records') if len(hit) else 'no row'}")
    res.metrics.update({"ari": a, "oracle_ari": ao, "ari_no_smoothing": a_0, "noisy_ari": an_s,
                        "noisy_ari_no_smoothing": an_0, "ece": ece, "interior_accuracy": acc_in,
                        "share_r": rows, "converged": run["domains"]["converged"]})
    _gradients_and_states(ctx, res, folder, cat, summary, run, t, mp, dm)
    return res


def _gradients_and_states(ctx, res, folder, cat, summary, run, t, mp, dm):
    """E4.7b: the gradient from cortex to the injured region, and the PT trajectory states in the
    spots, against the planted PT pseudotime of each spot's cells (mean s)."""
    from pathlib import Path

    from ...deconvolution import DeconvolutionStore, spot_states
    from ...unsupervised import Analyses
    from ...unsupervised import domains as D
    lim = ctx.limits
    inv = {v: int(k) for k, v in mp.items()}
    # the gradient, through the spec: a rerun of the same spec with the gradient named
    g_spec = domain_spec(summary, domains={"n": dm.n, "gradients": [{"start": inv["cortex"], "end": inv["injury"],
                                                                     "name": "injury"}]})
    g_run = Analyses(cat).run(g_spec)
    gd = pd.read_parquet(Path(g_run["folder"]) / "domains.parquet")
    dom0 = pd.read_parquet(Path(run["folder"]) / "domains.parquet")
    same = bool((gd["domain"].to_numpy() == dom0["domain"].to_numpy()).all()
                and np.allclose(gd["p_max"].to_numpy(), dom0["p_max"].to_numpy(), atol=1e-12))
    g = gd[["dataset", "row", "gradient:injury"]].merge(t[["dataset", "row", "truth", "mean_s", "injury_distance",
                                                           "noisy"]], on=["dataset", "row"])
    sel = g["truth"].isin(["cortex", "injury"]).to_numpy() & np.isfinite(g["mean_s"].to_numpy())
    x, y = g["gradient:injury"].to_numpy()[sel], g["mean_s"].to_numpy()[sel]
    r_g = float(np.corrcoef(x, y)[0, 1])
    nz = g["noisy"].to_numpy()[sel] == 1
    r_gn = float(np.corrcoef(x[nz], y[nz])[0, 1])
    from scipy.stats import spearmanr
    rho_d = float(spearmanr(x, -g["injury_distance"].to_numpy()[sel])[0])
    inner = g[sel & (g["truth"] == "cortex").to_numpy()]["gradient:injury"].median()
    core = g[sel & (g["truth"] == "injury").to_numpy()]["gradient:injury"].median()
    res.add(f"the gradient from cortex to the injured region follows the planted PT pseudotime of the spots' cells "
            f"(Pearson ≥ {lim['uns08_gradient']} over cortex and injured spots with PT, and on the noisy ones); the "
            "domains are unchanged by asking for it",
            r_g >= lim["uns08_gradient"] and r_gn >= lim["uns08_gradient"] and same,
            f"r {r_g:.3f} over {sel.sum()} spots ({nz.sum()} noisy: r {r_gn:.3f}); Spearman with closeness to the "
            f"injured region's centre {rho_d:.3f}; median gradient cortex {inner:.2f}, injury {core:.2f}; domains "
            f"unchanged: {same}")
    # states in spots
    rna, rec, out = visium_states(ctx)
    split = rec["states"]
    st = DeconvolutionStore.of(cat)
    key = f"nnls@{rec['ref']}"
    parts, mapped = [], True
    for d in summary["visium"]["datasets"]:
        meta = st.meta(d, key)
        mapped &= bool(meta) and all(meta["mapping"].get(c) == "PT" for c in split["columns"])
        tr = pd.read_csv(folder / "truth" / "s5" / f"{d}.spots.csv")
        parts.append(spot_states(st, d, key, rec).merge(tr, on="barcode").assign(dataset=d))
    m = pd.concat(parts, ignore_index=True)
    m = m[m["cells"] > 0].reset_index(drop=True)
    ok = np.isfinite(m["pseudotime"].to_numpy()) & np.isfinite(m["mean_s"].to_numpy())
    r_pt = float(np.corrcoef(m["pseudotime"][ok], m["mean_s"][ok])[0, 1])
    r_share = float(np.corrcoef(m["PT"], m["n:PT"] / m["cells"])[0, 1])
    res.add(f"each spot's mean PT pseudotime, from its trajectory states' fractions, follows the planted mean of its "
            f"PT cells (Pearson ≥ {lim['uns08_pseudotime']}); PT's share sums its states; each state maps to PT",
            r_pt >= lim["uns08_pseudotime"] and mapped,
            f"r {r_pt:.3f} over {ok.sum()} spots with PT; PT share r {r_share:.3f}; states "
            + ", ".join(f"{k}: {v['cells']} cells, pseudotime {v['pseudotime']:.2f}" for k, v in split["columns"].items())
            + (f"; merged {split['merges']}" if split["merges"] else ""))
    import scipy.sparse as sp
    W = D.section_weights(m[["x_um", "y_um"]].to_numpy(float), m["dataset"].to_numpy(), dm.radius_um) \
        + sp.identity(len(m), format="csr")
    pt_cells = m["PT"].to_numpy() * m["cells"].to_numpy(float)
    rows = []
    for end in ("PT failed", "PT repaired"):
        est = sum(m[c].fillna(0).to_numpy() for c, v in split["columns"].items() if v["lineage"] == end) * pt_cells
        tru = m[f"n:{end}"].to_numpy(float)
        n_pt = W @ m["n:PT"].to_numpy(float)
        k = n_pt >= 3
        rows.append({"lineage": end, "spots_with": int((tru > 0).sum()),
                     "neighbourhood_r": float(np.corrcoef((W @ est)[k] / (W @ pt_cells)[k], (W @ tru)[k] / n_pt[k])[0, 1]),
                     "spot_r": float(np.corrcoef(est / np.maximum(pt_cells, 1e-9), tru / np.maximum(m["n:PT"], 1))[0, 1])})
    lt = pd.DataFrame(rows)
    res.tables["uns08_lineages"] = lt
    fail = lt.set_index("lineage").loc["PT failed"]
    res.add(f"the failed-repair lineage's share of PT, over each spot's neighbourhood ({dm.radius_um:g} µm), follows "
            f"the planted share (Pearson ≥ {lim['uns08_lineage']})", fail["neighbourhood_r"] >= lim["uns08_lineage"],
            "; ".join(f"{r.lineage}: neighbourhoods r {r.neighbourhood_r:.3f}, single spots r {r.spot_r:.3f} "
                      f"({r.spots_with} spots hold one)" for r in lt.itertuples()))
    res.notes.append("States in spots are read best over neighbourhoods: a spot holds about three PT cells, so a "
                     "state's share in one spot is a small count. The repaired lineage is rare in S5's sections "
                     "(see the table) and is reported, not required.")
    res.metrics.update({"gradient_r": r_g, "gradient_noisy_r": r_gn, "gradient_distance_rho": rho_d,
                        "spot_pseudotime_r": r_pt, "pt_share_r": r_share, "lineages": rows,
                        "reference": rec["ref"], "rna_run": rna["run_id"]})


def joint_spec(summary, name="vv-s5-joint", **kw):
    """S5's snRNA-seq and Xenium (v1 and 5K) in one embedding on their shared genes, harmonised
    by technology, panel family and site; Xenium labelled by transfer from snRNA-seq (E4.8)."""
    from ...unsupervised.spec import AnalysisSpec
    d = {"name": name, "release": "r1",
         "select": {"cohorts": sorted(T.COHORTS), "datasets": summary["datasets"] + summary["xenium"]["datasets"]},
         "features": {"hvg": 500}, "reduce": {"pcs": 30},
         "integrate": {"method": "harmony", "batch": ["panel_family", "site"]},   # (none) for snRNA-seq
         "cluster": {"resolution": [0.2], "stability": {"seeds": 0, "repeats": 0}},
         "transfer": {"reference": {"modality": ["snrnaseq"]}, "query": {"modality": ["xenium"]}}, "seed": 0}
    d.update(kw)
    return AnalysisSpec.model_validate(d)


HELD_OUT = "Podocyte"


def uns15_transfer(ctx: Context) -> Result:
    """VV-UNS-15 (E4.8): an atlas RNA reference (snRNA-seq and Xenium in one embedding) labels
    the Xenium cells by transfer, with a calibrated confidence, and flags cells of a type the
    reference lacks."""
    import json
    from pathlib import Path

    from ...unsupervised import Analyses
    from ...unsupervised import transfer as TR
    res = Result()
    lim = ctx.limits
    folder, cat, summary, _, _ = setup(ctx)
    run = Analyses(cat).run(joint_spec(summary))
    f = Path(run["folder"])
    info = json.loads((f / "transfer.json").read_text(encoding="utf-8"))
    tab = pd.read_parquet(f / "transfer.parquet")
    xd = summary["xenium"]["datasets"]
    truth = truth_cells(folder, summary, xd)
    fam = dict(zip(xd, _families(folder, xd), strict=True))
    j = tab.merge(truth[["dataset", "row", "type"]], on=["dataset", "row"], how="left")
    assigned = (j["status"] == TR.ASSIGNED).to_numpy()
    right = (j["best"] == j["type"]).to_numpy()
    acc = float(right[assigned].mean())
    share = float(assigned.mean())
    per_fam = {f_: float(right[assigned & (j["dataset"].map(fam) == f_).to_numpy()].mean())
               for f_ in sorted(set(fam.values()))}
    rec = pd.DataFrame([{"type": ty, "cells": int((j["type"] == ty).sum()),
                         "assigned": float(assigned[(j["type"] == ty).to_numpy()].mean()),
                         "right": float(right[assigned & (j["type"] == ty).to_numpy()].mean())}
                        for ty in sorted(j["type"].dropna().unique())])
    res.tables["uns15_types"] = rec
    res.add(f"Xenium cells labelled by transfer from snRNA-seq are right (≥ {lim['uns15_accuracy']:.0%}; each "
            f"panel family ≥ {lim['uns15_family']:.0%}), and most are labelled (≥ {lim['uns15_assigned']:.0%})",
            acc >= lim["uns15_accuracy"] and min(per_fam.values()) >= lim["uns15_family"]
            and share >= lim["uns15_assigned"],
            f"{acc:.2%} of {assigned.sum()} labelled cells right ({share:.1%} of {len(j)} labelled; "
            + ", ".join(f"{k}: {v:.2%}" for k, v in per_fam.items()) + f"); status {info['status']}")
    ece = TR.expected_calibration(j["confidence"].to_numpy()[assigned], right[assigned])
    lo = info.get("leave_donor_out") or {}
    res.add(f"the confidence is calibrated on the Xenium cells (expected calibration error ≤ {lim['uns15_ece']}); "
            "the reference's own leave-one-donor-out accuracy is reported",
            ece <= lim["uns15_ece"] and lo.get("accuracy") is not None,
            f"ECE {ece:.4f}; leave-one-donor-out over {lo.get('donors')} donors: accuracy {lo.get('accuracy', 0):.4f}, "
            f"ECE {lo.get('ece', float('nan')):.4f}")
    # a type missing from the reference: the same embedding, the reference without it
    cells = pd.read_parquet(f / "cells.parquet")
    H = np.load(f / "embedding.npz")["integrated"]
    isx = cells["dataset"].isin(xd).to_numpy()
    ref = ~isx & cells["label"].notna().to_numpy() & (cells["label"] != HELD_OUT).to_numpy()
    sup = TR.support(cells["cluster"].to_numpy(), ref)
    out, classes = TR.transfer(H[ref], cells["label"].to_numpy()[ref], H[isx],
                               query_support=cells.loc[isx, "cluster"].map(sup).to_numpy())
    key = cells.loc[isx, ["dataset", "row"]].reset_index(drop=True)
    ty = key.merge(truth[["dataset", "row", "type"]], on=["dataset", "row"], how="left")["type"].to_numpy()
    held = ty == HELD_OUT
    novel = (out["status"] == TR.NOVEL).to_numpy()
    caught, false = float(novel[held].mean()), float(novel[~held].mean())
    wrong = int(((out["status"] == TR.ASSIGNED).to_numpy() & held).sum())
    res.add(f"cells of a type the reference lacks ({HELD_OUT}, left out of it) are flagged novel (≥ "
            f"{lim['uns15_novel']:.0%}), other cells seldom (≤ {lim['uns15_false_novel']:.0%})",
            caught >= lim["uns15_novel"] and false <= lim["uns15_false_novel"] and HELD_OUT not in classes,
            f"{caught:.1%} of {held.sum()} {HELD_OUT} cells novel, {wrong} given another label; {false:.2%} of the "
            f"other {(~held).sum()} cells novel")
    # traceable: the cells' table carries the labels; the run records the transfer
    ct = cells.loc[isx, "transferred"].to_numpy(dtype=object)
    same = bool(np.array_equal(pd.Series(ct).fillna("").to_numpy(), tab["label"].fillna("").to_numpy()))
    res.add("the cells' table carries the transferred labels, and the run records the transfer",
            same and run.get("transfer", {}).get("query_cells") == int(isx.sum()),
            f"equal: {same}; run.json transfer {run.get('transfer')}")
    res.notes.append("Myofibroblasts are labelled fibroblasts: the snRNA-seq reference labels them so. Transferred "
                     "labels are the reference's vocabulary.")
    res.notes.append("Novelty is read from the joint clusters at the run's chosen resolution: a population the "
                     "reference lacks must form its own cluster to be flagged.")
    res.metrics.update({"accuracy": acc, "assigned": share, "families": per_fam, "ece": ece, "leave_donor_out": lo,
                        "novel_caught": caught, "novel_false": false, "run": run["run_id"]})
    return res


def _dominant(folder, summary, run, datasets):
    """Per cluster of a run: its most common planted type, and its cells."""
    from pathlib import Path
    c = pd.read_parquet(Path(run["folder"]) / "cells.parquet")
    j = c.merge(truth_cells(folder, summary, datasets)[["dataset", "row", "type"]], on=["dataset", "row"], how="left")
    return j.groupby("cluster")["type"].agg(lambda v: v.value_counts().index[0]), j.groupby("cluster").size()


def uns07_correspondence(ctx: Context) -> Result:
    """VV-UNS-07 (E4.9): imaging (protein) clusters are matched to the RNA clusters of the same
    planted types, from shared markers, labels and, on post-Xenium IF sections, the same cells."""
    from ...unsupervised import Analyses
    from ...unsupervised import correspondence as C
    res = Result()
    lim = ctx.limits
    folder, cat, summary, sn, _ = setup(ctx)
    _, runs, _ = tech_runs(ctx)
    pif = summary["post-xenium-if"]
    pr = Analyses(cat).run(tech_spec(summary, "imaging", "vv-s5-post-if", pif["datasets"], False, features={},
                                     integrate={"method": "harmony", "batch": ["site"]}))
    ds = {"post-IF": (pr, pif["datasets"]), "3D cytometry": (runs["imaging"], summary["imaging"]["datasets"]),
          "Xenium": (runs["xenium"], summary["xenium"]["datasets"]), "snRNA-seq": (sn, summary["datasets"])}
    types = {k: _dominant(folder, summary, r, d) for k, (r, d) in ds.items()}
    rows, out = [], {}
    for p, r in (("post-IF", "Xenium"), ("post-IF", "snRNA-seq"), ("3D cytometry", "snRNA-seq"),
                 ("3D cytometry", "Xenium")):
        pairs, m, info = C.correspond(cat, ds[p][0]["folder"], ds[r][0]["folder"])
        pt, n = types[p]
        rt = types[r][0]
        m["type"], m["cells_n"] = m["protein_cluster"].map(pt), m["protein_cluster"].map(n)
        for k in ["match"] + [f"best_{x}" for x in C.LINKS if f"best_{x}" in m.columns]:
            ok = (m[k].map(rt) == m["type"]).to_numpy()
            rows.append({"protein": p, "rna": r, "link": k.replace("best_", "") if k != "match" else "combined",
                         "clusters": len(m), "clusters_right": float(ok.mean()),
                         "cells_right": float((ok * m["cells_n"]).sum() / m["cells_n"].sum())})
        out[(p, r)] = (pairs, m, info)
    tab = pd.DataFrame(rows)
    res.tables["uns07_links"] = tab

    def share(p, r, link):
        v = tab[(tab["protein"] == p) & (tab["rna"] == r) & (tab["link"] == link)]["cells_right"]
        return float(v.iloc[0]) if len(v) else float("nan")
    comb = tab[tab["link"] == "combined"]
    res.add(f"each protein cluster is matched to an RNA cluster of its planted type (≥ {lim['uns07_pairs']:.0%} of "
            "the protein cells, in each pairing of post-Xenium IF or 3D cytometry with Xenium or snRNA-seq)",
            bool((comb["cells_right"] >= lim["uns07_pairs"]).all()),
            "; ".join(f"{a} → {b}: {c:.1%} ({k} clusters)" for a, b, c, k in
                      comb[["protein", "rna", "cells_right", "clusters"]].itertuples(index=False)))
    cells = share("post-IF", "Xenium", "cells")
    pi = out[("post-IF", "Xenium")][2]
    res.add(f"on the post-Xenium IF sections, the same cells alone recover the pairs (≥ {lim['uns07_bridge']:.0%} of "
            f"the protein cells), with {pif['mislinked']:.0%} of the objects linked to a neighbouring cell",
            cells >= lim["uns07_bridge"] and pi["linked_cells"] > 0,
            f"{cells:.1%}; {pi['linked_cells']} objects linked over {len(pi['linked'])} sections")
    mk, lb = share("3D cytometry", "snRNA-seq", "markers"), share("3D cytometry", "snRNA-seq", "labels")
    mk2 = share("post-IF", "snRNA-seq", "markers")
    res.add(f"different cells: the shared markers alone (by HGNC target) recover the pairs (≥ {lim['uns07_markers']:.0%}"
            f"), and so do the labels alone (≥ {lim['uns07_labels']:.0%})",
            min(mk, mk2) >= lim["uns07_markers"] and lb >= lim["uns07_labels"],
            f"markers: 3D cytometry → snRNA-seq {mk:.1%} ({len(out[('3D cytometry', 'snRNA-seq')][2]['targets'])} "
            f"targets), post-IF → snRNA-seq {mk2:.1%}; labels: 3D cytometry → snRNA-seq {lb:.1%}")
    # the bridge is the cells, not chance: the same objects linked to random cells of their section
    pairs, m, info = out[("post-IF", "Xenium")]
    pc, rc, _ = C._linked_cells(cat, "r1", pd.read_parquet(Path(pr["folder"]) / "cells.parquet"),
                                pd.read_parquet(Path(runs["xenium"]["folder"]) / "cells.parquet"))
    rng = np.random.default_rng(0)
    S, _ = C.cell_link(pc, rng.permutation(rc))
    real, null = float(pairs.groupby("protein_cluster")["cells"].max().min()), float(S.max(axis=1).max())
    res.add(f"with the links shuffled, no pair stands out (best same-cell score ≤ {lim['uns07_null']}); with the real "
            "links, every protein cluster's best is above it",
            null <= lim["uns07_null"] < real,
            f"shuffled: best {null:.3f}; real: the weakest cluster's best {real:.3f}")
    f = Path(info["folder"])
    files = all((f / n).exists() for n in ("pairs.csv", "matches.csv", "summary.json"))
    res.add("the correspondence is written with every pair's link scores and each cluster's match, confidence and "
            "disagreement, and names both runs",
            files and info["protein_run"] == pr["run_id"] and info["rna_run"] == runs["xenium"]["run_id"]
            and {"confidence", "disagree"} <= set(m.columns),
            f"{f.name}: {len(pairs)} pairs; {int(m['disagree'].sum())} cluster(s) whose links disagree")
    res.notes.append("Each S5 type's first RNA marker gene carries the symbol its imaging identity marker targets; the "
                     "programmes' named genes are shared too. Real panels share more targets.")
    res.metrics.update({"links": rows, "linked_cells": pi["linked_cells"], "null": null, "real": real})
    return res




def _donor_of(folder) -> dict:
    t = pd.read_csv(folder / "truth" / "s5.csv")
    return dict(zip(t["dataset"], t["donor"], strict=True))


def progression_long(ctx: Context, seed=0):
    """Per donor and technology (E4.10): the PT trajectory's mean pseudotime and lineage shares
    from snRNA-seq, Xenium and imaging cells and from Visium spot states; with the bootstrap
    variances. Returns (long table, planted donors, Visium spot states with domains)."""
    if "e4p" in ctx.memo:
        return ctx.memo["e4p"]

    from ...deconvolution import DeconvolutionStore, spot_states
    from ...unsupervised import progression as P
    reps = ctx.limits["uns09_boot"]
    folder, cat, summary, run, _ = setup(ctx)
    _, runs, _ = tech_runs(ctx)
    parts = []
    for tech, r in (("snrnaseq", run), ("xenium", runs["xenium"]), ("imaging", runs["imaging"])):
        t, info = trajectory_of(r, "pt")
        parts.append(P.cells_progression(t, info, tech, reps=reps, seed=seed))
    vfolder, vcat, vsummary, vrun = visium(ctx)
    _, rec, _ = visium_states(ctx)
    st = DeconvolutionStore.of(vcat)
    donor = _donor_of(vfolder)
    spots = []
    for d in vsummary["visium"]["datasets"]:
        s = spot_states(st, d, f"nnls@{rec['ref']}", rec).assign(dataset=d, donor=donor[d])
        tr = pd.read_csv(vfolder / "truth" / "s5" / f"{d}.spots.csv")[["barcode", "domain"]]
        spots.append(s.merge(tr.rename(columns={"domain": "planted_domain"}), on="barcode", how="left"))
    spots = pd.concat(spots, ignore_index=True)
    parts.append(P.spots_progression(spots, rec, reps=reps, seed=seed))
    long = pd.concat(parts, ignore_index=True)
    planted = pd.read_csv(folder / "truth" / "s5_donors.csv").set_index("donor")
    ctx.memo["e4p"] = (long, planted, spots)
    return ctx.memo["e4p"]


def section_truth(folder, datasets) -> pd.DataFrame:
    """Per donor, what the donor's Visium sections hold in their spots under tissue: the planted
    PT cells' mean position (`mean_s`) and, of those past the branch point, the share on the
    failed-repair lineage (`failed`)."""
    donor = _donor_of(folder)
    t = pd.concat([pd.read_csv(folder / "truth" / "s5" / f"{d}.spots.csv").assign(donor=donor[d]) for d in datasets])
    t = t[t["in_tissue"] == 1]
    g = t.assign(s=t["mean_s"] * t["n:PT"]).groupby("donor")[["s", "n:PT", "n:PT failed", "n:PT repaired"]].sum()
    return pd.DataFrame({"mean_s": g["s"] / g["n:PT"],
                         "failed": g["n:PT failed"] / (g["n:PT failed"] + g["n:PT repaired"])})


def _oracle_technical(long, planted) -> dict:
    """Per technology and measure, the donor-level error variance beyond sampling that the truth
    shows: the residual variance of the donors' values about their line on the planted values, less
    the mean bootstrap variance (at least 0)."""
    from ...unsupervised import progression as P
    col = {P.PSEUDOTIME: "mean_s"}
    out = {}
    for (tech, meas), g in long.groupby(["technology", "measure"]):
        g = g.dropna(subset=["value"])
        c = col.get(meas, "failed")
        if len(g) < 4:
            continue
        x, y = planted.loc[g["unit"], c].to_numpy(float), g["value"].to_numpy(float)
        resid = y - np.polyval(np.polyfit(x, y, 1), x)
        out.setdefault(tech, {})[meas] = max(float(resid.var(ddof=2) - g["var"].mean()), 0.0)
    return out


def uns09_progression(ctx: Context) -> Result:
    """VV-UNS-09 (E4.10): the technologies agree on each donor's progression along PT repair,
    within what sampling allows; each follows the planted donor positions (Visium: what its own
    sections hold); a technology with its donors shuffled is found to disagree; and the trajectory reads in the tissue (Visium domains)."""
    from ...unsupervised import progression as P
    res = Result()
    lim = ctx.limits
    long, planted, spots = progression_long(ctx)
    techs = list(dict.fromkeys(long["technology"]))
    # each technology against the planted donor means; Visium against the cells planted in its sections, whose
    # regions differ from section to section at the same donor position
    vfolder, _, vsummary, _ = visium(ctx)
    section = section_truth(vfolder, vsummary["visium"]["datasets"])
    rows = []
    for tech in techs:
        for meas, col in ((P.PSEUDOTIME, "mean_s"), ("share PT failed", "failed")):
            v = long[(long["technology"] == tech) & (long["measure"] == meas)].set_index("unit")["value"].dropna()
            if len(v) < 3:
                continue
            own = section if tech == "visium" else planted
            rows.append({"technology": tech, "measure": meas, "donors": len(v),
                         "against": "section" if tech == "visium" else "donor",
                         "pearson_r": float(np.corrcoef(v, own.loc[v.index, col])[0, 1]),
                         "pearson_r_donor": float(np.corrcoef(v, planted.loc[v.index, col])[0, 1])})
    tt = pd.DataFrame(rows)

    def told(r):
        return f" (against the donor's planted value {r.pearson_r_donor:.3f})" if r.against == "section" else ""
    res.tables["uns09_truth"] = tt
    pt = tt[tt["measure"] == P.PSEUDOTIME]
    res.add(f"each technology's donor mean pseudotime follows the planted donor positions (Visium: the mean "
            f"position of the PT cells in the donor's section; Pearson ≥ {lim['uns09_truth']})", len(pt) == len(techs) and (pt["pearson_r"] >= lim["uns09_truth"]).all(),
            "; ".join(f"{r.technology}: r {r.pearson_r:.3f} ({r.donors} donors){told(r)}" for r in pt.itertuples()))
    sh = tt[tt["measure"] == "share PT failed"]
    # Visium apart from the others: a known failure of its share must not hide one of theirs
    by_cell, by_spot = sh[sh["technology"] != "visium"], sh[sh["technology"] == "visium"]
    res.add(f"snRNA-seq's, Xenium's and imaging's share of PT past the branch point on the failed-repair lineage "
            f"follows the planted share (Pearson ≥ {lim['uns09_share']})",
            len(by_cell) == len([x for x in techs if x != "visium"])
            and bool((by_cell["pearson_r"] >= lim["uns09_share"]).all()),
            "; ".join(f"{r.technology}: r {r.pearson_r:.3f}" for r in by_cell.itertuples()))
    res.add(f"Visium's share of PT past the branch point on the failed-repair lineage, from spot state fractions, "
            f"follows the share in the donor's section (Pearson ≥ {lim['uns09_share_spots']})",
            len(by_spot) == 1 and bool((by_spot["pearson_r"] >= lim["uns09_share_spots"]).all()),
            "; ".join(f"r {r.pearson_r:.3f}{told(r)}" for r in by_spot.itertuples()))
    # concordance between technologies, against the range expected with each technology's donor-level
    # error: the bootstrap's sampling variance plus the technical variance the truth shows (S5 has one
    # section per donor and technology, so replicate_variance has nothing to estimate it from)
    tech_var = _oracle_technical(long, planted)
    cc = P.concordance(long, reps=lim["uns09_reps"], technical=tech_var)
    res.tables["uns09_concordance"] = cc
    core = cc[cc["measure"].isin([P.PSEUDOTIME, "share PT failed"])]
    n_pairs = len(techs) * (len(techs) - 1) // 2
    res.add("with each technology's donor-level error (sampling and technical), no pair of technologies disagrees on "
            "the donors' mean pseudotime or failed-repair share: each agrees (CCC in its expected range) or orders the "
            "donors alike on a different level (biased: Pearson in its range)",
            len(core) == 2 * n_pairs and (core["verdict"] != "disagree").all()
            and (core[core["measure"] == P.PSEUDOTIME]["verdict"] == "agree").all(),
            "; ".join(f"{r.a}–{r.b} {r.measure}: {r.verdict}, CCC {r.ccc:.2f} (range from {r.expected_low:.2f}), "
                      f"r {r.pearson_r:.2f} (from {r.expected_r_low:.2f}), bias {r.bias:+.2f}" for r in core.itertuples()))
    cc0 = P.concordance(long, reps=lim["uns09_reps"])
    res.tables["uns09_concordance_sampling"] = cc0
    c0 = cc0[cc0["measure"].isin([P.PSEUDOTIME, "share PT failed"])]
    res.notes.append("With the cells' sampling variance alone, " + f"{int((c0['verdict'] == 'disagree').sum())} of "
                     f"{len(c0)} pair × measure rows would be called disagreeing: a cell bootstrap cannot see what a "
                     "section's cells share (its batch, where its trajectory placed it). On real data, give each "
                     "technology replicate sections of some donors (replicate_variance), or the technical variance.")
    # power: one technology with its donors shuffled
    rng = np.random.default_rng(1)
    sh_long = long.copy()
    m = sh_long["technology"] == "imaging"
    units = sorted(set(sh_long.loc[m, "unit"]))
    perm = dict(zip(units, rng.permutation(units), strict=True))
    sh_long.loc[m, "unit"] = sh_long.loc[m, "unit"].map(perm)
    neg = P.concordance(sh_long, pairs=[("snrnaseq", "imaging")], reps=lim["uns09_reps"], technical=tech_var)
    neg = neg[neg["measure"] == P.PSEUDOTIME]
    res.add("with imaging's donors shuffled, the snRNA-seq–imaging pair is found to disagree",
            len(neg) == 1 and (neg["verdict"] == "disagree").all(),
            "; ".join(f"CCC {r.ccc:.2f}, r {r.pearson_r:.2f} against the expected r from {r.expected_r_low:.2f}"
                      for r in neg.itertuples()))
    # trajectories in the tissue: Visium spots by planted domain
    reg = P.by_region(spots, region="planted_domain", weight="PT")
    w = reg.pivot_table(index="donor", columns="planted_domain", values=P.PSEUDOTIME)
    both = w[["cortex", "injury"]].dropna() if {"cortex", "injury"} <= set(w.columns) else pd.DataFrame()
    share = float((both["injury"] > both["cortex"]).mean()) if len(both) else np.nan
    res.tables["uns09_regions"] = reg
    res.add(f"per donor, PT in the injured region is further along the trajectory than PT in the cortex (in ≥ "
            f"{lim['uns09_region']:.0%} of the donors with both)", len(both) > 0 and share >= lim["uns09_region"],
            f"{share:.0%} of {len(both)} donors; mean pseudotime cortex {both['cortex'].mean():.3f}, injury "
            f"{both['injury'].mean():.3f}" if len(both) else "no donor has both regions")
    res.notes.append("Mean pseudotime has no common unit across technologies (each run scales it 0–1 over its own "
                     "cells; a Visium spot averages several), so it is compared standardised across donors; lineage "
                     "shares are compared as they are. The expected range comes from each donor's bootstrap "
                     "sampling variance (see unsupervised.progression).")
    res.metrics.update({"truth": rows, "technical": tech_var,
                        "concordance": core[["a", "b", "measure", "ccc", "pearson_r", "expected_low", "expected_r_low",
                                             "bias", "verdict"]].to_dict("records"),
                        "shuffled": neg[["ccc", "expected_low"]].to_dict("records"), "injury_over_cortex": share})
    return res




# ---- states four ways (E4.15) and node proposals (E4.16) ------------------------------------

S5_HIERARCHY = "s5-kidney"
CLUSTER_RESOLUTION = 2.0      # fine clusters for states defined by clusters (VV-UNS-12)


def s5_hierarchy(cat, extra_nodes=(), extra_maps=()):
    """S5's atlas hierarchy (the synthetic one, with S5's labels mapped) as a registered record."""
    from ...integrate.hierarchy import HierarchyRegistry
    from ..synth.omics import HIERARCHY, MAPPINGS
    have = {(m["source"], m["label"]) for m in MAPPINGS}
    maps = list(MAPPINGS) + [{"source": "anndata:cell_type", "label": x, "to": x} for x in T.TYPES
                             if ("anndata:cell_type", x) not in have]
    return HierarchyRegistry.of(cat).register(S5_HIERARCHY, list(HIERARCHY) + list(extra_nodes),
                                              maps + list(extra_maps), note="S5 (V&V)")


def _lineages(run, truth, lim) -> dict:
    from scipy.stats import spearmanr
    t, info = trajectory_of(run, "pt")
    m = t.merge(truth, on=["dataset", "row"])
    ok = m["s"].notna() & m["pseudotime"].notna()        # outlying clusters on no declared lineage have none
    lin = info["lineage_of_end"]
    past = ok & (m["s"] > T.BRANCH + lim["uns05_margin"]) & (m["branch"] >= 0)
    want = np.where(m.loc[past, "branch"] == 1, lin.get("PT failed"), lin.get("PT repaired"))
    te, _ = trajectory_of(run, "ec")
    me = te.merge(truth, on=["dataset", "row"])
    oke = me["a"].notna()
    return {"pt_rho": float(spearmanr(m.loc[ok, "pseudotime"], m.loc[ok, "s"]).statistic),
            "pt_branch": float((m.loc[past, "lineage"].to_numpy() == want).mean()),
            "ec_rho": float(spearmanr(me.loc[oke, "pseudotime"], me.loc[oke, "a"]).statistic),
            "pt_given": float(ok.sum() / m["s"].notna().sum()), "lineages": info["lineages"]}


def _same(a, b) -> bool:
    """Two runs' states and trajectories identical."""
    from pathlib import Path
    fa, fb = Path(a["folder"]), Path(b["folder"])
    if not pd.read_csv(fa / "states.csv").equals(pd.read_csv(fb / "states.csv")):
        return False
    for name in ("pt", "ec"):
        ta, tb = pd.read_parquet(fa / f"trajectory_{name}.parquet"), pd.read_parquet(fb / f"trajectory_{name}.parquet")
        if not ta.equals(tb):
            return False
    return True


def uns12_states(ctx: Context) -> Result:
    """VV-UNS-12 (E4.15): both planted lineages are recovered from states defined each of the four
    ways (marker rules, labels from a source, hierarchy nodes, clusters); the same cells give the
    same results whichever way defines them."""
    from pathlib import Path

    from ...integrate.hierarchy import ATLAS_TERM
    from ...unsupervised import Analyses
    from ...unsupervised.annotations import AnnotationStore
    res = Result()
    lim = ctx.limits
    folder, cat, summary, run, truth = setup(ctx)
    a = Analyses(cat)
    cells = cells_of(run)
    member = pd.read_csv(Path(run["folder"]) / "states.csv").astype(bool)
    st = AnnotationStore.of(cat)
    src = {}
    for s in STATES:
        src[s] = st.write(f"curated:{s}", cells.loc[member[s].to_numpy(), ["dataset", "row"]].assign(label="in"),
                          {"kind": "curated", "note": "VV-UNS-12: the rule states' cells as a curator's labels"})
    labels_states = {s: {"labels": ["in"], "source": src[s]} for s in STATES}
    parent = {"PT": "PT", "EC": "Endothelial"}
    sub = {s: d["within"] for s, d in STATES.items() if d.get("within")}
    nodes = [{"name": s, "cl": ATLAS_TERM, "parent": parent[w]} for s, w in sub.items()]
    rec = s5_hierarchy(cat, nodes, [{"source": src[s], "label": "in", "to": s} for s in sub])
    node_states = {s: {"node": parent[s] if s in parent else s} for s in STATES}
    # the trajectories do not use the clusters' stability, which is most of a run's time: left out here
    still = {"seeds": 0, "repeats": 0}
    coarse = {"resolution": [0.1], "stability": still}
    finer = {"resolution": [CLUSTER_RESOLUTION], "stability": still}
    runs = {"rules": run,
            "labels": a.run(spec(summary, name="vv-s5-labels", states=labels_states, cluster=coarse)),
            "nodes": a.run(spec(summary, name="vv-s5-nodes", states=node_states, hierarchy=rec.ref,
                                annotations=[src[s] for s in sub], cluster=coarse))}
    # clusters: a finer clustering, then each state the clusters mostly in it (scope: mostly its type)
    fine = a.run(spec(summary, name="vv-s5-fine", trajectories=[], states={}, cluster=finer))
    fc = cells_of(fine)[f"cluster@{CLUSTER_RESOLUTION:g}"].to_numpy()
    cl_states, picked = {}, {}
    for s in STATES:
        m = member[s].to_numpy()
        share = pd.Series(m).groupby(fc).mean()
        size = pd.Series(m).groupby(fc).sum()
        chosen = [int(c) for c in share.index if share[c] > 0.5 and size[c] >= 10]
        if not chosen:
            chosen = [int(share.idxmax())]
        picked[s] = chosen
        cl_states[s] = {"clusters": chosen, "resolution": CLUSTER_RESOLUTION}
    runs["clusters"] = a.run(spec(summary, name="vv-s5-clusters", states=cl_states, cluster=finer))
    rows = []
    for way, r in runs.items():
        rows.append({"way": way, **_lineages(r, truth, lim),
                     "hierarchy": r.get("hierarchy") or ""})
    tab = pd.DataFrame(rows).set_index("way")
    res.tables["uns12_ways"] = tab.reset_index()
    for way in runs:
        x = tab.loc[way]
        res.add(f"states as {way}: PT Spearman ≥ {lim['uns05_rho']}, with ≥ {lim['uns05_given']:.0%} of the PT cells "
                f"given a pseudotime, branches ≥ {lim['uns05_branch']:.0%} right, endothelium Spearman ≥ "
                f"{lim['uns05_rho']}",
                x["pt_rho"] >= lim["uns05_rho"] and x["pt_given"] >= lim["uns05_given"]
                and x["pt_branch"] >= lim["uns05_branch"] and x["ec_rho"] >= lim["uns05_rho"],
                f"PT {x['pt_rho']:.3f} ({x['pt_given']:.1%} given), branches {x['pt_branch']:.1%} "
                f"({x['lineages']} lineages), EC {x['ec_rho']:.3f}"
                + (f"; clusters {picked}" if way == "clusters" else ""))
    same_l, same_n = _same(run, runs["labels"]), _same(run, runs["nodes"])
    res.add("the same cells give identical states and trajectories, whether marker rules, labels from a source or "
            "hierarchy nodes define them", same_l and same_n, f"labels: {same_l}; nodes: {same_n}")
    import json
    rj = json.loads((Path(runs["nodes"]["folder"]) / "run.json").read_text(encoding="utf-8"))
    res.add("a run with node states names its hierarchy version", rj.get("hierarchy") == rec.ref,
            f"run.json hierarchy: {rj.get('hierarchy')!r}; registered {rec.ref}")
    res.notes.append("Labels from a source and nodes are built from the rule states' cells (a curator's labels, "
                     "mapped to state nodes), so they define the same cells; clusters at resolution "
                     f"{CLUSTER_RESOLUTION:g} only approximate them, so they are checked for recovery only.")
    res.metrics.update({"ways": rows, "clusters": picked})
    return res


def uns13_proposals(ctx: Context) -> Result:
    """VV-UNS-13 (E4.16): screening the run's clusters, the planted myofibroblasts are eligible
    with a complete evidence pack and the artefact and site clusters are not; the author cannot
    accept their own proposal; acceptance makes a new hierarchy version that maps the cluster to
    the node, which a node state uses and its run names."""
    import json
    from pathlib import Path

    from ...curation import ReviewError
    from ...unsupervised import Analyses
    from ...unsupervised import proposals as PR
    res = Result()
    lim = ctx.limits
    folder, cat, summary, run, truth = setup(ctx)
    rec = s5_hierarchy(cat)
    cand = PR.candidates(cat, run["folder"], rec.ref)
    res.tables["uns13_candidates"] = cand
    c = cells_of(run).merge(truth, on=["dataset", "row"])
    col = f"cluster@{_quality(run)['chosen']:g}" if f"cluster@{_quality(run)['chosen']:g}" in c.columns else "cluster"
    lab = truth_label(c)
    comp = pd.crosstab(c[col], lab)
    major = comp.idxmax(axis=1)
    purity = comp.max(axis=1) / comp.sum(axis=1)
    myo = [int(k) for k in major.index if major[k] == "Myofibroblast"]
    art = [int(k) for k in major.index if major[k] == "(artefact)"]
    el = set(cand.loc[cand["eligible"], "cluster"].astype(int))
    res.add("the planted myofibroblasts are one cluster, and it is eligible as a new node under Fibroblast",
            len(myo) == 1 and myo[0] in el
            and cand.set_index("cluster").loc[myo[0], "parent"] == "Fibroblast",
            f"myofibroblast cluster(s) {myo} (purity {', '.join(f'{purity[k]:.0%}' for k in myo)}); eligible {sorted(el)}")
    res.add("the planted artefact's cluster is not eligible (one donor's)", len(art) == 1 and art[0] not in el,
            "; ".join(f"cluster {k}: " + ", ".join(f"{n}={cand.set_index('cluster').loc[k, n]}"
                                                    for n in ("stable", "not_dominated", "donors", "distinct",
                                                              "part_of_parent")) for k in art))
    res.add("no cluster that is its type's main body is eligible (only sub-populations are)",
            el <= set(myo), f"eligible {sorted(el)}, myofibroblast {myo}")
    # site clusters: without integration, a finer clustering splits types by site
    a = Analyses(cat)
    raw = a.run(spec(summary, name="vv-s5-unintegrated", trajectories=[], states={},
                     integrate={"method": "none", "batch": ["site"]}, quality={"keys": ["donor", "dataset", "site"]},
                     cluster={"resolution": [0.4, 1.0]}))
    rc = PR.candidates(cat, raw["folder"], rec.ref, resolution=1.0)
    res.tables["uns13_unintegrated"] = rc
    q = _quality(raw)
    site_flag = {int(f["cluster"]) for f in q["dominated"] if f["key"] == "site" and f["share"] > 0.5}
    rcells = cells_of(raw).merge(truth, on=["dataset", "row"])
    rcomp = pd.crosstab(rcells["cluster@1"], truth_label(rcells))
    by_site = {int(k) for k in rc["cluster"] if rc.set_index("cluster").loc[k, "max_share"] > 0.5
               and rcomp.loc[k].idxmax() != "Myofibroblast"}
    res.add("without integration, clusters made by a site are not eligible",
            not (by_site & set(rc.loc[rc["eligible"], "cluster"].astype(int))),
            f"clusters with > 50 % from one level of a key (not myofibroblasts): {sorted(by_site)}; eligible "
            f"{sorted(rc.loc[rc['eligible'], 'cluster'].astype(int))}; site-dominated by the quality report at "
            f"{q['chosen']:g}: {sorted(site_flag)}")
    # propose, review, accept
    pid = None
    if myo:
        p = PR.propose(cat, run["folder"], myo[0], "Myofibroblast", author="curator-a", hierarchy=rec.ref,
                       description="planted sub-type (S5)")
        pid = p.id
        ev = p.evidence
        need = ("stability", "dominance", "markers", "silhouette_vs_siblings", "donors", "technologies",
                "share_of_parent", "checks")
        complete = all(k in ev and ev[k] not in (None, [], {}) for k in need)
        top = [m["gene"] for m in ev["markers"][:5]]
        planted = set(T.genes()["marker:Myofibroblast"]) if "marker:Myofibroblast" in T.genes() else set()
        res.add("the proposal carries the complete evidence pack (stability, dominance, markers tested at donor "
                "level, separation, donors and technologies, share of the parent) and suggests a Cell Ontology term",
                complete and p.content["cl"].startswith("CL:") and (not planted or bool(set(top) & planted)),
                f"evidence keys {sorted(ev)}; top markers {top}; CL {p.content['cl']}; donors {ev['donors']}; "
                f"silhouette {ev['silhouette_vs_siblings']:.2f}")
        try:
            PR.accept(cat, p.id, reviewer="curator-a")
            own = False
        except ReviewError:
            own = True
        p2, new = PR.accept(cat, p.id, reviewer="reviewer-b", note="V&V")
        src = p.content["source"]
        maps = new.mapping_table()
        mapped = bool(((maps["source"] == src) & (maps["label"] == str(myo[0])) & (maps["to"] == "Myofibroblast")).any())
        res.add("the author cannot accept their own proposal; another reviewer's acceptance makes a new hierarchy "
                "version with the node and the cluster's mapping, and the proposal names it",
                own and new.version == rec.version + 1 and mapped and p2.outcome.get("hierarchy") == new.ref
                and new.parent == rec.ref,
                f"own acceptance refused: {own}; {rec.ref} → {new.ref} (change {new.change}); mapped: {mapped}")
        nr = a.run(spec(summary, name="vv-s5-myo", trajectories=[], hierarchy=new.ref, annotations=[src],
                        states={"Myofibroblast": {"node": "Myofibroblast"}, "Fibroblast": {"node": "Fibroblast"}}))
        rj = json.loads((Path(nr["folder"]) / "run.json").read_text(encoding="utf-8"))
        sm = pd.read_csv(Path(nr["folder"]) / "states.csv").astype(bool)
        inc = cells_of(nr)[f"cluster@{_quality(run)['chosen']:g}"].to_numpy() == myo[0]
        nc = cells_of(nr).merge(truth, on=["dataset", "row"], how="left")
        prec = float((truth_label(nc)[sm["Myofibroblast"].to_numpy()] == "Myofibroblast").mean())
        res.add("a node state on the new version finds the cluster's cells (and Fibroblast includes them); the run "
                f"names the version; ≥ {lim['uns13_precision']:.0%} of them planted myofibroblasts",
                rj.get("hierarchy") == new.ref and bool((sm["Myofibroblast"].to_numpy() == inc).all())
                and bool(sm.loc[sm["Myofibroblast"], "Fibroblast"].all()) and prec >= lim["uns13_precision"],
                f"run names {rj.get('hierarchy')!r}; {int(sm['Myofibroblast'].sum())} cells, {prec:.1%} planted "
                f"myofibroblasts")
    res.notes.append("Eligibility: stable across seeds and with donors left out (ARI ≥ 0.8), no key level over half "
                     "of the cells, found in ≥ 3 donors (≥ 5 cells each), silhouette against its siblings ≥ 0.1 with "
                     "≥ 1 marker raised ≥ 2-fold at q < 0.05 over donors, and under half of its parent's cells.")
    res.metrics.update({"myofibroblast": myo, "artefact": art, "eligible": sorted(el), "proposal": pid})
    return res


def uns14_markers(ctx: Context) -> Result:
    """VV-UNS-14 (E4.17): marker comparability records. Evidence for every pooled imaging marker
    across S5's two sites, with one planted marker that is specific at one site and not at the
    other; the author cannot adjudicate their own record; an analysis that requires records pools
    only accepted markers and lists the others with the reason."""
    import json
    from pathlib import Path

    from ...curation import ReviewError
    from ...unsupervised import Analyses
    from ...unsupervised import comparability as C
    res = Result()
    folder, cat, summary = _catalog(ctx, "e4m", technologies=("snrnaseq", "imaging"), ingest="imaging",
                                    noncomparable=True)
    ds = summary["imaging"]["datasets"]
    planted = summary["imaging"]["noncomparable"]["marker"]
    markers = [m for m in T.IMAGING_MARKERS if m not in T.IMAGING_ONLY_AT] + [planted]
    props, rows = {}, []
    for m in markers:
        p = C.propose(cat, ds, m, author="curator-a")
        props[m] = p
        rows.append({"marker": m, "min_r": p.evidence["min_r"], "max_type_difference": p.evidence["max_type_difference"],
                     "suggested": p.evidence["suggested"], "levels": len(p.evidence["levels"])})
    ev = pd.DataFrame(rows)
    res.tables["uns14_evidence"] = ev
    pr = ev.set_index("marker")
    others = pr.drop(index=planted)
    res.add("the planted non-comparable marker is shown as such by its evidence (its cell-type levels disagree "
            "between the sites); every other pooled marker's evidence suggests comparable",
            not bool(pr.at[planted, "suggested"]) and bool(others["suggested"].all()),
            f"{planted}: lowest type-profile r {pr.at[planted, 'min_r']:.2f}; others from "
            f"{others['min_r'].min():.2f} ({others['min_r'].idxmin()}); threshold {C.MIN_R}")
    try:
        C.adjudicate(cat, props["HNF4A"].id, "accepted", "curator-a")
        own = False
    except ReviewError:
        own = True
    res.add("a record cannot be adjudicated by its own author", own, f"refused: {own}")
    held = "ICAM1"          # left undecided: no accepted record
    for m, p in props.items():
        if m == held:
            continue
        C.adjudicate(cat, p.id, "accepted" if p.evidence["suggested"] else "rejected", "adjudicator-b",
                     note="by the evidence (V&V)")
    stt = C.status(cat)
    res.tables["uns14_records"] = stt
    a = Analyses(cat)
    base = tech_spec(summary, "imaging", "vv-s5-imaging-records", None, False,
                     cluster={"resolution": [0.2], "stability": {"seeds": 0, "repeats": 0}})
    spec_r = base.model_copy(update={"features": base.features.model_copy(update={"comparability": "records"})})
    run_r = a.run(spec_r)
    rj = json.loads((Path(run_r["folder"]) / "run.json").read_text(encoding="utf-8"))
    used = set(rj["feature_settings"]["columns"])
    excl = {e["feature"]: e["reason"] for e in rj["features_excluded"]}
    want = set(stt.loc[stt["status"] == "accepted", "marker"])
    run_a = a.run(base)
    used_a = set(json.loads((Path(run_a["folder"]) / "run.json").read_text(encoding="utf-8"))["feature_settings"]["columns"])
    res.add("requiring records, the analysis pools exactly the accepted markers; the rejected and the undecided are "
            "left out with the reason; without the requirement every shared marker is pooled",
            used == want & used_a and excl.get(planted) == "no accepted comparability record"
            and excl.get(held) == "no accepted comparability record" and {planted, held} <= used_a,
            f"pooled {len(used)} of {len(used_a)}; left out: "
            + "; ".join(f"{k} ({v})" for k, v in sorted(excl.items())))
    res.notes.append("The planted marker stains macrophages at the first site and every cell alike at the second "
                     "(an antibody that failed there). Its evidence is the agreement of the cell types' levels "
                     "between the sites after the feature space's normalisation.")
    res.metrics.update({"evidence": rows, "pooled": sorted(used), "excluded": excl})
    return res


def _peak_gb() -> float:
    """The most memory this process has held at once, in GB."""
    import sys
    if sys.platform == "win32":
        import ctypes
        from ctypes import wintypes

        class Counters(ctypes.Structure):                     # PROCESS_MEMORY_COUNTERS
            _fields_ = [("cb", wintypes.DWORD), ("PageFaultCount", wintypes.DWORD)] + [
                (k, ctypes.c_size_t) for k in (
                    "PeakWorkingSetSize", "WorkingSetSize", "QuotaPeakPagedPoolUsage", "QuotaPagedPoolUsage",
                    "QuotaPeakNonPagedPoolUsage", "QuotaNonPagedPoolUsage", "PagefileUsage", "PeakPagefileUsage")]
        kernel = ctypes.WinDLL("kernel32", use_last_error=True)
        kernel.GetCurrentProcess.restype = wintypes.HANDLE
        ask = kernel.K32GetProcessMemoryInfo
        ask.argtypes, ask.restype = [wintypes.HANDLE, ctypes.POINTER(Counters), wintypes.DWORD], wintypes.BOOL
        c = Counters(cb=ctypes.sizeof(Counters))
        if not ask(kernel.GetCurrentProcess(), ctypes.byref(c), c.cb):
            raise ctypes.WinError(ctypes.get_last_error())
        return c.PeakWorkingSetSize / 1024 ** 3
    import resource
    peak = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    return peak / 1024 ** (3 if sys.platform == "darwin" else 2)      # macOS gives bytes, Linux kB


def _scale_test(n, sketch, dims, types, batches, seed=0) -> dict:
    """Sketch and project `n` synthetic cells (Gaussian types with batch shifts, float32) through
    the same functions an analysis uses; time, peak memory and the projected clusters' ARI."""
    import time

    from sklearn.metrics import adjusted_rand_score

    from ...unsupervised import methods as M
    from ...unsupervised import sketch as SK
    rng = np.random.default_rng([seed, 10])
    centres = rng.normal(0, 3, (types, dims)).astype(np.float32)
    shifts = rng.normal(0, 1.0, (batches, dims)).astype(np.float32)
    truth = rng.integers(0, types, n).astype(np.int32)
    batch = rng.integers(0, batches, n).astype(np.int32)
    X = np.empty((n, dims), np.float32)
    for a in range(0, n, SK.CHUNK):
        b = min(a + SK.CHUNK, n)
        X[a:b] = centres[truth[a:b]] + shifts[batch[a:b]] + rng.normal(0, 1, (b - a, dims)).astype(np.float32)
    t0 = time.perf_counter()
    sk = SK.sketch_indices(batch, sketch, seed)
    Xs = X[sk].astype(float)
    Z = M.scale(Xs)
    P, load, _ = M.pca(Z, 10)
    keys = pd.DataFrame({"batch": batch[sk].astype(str)})
    H = M.harmony(P, keys, seed=seed)
    lab_s = M.leiden(M.graph_edges(M.knn(H, 15)), len(H), 0.1, seed)
    t_fit = time.perf_counter() - t0
    mu, sd = SK.scaling(Xs)
    Pa = SK.project_scores(X, mu, sd, Z.mean(0), load, scale=True)
    allkeys = pd.DataFrame({"batch": batch.astype(str)})
    Ha = Pa + SK.batch_shift(P, H, keys, allkeys)
    del Pa
    nn = SK.neighbours(H, Ha, 15)
    lab, conf = SK.vote(lab_s, nn)
    seconds = time.perf_counter() - t0
    peak = _peak_gb()
    sub = rng.choice(n, min(n, 1_000_000), replace=False)
    return {"cells": n, "sketch": len(sk), "seconds": seconds, "fit_seconds": t_fit, "peak_gb": peak,
            "ari": float(adjusted_rand_score(truth[sub], lab[sub])), "clusters": int(lab_s.max() + 1),
            "median_confidence": float(np.median(conf))}


def uns10_scale(ctx: Context) -> Result:
    """VV-UNS-10 (E4.0): the same spec, release and seed give identical results and every result
    names its version; a sketched analysis projects every cell and agrees with the full one; and
    sketch-and-project handles millions of cells per technology within the budget."""
    import json
    from pathlib import Path

    from scipy.stats import spearmanr
    from sklearn.metrics import adjusted_rand_score

    from ...unsupervised import Analyses
    res = Result()
    lim = ctx.limits
    folder, cat, summary, run, truth = setup(ctx)
    a = Analyses(cat)
    again = a.run(spec(summary))
    fa, fb = Path(run["folder"]), Path(again["folder"])
    same = (pd.read_parquet(fa / "cells.parquet").equals(pd.read_parquet(fb / "cells.parquet")) and _same(run, again))
    ea, eb = np.load(fa / "embedding.npz", allow_pickle=True), np.load(fb / "embedding.npz", allow_pickle=True)
    same &= all(np.array_equal(ea[k], eb[k]) for k in ("pca", "integrated", "loadings"))
    qa, qb = _quality(run), _quality(again)
    same &= qa == qb
    rj = json.loads((fb / "run.json").read_text(encoding="utf-8"))
    names = {"ref", "version", "spec_hash", "release", "seed", "datasets", "software"}
    hashed = all(d.get("objects") or d.get("counts") for d in rj["datasets"])
    res.add("the same spec, release and seed give identical results (cells, clusters, embedding, quality, states, "
            "trajectories); the run names its spec version, hash, release, seed, datasets (with their object "
            "tables' or counts' hashes) and software", same and names <= set(rj) and hashed and fa != fb,
            f"identical: {same}; {rj['ref']}, spec {rj['spec_hash'][:12]}, release {rj['release']}, "
            f"{len(rj['datasets'])} datasets hashed: {hashed}")
    # a sketched run of the same cells
    n_all = int(rj["cells"])
    n_sk = max(int(n_all * lim["uns10_sketch_share"]), 500)
    sk_spec = spec(summary, name="vv-s5-sketch", sketch={"cells": n_sk})
    s1, s2 = a.run(sk_spec), a.run(sk_spec)
    c1 = pd.read_parquet(Path(s1["folder"]) / "cells.parquet")
    c2 = pd.read_parquet(Path(s2["folder"]) / "cells.parquet")
    full = cells_of(run)
    q1 = _quality(s1)
    ch = f"cluster@{q1['chosen']:g}"
    ari = float(adjusted_rand_score(full["cluster"], c1[ch]))
    lab = truth_label(c1.merge(truth, on=["dataset", "row"], how="left"))
    from collections import Counter
    major = c1.assign(t=lab).groupby(ch)["t"].agg(lambda s: Counter(s).most_common(1)[0][0])
    acc = float((c1[ch].map(major).to_numpy() == lab)[~c1["sketched"].to_numpy()].mean())
    t1, _ = trajectory_of(s1, "pt")
    m = t1.merge(truth, on=["dataset", "row"])
    ok = m["s"].notna()
    rho_p = float(spearmanr(m.loc[ok & m["projected"], "pseudotime"], m.loc[ok & m["projected"], "s"]).statistic)
    res.add(f"a sketch of {n_sk} of {n_all} cells: every cell in the results, the same results twice; the projected "
            f"clusters agree with the full run (ARI ≥ {lim['uns10_ari']}) and ≥ {lim['uns10_accuracy']:.0%} of the "
            f"projected cells sit in their planted population's cluster; projected PT pseudotime Spearman ≥ "
            f"{lim['uns10_rho']}",
            len(c1) == n_all and c1.equals(c2) and ari >= lim["uns10_ari"] and acc >= lim["uns10_accuracy"]
            and rho_p >= lim["uns10_rho"],
            f"{len(c1)} cells ({int(c1['sketched'].sum())} sketched), identical twice: {c1.equals(c2)}; ARI {ari:.3f}; "
            f"projected cells in their population's cluster {acc:.1%}; projected pseudotime ρ {rho_p:.3f} over "
            f"{int((ok & m['projected']).sum())} cells; median projection confidence "
            f"{json.loads((Path(s1['folder']) / 'run.json').read_text())['sketch']['median_confidence']:.2f}")
    # scale: millions of cells
    sc = _scale_test(int(lim["uns10_cells"]), int(lim["uns10_sketch"]), 20, 8, 4)
    res.tables["uns10_scale"] = pd.DataFrame([sc])
    res.add(f"{sc['cells']:,} cells of one technology, sketched to {sc['sketch']:,} and projected, within "
            f"{lim['uns10_budget_s']:.0f} s and {lim['uns10_memory_gb']:g} GB, the projected clusters right "
            f"(ARI ≥ {lim['uns10_ari']})",
            sc["seconds"] <= lim["uns10_budget_s"] and sc["peak_gb"] <= lim["uns10_memory_gb"] and sc["ari"] >= lim["uns10_ari"],
            f"{sc['seconds']:.0f} s (fit on the sketch {sc['fit_seconds']:.0f} s), peak {sc['peak_gb']:.1f} GB, "
            f"ARI {sc['ari']:.3f}, {sc['clusters']} clusters, median confidence {sc['median_confidence']:.2f}")
    res.notes.append("The scale test uses synthetic cells in memory (Gaussian types with batch shifts) and the "
                     "same sketch, PCA, Harmony, Leiden and projection functions as an analysis; reading 5×10⁶ "
                     "cells from the stores is the I/O path's concern (M8.1). Runs go to SLURM (and a GPU node) "
                     "through `metaatlas analyses submit` (unsupervised.submit), with the same code.")
    res.metrics.update({"identical": same, "sketch_ari": ari, "sketch_accuracy": acc, "projected_rho": rho_p,
                        "scale": sc})
    return res


CHECKS = {"uns10_scale": uns10_scale, "uns14_markers": uns14_markers, "uns12_states": uns12_states, "uns13_proposals": uns13_proposals, "uns09_progression": uns09_progression, "uns07_correspondence": uns07_correspondence, "uns15_transfer": uns15_transfer, "uns08_domains": uns08_domains, "uns11_views": uns11_views, "uns06_cohorts": uns06_cohorts, "uns01_exact": uns01_exact, "uns02_integration": uns02_integration, "uns03_clusters": uns03_clusters,
          "uns04_flags": uns04_flags, "uns05_trajectories": uns05_trajectories}
