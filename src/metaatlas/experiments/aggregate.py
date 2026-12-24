"""From objects to units (task M4.4): composition and feature summaries per donor (or specimen,
region, dataset), computed with DuckDB over the object tables.

- composition: per unit and type, the count, the unit's total over the compared types, and the
  proportion; types a unit has no cells of are present with count 0.
- feature: per unit (and type), the number of cells with a value, their mean, median and
  standard deviation (cell-weighted across the unit's datasets), and the number of datasets.

The same summaries per dataset are kept too, for models with datasets nested in donors (M5).
"""
from __future__ import annotations

from pathlib import Path

import numpy as np
import pandas as pd

from .spec import Composition, Expression, Feature, Niche, Spatial

UNASSIGNED = "(unassigned)"


def _q(name):
    return '"' + str(name).replace('"', '""') + '"'


def _connect(objects_store, units: pd.DataFrame):
    con = objects_store.connect()
    con.register("units", units[["dataset_id", "unit"]])
    return con


def composition(objects_store, units: pd.DataFrame, comp: Composition, level="unit") -> pd.DataFrame:
    """Long table: unit, cell_type, count, total, proportion (level "dataset" groups by dataset)."""
    con = _connect(objects_store, units)
    key = "u.unit" if level == "unit" else "o.dataset_id"
    counts = con.sql(f"SELECT {key} AS unit, coalesce(o.{_q(comp.level)}, '{UNASSIGNED}') AS cell_type, "
                     "count(*) AS n FROM objects o JOIN units u ON o.dataset_id = u.dataset_id GROUP BY ALL").df()
    con.close()
    if comp.unassigned == "drop":
        counts = counts[counts["cell_type"] != UNASSIGNED]
    types = list(comp.types) if comp.types else sorted(counts["cell_type"].unique())
    counts = counts[counts["cell_type"].isin(types)]
    all_units = sorted(units["unit" if level == "unit" else "dataset_id"].unique())
    grid = pd.MultiIndex.from_product([all_units, types], names=["unit", "cell_type"])
    out = counts.groupby(["unit", "cell_type"])["n"].sum().reindex(grid, fill_value=0).reset_index(name="count")
    out["count"] = out["count"].astype("int64")
    out["total"] = out.groupby("unit")["count"].transform("sum")
    out["proportion"] = out["count"] / out["total"].where(out["total"] > 0)
    return out


def niche_run(objects_store, src) -> tuple[Path, pd.DataFrame]:
    """The integration run a `NicheSource` names (default: its latest with niches) and its
    niche_windows.csv."""
    root = Path(objects_store.root).parent / "integrations" / src.integration
    if src.run:
        folder = root / src.run
    else:
        runs = sorted(p for p in root.glob("*") if (p / "niche_windows.csv").exists()) if root.exists() else []
        if not runs:
            raise ValueError(f"integration {src.integration!r} has no run with niches")
        folder = runs[-1]
    if not (folder / "niche_windows.csv").exists():
        raise ValueError(f"integration {src.integration!r}: run {folder.name} has no niches")
    return folder, pd.read_csv(folder / "niche_windows.csv", dtype={"barcode": str})


def _interior(w: pd.DataFrame) -> np.ndarray:
    """Which windows have a niche, and only neighbours (within 1.5 × the spacing) with the same one."""
    from scipy.spatial import cKDTree
    niche = w["niche"].to_numpy(object)
    out = np.zeros(len(w), bool)
    slab = w["slab"].fillna(-1).to_numpy() if "slab" in w.columns else np.zeros(len(w))
    for s in np.unique(slab):
        i = np.flatnonzero(slab == s)
        xy = w[["x", "y"]].to_numpy(float)[i]
        if len(i) < 2:
            continue
        tree = cKDTree(xy)
        reach = 1.5 * float(np.median(tree.query(xy, k=2)[0][:, 1]))
        for a, near in enumerate(tree.query_ball_point(xy, reach)):
            out[i[a]] = len(near) > 1 and all(niche[i[b]] == niche[i[a]] for b in near)
    return out


def niche_labels(frame: pd.DataFrame, windows: pd.DataFrame, dataset, modality=None, interior=False) -> np.ndarray:
    """Each object's niche (None where it has none): a spot's own (by barcode), else the niche
    of the nearest window centre within 1.5 × the windows' spacing. With `interior`, objects of
    windows next to another niche have none."""
    from scipy.spatial import cKDTree
    w = windows[windows["dataset"] == dataset]
    mods = w["modality"].astype(str)
    w = w[mods == modality] if modality else w[~mods.str.endswith(":corrected")]
    out = np.full(len(frame), None, dtype=object)
    if w.empty:
        return out
    if interior:
        w = w.assign(niche=w["niche"].astype(object).where(_interior(w), None))
    if "spots: barcode" in frame.columns and "barcode" in w.columns and w["barcode"].notna().any():
        m = dict(zip(w["barcode"].astype(str), w["niche"], strict=False))
        return frame["spots: barcode"].astype(str).map(m).astype(object).where(lambda x: x.notna(), None).to_numpy()
    c = w[["x", "y"]].to_numpy(float)
    xy = frame[["centroid_x_um", "centroid_y_um"]].to_numpy(float)
    if len(c) > 1:
        sp, _ = cKDTree(c).query(c, k=2)
        reach = 1.5 * float(np.median(sp[:, 1]))
    else:
        reach = np.inf
    d, i = cKDTree(c).query(xy)
    lab = w["niche"].to_numpy(object)[i]
    lab[d > reach] = None
    return lab


def _feature_by_niche(objects_store, units, feat, level):
    _, win = niche_run(objects_store, feat.niches)
    rows = []
    for ds, unit in sorted(zip(units["dataset_id"], units["unit"], strict=True)):
        frame = objects_store.read(ds)
        if feat.name not in frame.columns:
            continue
        lab = niche_labels(frame, win, ds, feat.niches.modality, feat.niches.interior)
        rows.append(pd.DataFrame({"unit": unit if level == "unit" else ds, "dataset_id": ds, "cell_type": lab,
                                  "x": pd.to_numeric(frame[feat.name], errors="coerce").to_numpy(float)}))
    cols = ["unit", "cell_type", "n_cells", "mean", "median", "sd", "n_datasets"]
    if not rows:
        raise ValueError(f"no object table has a column {feat.name!r}")
    t = pd.concat(rows, ignore_index=True).dropna(subset=["cell_type", "x"])
    g = t.groupby(["unit", "cell_type"])
    out = pd.DataFrame({"n_cells": g["x"].count(), "mean": g["x"].mean(), "median": g["x"].median(),
                        "sd": g["x"].std(), "n_datasets": g["dataset_id"].nunique()}).reset_index()
    if feat.types:
        out = out[out["cell_type"].isin(feat.types)]
    out = out[cols]
    out.insert(0, "feature", feat.name)
    return out.reset_index(drop=True)


def feature(objects_store, units: pd.DataFrame, feat: Feature, level="unit") -> pd.DataFrame:
    """unit, [cell_type], n_cells, mean, median, sd, n_datasets. With `by: niche`, cell_type is
    the object's niche (E3.7, niche protein profiles)."""
    if feat.by == "niche":
        return _feature_by_niche(objects_store, units, feat, level)
    con = _connect(objects_store, units)
    cols = {r[0] for r in con.sql("DESCRIBE objects").fetchall()}
    if feat.name not in cols:
        con.close()
        raise ValueError(f"no object table has a column {feat.name!r}")
    key = "u.unit" if level == "unit" else "o.dataset_id"
    by = f", o.{_q(feat.by)} AS cell_type" if feat.by else ""
    group = "1, 2" if feat.by else "1"
    x = f"o.{_q(feat.name)}"
    sql = (f"SELECT {key} AS unit{by}, count({x}) AS n_cells, avg({x}) AS mean, median({x}) AS median, "
           f"stddev_samp({x}) AS sd, count(DISTINCT o.dataset_id) AS n_datasets "
           f"FROM objects o JOIN units u ON o.dataset_id = u.dataset_id WHERE {x} IS NOT NULL GROUP BY {group} "
           f"ORDER BY {group}")
    out = con.sql(sql).df()
    con.close()
    if feat.by and feat.types:
        out = out[out["cell_type"].isin(feat.types)]
    out.insert(0, "feature", feat.name)
    return out.reset_index(drop=True)


def spatial(objects_store, units: pd.DataFrame, sp: Spatial, seed=0) -> tuple[pd.DataFrame, pd.DataFrame]:
    """Per dataset: neighbourhood enrichment z (stats.spatial); per unit: the mean z of its
    datasets weighted by their number of `from` cells. Returns (unit table, dataset table)."""
    from ..stats.spatial import dataset_table
    rows = []
    if sp.source == "spots":
        from pathlib import Path

        from ..deconvolution import DeconvolutionStore
        from ..stats.spot_spatial import dataset_enrichment
        dst = DeconvolutionStore(Path(objects_store.root).parent / "deconvolution")
    for i, (ds, unit) in enumerate(sorted(zip(units["dataset_id"], units["unit"], strict=True))):
        if sp.source == "spots":
            if dst.meta(ds, sp.result) is None:      # not a Visium dataset, or not deconvolved this way
                continue
            e = dataset_enrichment(dst, objects_store, ds, sp.result, sp.radius_um, sp.permutations, seed + i,
                                   types=[sp.from_, sp.to])
            e = e[(e["from"] == sp.from_) & (e["to"] == sp.to)].iloc[0]
            r = {"n_from": float(e["mass_from"]), "n_to": np.nan, "observed": e["observed"],
                 "expected": e["expected"], "z": e["z"]}
        else:
            frame = objects_store.read(ds)
            r = dataset_table(frame, sp.from_, sp.to, sp.radius_um, sp.permutations, seed + i, sp.level)
        rows.append({"unit": ds, "parent_unit": unit, "from": sp.from_, "to": sp.to, "radius_um": sp.radius_um, **r})
    d = pd.DataFrame(rows, columns=["unit", "parent_unit", "from", "to", "radius_um", "n_from", "n_to", "observed",
                                    "expected", "z"])
    ok = d.dropna(subset=["z"])
    u = (ok.assign(w=ok["n_from"], wz=ok["z"] * ok["n_from"]).groupby("parent_unit")
         .agg(z=("wz", "sum"), w=("w", "sum"), n_datasets=("unit", "count")).reset_index())
    u["z"] = u["z"] / u["w"]
    u = u.rename(columns={"parent_unit": "unit", "w": "n_from"})
    u.insert(1, "from", sp.from_)
    u.insert(2, "to", sp.to)
    return u, d


def autocorrelation(objects_store, units: pd.DataFrame, ac) -> tuple[pd.DataFrame, pd.DataFrame]:
    """Moran's I of genes per Visium dataset (stats.spot_spatial), and per unit the mean over
    its datasets weighted by their spots. Datasets without counts or spot positions are left
    out. Returns (unit table: unit, gene, I, n_spots, n_datasets; dataset table)."""
    from pathlib import Path

    from ..expression import ExpressionStore
    from ..stats.spot_spatial import dataset_moran
    es = ExpressionStore(Path(objects_store.root).parent / "expression")
    parts = []
    for ds, unit in sorted(zip(units["dataset_id"], units["unit"], strict=True)):
        if not es.has(ds):
            continue
        o = objects_store.read(ds)
        if "spots: barcode" not in o.columns:
            continue
        m = dataset_moran(es, objects_store, ds, ac.genes, ac.radius_um)
        parts.append(m.assign(dataset=ds, unit=unit, radius_um=ac.radius_um))
    cols = ["dataset", "unit", "gene", "I", "expected", "sd", "z", "p", "n", "radius_um"]
    d = pd.concat(parts, ignore_index=True)[cols] if parts else pd.DataFrame(columns=cols)
    ok = d.dropna(subset=["I"])
    u = (ok.assign(wI=ok["I"] * ok["n"]).groupby(["unit", "gene"])
         .agg(wI=("wI", "sum"), n_spots=("n", "sum"), n_datasets=("dataset", "count")).reset_index())
    u["I"] = u["wI"] / u["n_spots"]
    return u[["unit", "gene", "I", "n_spots", "n_datasets"]], d


def expression(objects_store, units: pd.DataFrame, ex: Expression) -> tuple[pd.DataFrame, pd.DataFrame, list[str]]:
    """Pseudobulk counts per unit × cell type × gene (all genes), from the expression store
    beside the object store. Returns (pseudobulk, coverage, notes).

    A unit with several datasets has a gene only if all its datasets with counts measure it;
    otherwise the gene is missing for that unit (never a sum over part of its cells).
    `coverage` lists, for each requested gene, every dataset and whether it measures it."""
    from pathlib import Path

    from ..expression import ExpressionStore
    es = ExpressionStore(Path(objects_store.root).parent / "expression")
    notes, cells = [], []
    with_counts = [d for d in sorted(units["dataset_id"]) if es.has(d)]
    without = sorted(set(units["dataset_id"]) - set(with_counts))
    if without:
        notes.append(f"{len(without)} dataset(s) have no counts in the expression store and are not used: "
                     + ", ".join(without[:10]) + (" …" if len(without) > 10 else ""))
    unit_of = dict(zip(units["dataset_id"], units["unit"], strict=True))
    win = niche_run(objects_store, ex.niches)[1] if ex.by == "niche" else None
    for ds in with_counts:
        frame = objects_store.read(ds)
        if win is not None:            # E3.7: niche pseudobulk, each spot (or cell) under its niche
            lab = pd.Series(niche_labels(frame, win, ds, ex.niches.modality, ex.niches.interior), dtype=object)
        elif ex.by not in frame.columns:
            raise ValueError(f"{ds}: the object table has no column {ex.by!r}")
        else:
            lab = frame[ex.by]
        keep = lab.notna().to_numpy()
        cells.append(pd.DataFrame({"dataset_id": ds, "row": range(len(frame)), "unit": unit_of[ds],
                                   "cell_type": lab.astype(object).to_numpy()})[keep])
    cols = ["unit", "cell_type", "gene", "counts", "n_cells", "library_size", "datasets"]
    if not cells:
        return pd.DataFrame(columns=cols), pd.DataFrame(columns=["gene", "dataset", "unit", "measured"]), notes
    cells = pd.concat(cells, ignore_index=True)
    if ex.types:
        cells = cells[cells["cell_type"].isin(ex.types)]
    pb = es.pseudobulk(cells)
    # genes measured by only some of a unit's datasets: missing for that unit
    # (against the datasets with cells of that type: a type, or niche, absent from a section is no gap)
    n_ds = cells.astype({"unit": str, "cell_type": str}).groupby(["unit", "cell_type"])["dataset_id"].nunique()
    key = pd.MultiIndex.from_arrays([pb["unit"].astype(str), pb["cell_type"].astype(str)])
    partial = pb["datasets"].to_numpy() < n_ds.reindex(key).to_numpy()
    if partial.any():
        pb.loc[partial, ["counts", "library_size"]] = float("nan")
        notes.append(f"{int(partial.sum())} unit × type × gene value(s) set missing: not all of the unit's "
                     "datasets measure the gene")
    measured = {d: es.measured(d) for d in with_counts}
    genes = ex.genes if ex.genes is not None else []
    cov = pd.DataFrame([{"gene": g, "dataset": d, "unit": unit_of[d], "measured": g in measured[d]}
                        for g in genes for d in with_counts], columns=["gene", "dataset", "unit", "measured"])
    return pb[cols].reset_index(drop=True), cov, notes


def niche(objects_store, units: pd.DataFrame, nc: Niche, registry, level="unit") -> tuple[pd.DataFrame, pd.DataFrame]:
    """Niche counts per unit (E3.7): unit, cell_type (the niche), count (windows), total,
    proportion, definition; and the windows (dataset, unit, window, niche, confidence)."""
    from ..integrate import niches as N
    from ..integrate.neighbourhoods import WindowSpec
    d = registry.get(nc.definition)
    spec = WindowSpec(**nc.window)
    parts = []
    for ds, unit in sorted(zip(units["dataset_id"], units["unit"], strict=True)):
        w = N.dataset_windows(objects_store.read(ds), spec, column=nc.level)
        if w.empty:
            continue
        a = N.assign(d, w, None, rule=nc.rule)
        parts.append(a.assign(dataset=ds, unit=unit if level == "unit" else ds))
    cols = ["dataset", "unit", "window", "cells", "niche", "confidence", "definition"]
    aw = pd.concat(parts, ignore_index=True) if parts else pd.DataFrame(columns=cols)
    ab = N.abundance(aw.assign(modality=""), d, by=["unit"])
    names = list(nc.niches) if nc.niches else list(d.names)
    ab = ab[ab["niche"].isin(names)].copy()
    ab["total"] = ab.groupby("unit")["windows"].transform("sum")
    ab["proportion"] = ab["windows"] / ab["total"].where(ab["total"] > 0)
    out = ab.rename(columns={"niche": "cell_type", "windows": "count"})[
        ["unit", "cell_type", "count", "total", "proportion", "definition"]]
    return out.reset_index(drop=True), aw[cols]


def analysis_run(objects_store, analysis: str, run: str | None = None):
    """The folder of an unsupervised analysis run (E4) in the store beside the object store:
    `run`, or the latest run of `analysis` (name, or name@version: its latest run of that version)."""
    import json
    root = Path(objects_store.root).parent / "analyses"
    name, _, version = analysis.partition("@")
    runs = root / name / "runs"
    if run:
        f = runs / run
        if not (f / "run.json").exists():
            raise ValueError(f"no run {run!r} of analysis {name!r}")
        return f
    cands = []
    for rj in sorted(runs.glob("*/run.json")) if runs.exists() else []:
        r = json.loads(rj.read_text(encoding="utf-8"))
        if not version or int(version) == r["version"]:
            cands.append((r["finished"], rj.parent.name, rj.parent))
    if not cands:
        raise ValueError(f"analysis {analysis!r} has no run (metaatlas analyses run)")
    return max(cands)[2]


def clusters(objects_store, units: pd.DataFrame, cl) -> tuple[pd.DataFrame, list[str]]:
    """Cluster counts per unit (E4.11), in the composition table's shape (unit, cell_type, count,
    total, proportion) with the analysis run named; and notes."""
    import json
    f = analysis_run(objects_store, cl.analysis, cl.run)
    if getattr(cl, "of", "clusters") == "domains":
        return _domains(f, units, cl)
    q = json.loads((f / "quality.json").read_text(encoding="utf-8"))
    res = q["chosen"] if cl.resolution is None else cl.resolution
    cells = pd.read_parquet(f / "cells.parquet")
    col = f"cluster@{res:g}"
    if col not in cells.columns:
        raise ValueError(f"run {f.name} has no clustering at resolution {res:g}")
    unit_of = dict(zip(units["dataset_id"], units["unit"], strict=True))
    notes = []
    missing = sorted(set(unit_of) - set(cells["dataset"]))
    if missing:
        notes.append(f"{len(missing)} dataset(s) are not in analysis run {f.name}: " + ", ".join(missing[:10]))
    c = cells[cells["dataset"].isin(unit_of)].assign(unit=lambda d: d["dataset"].map(unit_of))
    names = sorted(set(cells[col].tolist())) if cl.clusters is None else list(cl.clusters)
    tab = (c[c[col].isin(names)].groupby(["unit", col]).size().unstack(fill_value=0)
           .reindex(columns=names, fill_value=0))
    out = tab.stack().rename("count").reset_index().rename(columns={col: "cluster"})
    out["cell_type"] = "cluster " + out["cluster"].astype(str)
    out["total"] = out.groupby("unit")["count"].transform("sum")
    out["proportion"] = out["count"] / out["total"].where(out["total"] > 0)
    out["analysis_run"] = f"{f.parent.parent.name}/{f.name}"
    out["resolution"] = res
    return out[["unit", "cell_type", "count", "total", "proportion", "analysis_run", "resolution"]], notes


def _domains(f, units, cl) -> tuple[pd.DataFrame, list[str]]:
    """Expected spots per unit and domain (E4.7): the sums of the spots' domain probabilities."""
    path = f / "domains.parquet"
    if not path.exists():
        raise ValueError(f"run {f.name} has no spatial domains (the analysis needs a `domains:` block)")
    t = pd.read_parquet(path)
    unit_of = dict(zip(units["dataset_id"], units["unit"], strict=True))
    notes = []
    missing = sorted(set(unit_of) - set(t["dataset"]))
    if missing:
        notes.append(f"{len(missing)} dataset(s) are not in analysis run {f.name}: " + ", ".join(missing[:10]))
    t = t[t["dataset"].isin(unit_of)].assign(unit=lambda d: d["dataset"].map(unit_of))
    ks = sorted(int(c[2:]) for c in t.columns if c.startswith("p_") and c[2:].isdigit())
    names = ks if cl.clusters is None else [k for k in cl.clusters if k in ks]
    tab = t.groupby("unit")[[f"p_{k}" for k in names]].sum()
    tab.columns = names
    out = tab.stack().rename("count").reset_index().rename(columns={"level_1": "cluster"})
    out.columns = ["unit", "cluster", "count"]
    out["cell_type"] = "domain " + out["cluster"].astype(str)
    out["total"] = out.groupby("unit")["count"].transform("sum")
    out["proportion"] = out["count"] / out["total"].where(out["total"] > 0)
    out["analysis_run"] = f"{f.parent.parent.name}/{f.name}"
    out["resolution"] = np.nan
    notes.append("domain counts are expected spots (sums of probabilities), not whole numbers")
    return out[["unit", "cell_type", "count", "total", "proportion", "analysis_run", "resolution"]], notes


def progression(objects_store, units: pd.DataFrame, pg) -> tuple[pd.DataFrame, pd.DataFrame, list[str]]:
    """Per unit (E4.11): `mean pseudotime` of its cells in the trajectory, and for Slingshot the
    share of its cells on each declared end's lineage among those past the trunk (the cells
    whose main lineage ends in a declared end state). Returns (unit table: unit, measure, value,
    cells; the cells: dataset, row, unit, pseudotime, lineage; notes)."""
    import json
    f = analysis_run(objects_store, pg.analysis, pg.run)
    tp = f / f"trajectory_{pg.trajectory}.parquet"
    if not tp.exists():
        raise ValueError(f"run {f.name} has no trajectory {pg.trajectory!r}")
    t = pd.read_parquet(tp)
    info = json.loads((f / f"trajectory_{pg.trajectory}.json").read_text(encoding="utf-8"))
    from ..unsupervised.progression import donor_progression
    unit_of = dict(zip(units["dataset_id"], units["unit"], strict=True))
    t = t[t["dataset"].isin(unit_of) & t["pseudotime"].notna()].assign(unit=lambda d: d["dataset"].map(unit_of))
    out, notes = donor_progression(t, info, min_cells=pg.min_cells)
    few = set(t["unit"]) - set(out["unit"])
    t = t[~t["unit"].isin(few)]
    out["analysis_run"] = f"{f.parent.parent.name}/{f.name}"
    cells = t[["dataset", "row", "unit", "pseudotime", "lineage"]].copy()
    return out, cells, notes


def along_pseudotime(objects_store, units: pd.DataFrame, ap) -> tuple[pd.DataFrame, list[str]]:
    """Pseudobulk per unit × pseudotime bin (E4.11): unit, bin, centre (the cells' mean
    pseudotime), gene, count, library (all counts of the bin's cells), cells, analysis_run."""
    import json

    from ..expression import GENE_TYPE, ExpressionStore
    f = analysis_run(objects_store, ap.analysis, ap.run)
    tp = f / f"trajectory_{ap.trajectory}.parquet"
    if not tp.exists():
        raise ValueError(f"run {f.name} has no trajectory {ap.trajectory!r}")
    t = pd.read_parquet(tp)
    info = json.loads((f / f"trajectory_{ap.trajectory}.json").read_text(encoding="utf-8"))
    notes = []
    if ap.lineage:
        lin = (info.get("lineage_of_end") or {}).get(ap.lineage)
        if lin is None:
            raise ValueError(f"trajectory {ap.trajectory!r} has no lineage ending in {ap.lineage!r}")
        w = f"weight_{lin}"
        t = t[t[w] >= 0.5].assign(pseudotime=t[f"pseudotime_{lin}"] / max(t[f"pseudotime_{lin}"].max(), 1e-12))
    unit_of = dict(zip(units["dataset_id"], units["unit"], strict=True))
    t = t[t["dataset"].isin(unit_of) & t["pseudotime"].notna()].copy()
    t["unit"] = t["dataset"].map(unit_of)
    t["bin"] = np.minimum((t["pseudotime"].clip(0, 1) * ap.bins).astype(int), ap.bins - 1)
    es = ExpressionStore(Path(objects_store.root).parent / "expression")
    parts = []
    for ds, cells in t.groupby("dataset"):
        if not es.has(ds):
            notes.append(f"{ds}: no counts in the expression store")
            continue
        feats = es.features(ds)
        names = [n for n, ty in zip(feats["name"], feats["type"], strict=True) if ty == GENE_TYPE]
        cols = [j for j, ty in enumerate(feats["type"]) if ty == GENE_TYPE]
        want = ap.genes or names
        have = [g for g in want if g in set(names)]
        m = es.matrix(ds).tocsr()[:, cols]
        lib = np.asarray(m.sum(1)).ravel()
        pos = {g: j for j, g in enumerate(names)}
        sub = m[:, [pos[g] for g in have]]
        for b, g in cells.groupby("bin"):
            rows = g["row"].to_numpy()
            parts.append(pd.DataFrame({"unit": g["unit"].iloc[0], "dataset": ds, "bin": int(b),
                                       "psum": float(g["pseudotime"].sum()), "gene": have,
                                       "count": np.asarray(sub[rows].sum(0)).ravel(),
                                       "library": float(lib[rows].sum()), "cells": len(rows)}))
    cols = ["unit", "bin", "centre", "gene", "count", "library", "cells", "analysis_run"]
    if not parts:
        return pd.DataFrame(columns=cols), notes
    d = pd.concat(parts, ignore_index=True)
    out = d.groupby(["unit", "bin", "gene"], as_index=False).agg(
        count=("count", "sum"), library=("library", "sum"), cells=("cells", "sum"), psum=("psum", "sum"))
    out["centre"] = out["psum"] / out["cells"]
    out["analysis_run"] = f"{f.parent.parent.name}/{f.name}"
    missing = sorted(set(ap.genes) - set(out["gene"]))
    if missing:
        notes.append(f"genes measured in no dataset: {', '.join(missing[:10])}")
    return out[cols], notes


def _curve(x, df) -> np.ndarray:
    """A cubic spline basis over x without its constant: `df` columns (a polynomial below 4)."""
    from scipy.interpolate import BSpline
    if df < 4 or x.max() <= x.min():
        return np.column_stack([(x - x.mean()) ** k for k in range(1, max(df, 1) + 1)])
    knots = np.quantile(x, np.linspace(0, 1, df - 1))
    return BSpline.design_matrix(x, np.r_[[knots[0]] * 3, knots, [knots[-1]] * 3], 3).toarray()[:, 1:]


def pseudotime_slopes(table: pd.DataFrame, min_cells=10, min_bins=3) -> pd.DataFrame:
    """Per unit and gene: how the unit's log CPM (count + 0.5 over library + 1) departs from the
    curve all units share, as a slope over the bins' centres, weighted by cells.

    The shared curve is a smooth function of pseudotime (a cubic spline with 4 degrees of freedom,
    fewer with fewer than 5 bins), fitted together with a level per unit. Two simpler ways give
    false differences between groups placed differently along pseudotime, for a gene whose curve is
    not a line. A slope through a unit's own values follows the part of the curve it covers. Taking
    off each bin's mean over units ignores where in the bin a unit's cells are, and mixes the
    units' levels in when not every unit has cells in every bin.

    Bins with fewer than `min_cells` cells are left out, and a unit with fewer than `min_bins` bins
    has no slope. Returns unit, gene, slope, bins, cells."""
    d = table[table["cells"] >= min_cells]
    cols = ["unit", "gene", "slope", "bins", "cells"]
    if d.empty:
        return pd.DataFrame(columns=cols)
    d = d.assign(y=np.log2((d["count"] + 0.5) / (d["library"] + 1.0) * 1e6))
    # a unit with too few bins says nothing about its slope, and is no part of the curve either
    d = d[d.groupby(["unit", "gene"])["bin"].transform("size") >= min_bins]
    if d.empty:
        return pd.DataFrame(columns=cols)
    Y = d.pivot(index=["unit", "bin"], columns="gene", values="y")
    at = d.drop_duplicates(["unit", "bin"]).set_index(["unit", "bin"]).loc[Y.index]
    measured = Y.notna()
    parts = []
    # genes measured in the same units and bins are fitted together
    for _, genes in measured.T.groupby([measured.T[c] for c in measured.T.columns]).groups.items():
        rows = measured[genes[0]].to_numpy()
        y, x, w = Y.loc[rows, genes].to_numpy(float), at["centre"].to_numpy(float)[rows], at["cells"].to_numpy(float)[rows]
        code, names = pd.factorize(Y.index.get_level_values("unit")[rows])
        level = np.eye(len(names))[code]
        X = np.hstack([level, _curve(x, min(4, at.index.get_level_values("bin")[rows].nunique() - 1))])
        s = np.sqrt(w)[:, None]
        left = y - X @ np.linalg.lstsq(X * s, y * s, rcond=None)[0]
        dx = x - ((level.T @ (w * x)) / (level.T @ w))[code]
        sxx = level.T @ (w * dx ** 2)
        with np.errstate(invalid="ignore", divide="ignore"):
            slope = (level.T @ ((w * dx)[:, None] * left)) / sxx[:, None]
        got = pd.DataFrame(slope, index=names, columns=genes)[sxx > 0]
        one = got.rename_axis(index="unit", columns="gene").stack().rename("slope").reset_index()
        one["bins"] = one["unit"].map(dict(zip(names, level.sum(0).astype(int), strict=True)))
        one["cells"] = one["unit"].map(dict(zip(names, (level.T @ w).astype(int), strict=True)))
        parts.append(one)
    return pd.concat(parts, ignore_index=True)[cols].sort_values(["unit", "gene"], ignore_index=True)
