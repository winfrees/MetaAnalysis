"""The data behind the single-cell and spatial views (extension E2, step 1): no Qt, used by the
service (`metaatlas.service.local`) and so by the desktop and a future web client alike.

- `points_or_bins`: cells (or spots) as points, or binned on a square grid above a limit, with
  each bin's cells and its mean value or most common label; `bin_members` lists the cells of
  one bin (drill-down, VV-VIZ-02).
- `select_cells`: the cells of a selection of datasets with their donor, group and type. Types
  are the datasets' own labels, or atlas types at a hierarchy depth through an integration
  run's hierarchy and mappings.
- `gene_values`: per cell, a gene's normalised expression, log1p(count / library × 10⁴)
  (library = the cell's total gene counts in its dataset), and whether it was detected. A
  dataset that does not measure the gene gives missing values, never 0 (decision D17).
- `dotplot`, `heatmap`, `violin`, `qc_distributions`: the aggregates of the views.

Cells show the spread. **Donors are the replicates**: the violin carries one mean per donor,
and its test is the pseudobulk model (E1.6), never a test on cells.
"""
from __future__ import annotations

from pathlib import Path

import numpy as np
import pandas as pd

UNMAPPED = "(unmapped)"


# ---- points and bins ----------------------------------------------------------------------


def grid(x, y, bins):
    """The square grid of a binned view: (x0, y0, size)."""
    ok = np.isfinite(x) & np.isfinite(y)
    x0, x1, y0, y1 = x[ok].min(), x[ok].max(), y[ok].min(), y[ok].max()
    size = max(x1 - x0, y1 - y0) / max(2, int(bins)) or 1.0
    return float(x0), float(y0), float(size)


def _cell_bins(x, y, g):
    x0, y0, size = g
    return np.floor((x - x0) / size).astype(int), np.floor((y - y0) / size).astype(int)


def points_or_bins(x, y, v, kind, max_points=50000, bins=200, ids=None):
    """Rows for a scatter view. Up to `max_points` cells: one row per cell (x, y, value[, id]).
    Above: one row per occupied bin (x, y at its centre, ix, iy, cells, value = mean or most
    common label; between equally common labels, the first in sorted order). Returns (rows,
    mode, grid or None)."""
    x, y = np.asarray(x, float), np.asarray(y, float)
    ok = np.isfinite(x) & np.isfinite(y)
    if ok.sum() <= max(1, int(max_points)):
        rows = [{"x": float(a), "y": float(b), "value": (None if (kind == "quantitative" and not np.isfinite(c))
                                                           else float(c) if kind == "quantitative" else c)}
                for a, b, c in zip(x[ok], y[ok], np.asarray(v)[ok], strict=True)]
        if ids is not None:
            for r, i in zip(rows, np.asarray(ids)[ok], strict=True):
                r["id"] = str(i)
        return rows, "points", None
    g = grid(x, y, bins)
    ix, iy = _cell_bins(x[ok], y[ok], g)
    frame = pd.DataFrame({"ix": ix, "iy": iy, "v": np.asarray(v)[ok]})
    if kind == "quantitative":
        agg = frame.groupby(["ix", "iy"])["v"].agg(["size", "mean"]).reset_index()
        vals = agg["mean"].to_numpy(float)
    else:   # each bin's most common label (ties: the first in sorted order), vectorised for 10⁶ cells
        n = frame.groupby(["ix", "iy", "v"], sort=True).size().reset_index(name="n")
        n = n.sort_values(["ix", "iy", "n"], ascending=[True, True, False], kind="stable")
        agg = n.drop_duplicates(["ix", "iy"])[["ix", "iy", "v"]].merge(
            frame.groupby(["ix", "iy"]).size().reset_index(name="size"), on=["ix", "iy"])
        vals = agg["v"].to_numpy()
    x0, y0, size = g
    rows = [{"x": float(x0 + (a + 0.5) * size), "y": float(y0 + (b + 0.5) * size), "ix": int(a), "iy": int(b),
             "cells": int(c), "value": (float(val) if kind == "quantitative" and np.isfinite(val)
                                        else None if kind == "quantitative" else val)}
            for a, b, c, val in zip(agg["ix"], agg["iy"], agg["size"], vals, strict=True)]
    return rows, f"bins of {size:.3g}", g


def bin_members(x, y, ix, iy, bins):
    """Indices of the cells in bin (ix, iy) of the grid `points_or_bins` used."""
    x, y = np.asarray(x, float), np.asarray(y, float)
    g = grid(x, y, bins)
    cx, cy = _cell_bins(x, y, g)
    return np.flatnonzero((cx == ix) & (cy == iy) & np.isfinite(x) & np.isfinite(y))


# ---- cells of a selection -------------------------------------------------------------------


def integration_types(store_dir, name, run):
    """(hierarchy, mappings) of an integration run, to map labels onto atlas types."""
    import yaml

    from .integrate.hierarchy import Hierarchy, build_mappings
    folder = Path(store_dir) / "integrations" / name / run
    if not (folder / "integration.yaml").exists():
        raise KeyError(f"no integration run {name}/{run}")
    spec = yaml.safe_load((folder / "integration.yaml").read_text(encoding="utf-8"))
    h = Hierarchy.build(spec["hierarchy"]["nodes"])
    return h, build_mappings(spec["hierarchy"]["mappings"], h)


def select_cells(catalog, datasets, by="cell_type", hierarchy=None, depth=None, groups=None):
    """The cells of `datasets` that have counts: dataset_id, row, donor, group, type. `groups`:
    donor -> group (e.g. its cohort); donors without one are left out when it is given."""
    from .expression import ExpressionStore
    from .integrate.hierarchy import apply
    from .objects import ObjectStore
    es, store = ExpressionStore.of(catalog), ObjectStore.of(catalog)
    view = catalog.datasets().set_index("id")
    out, notes = [], []
    for ds in datasets:
        if not es.has(ds):
            notes.append(f"{ds}: no counts in the expression store")
            continue
        frame = store.read(ds)
        if hierarchy is not None:
            h, maps = hierarchy
            mapped, _ = apply(frame, maps, h)
            t = mapped["atlas_type"].map(lambda a, h=h: h.at_depth(a, depth) if (a in h.nodes and depth) else a)
        else:
            t = frame[by].astype(object) if by in frame.columns else pd.Series([None] * len(frame))
        donor = view.loc[ds, "donor"] if ds in view.index else None
        part = pd.DataFrame({"dataset_id": ds, "row": np.arange(len(frame)), "donor": donor,
                             "type": t.fillna("(none)").astype(str).to_numpy()})
        part["group"] = (groups or {}).get(donor) if groups is not None else None
        if groups is not None and part["group"].isna().all():
            continue
        out.append(part)
    cells = pd.concat(out, ignore_index=True) if out else pd.DataFrame(
        columns=["dataset_id", "row", "donor", "type", "group"])
    return cells, notes


def gene_values(es, cells, genes):
    """Long rows per cell and gene: value = log1p(count / library × 10⁴), detected = count > 0;
    NaN where the cell's dataset does not measure the gene."""
    parts = []
    for ds, part in cells.groupby("dataset_id", sort=True):
        rows = part["row"].to_numpy(int)
        lib = es.library_sizes(ds)[rows]
        g = es.genes(ds, genes)
        for gene in genes:
            c = g[gene].to_numpy(float)[rows]
            with np.errstate(divide="ignore", invalid="ignore"):
                v = np.log1p(np.where(lib > 0, c / lib * 1e4, np.nan))
            parts.append(pd.DataFrame({"dataset_id": ds, "row": rows, "donor": part["donor"].to_numpy(),
                                       "group": part["group"].to_numpy(), "type": part["type"].to_numpy(),
                                       "gene": gene, "count": c, "value": v}))
    return pd.concat(parts, ignore_index=True) if parts else pd.DataFrame(
        columns=["dataset_id", "row", "donor", "group", "type", "gene", "count", "value"])


# ---- aggregates ------------------------------------------------------------------------------


def dotplot(vals: pd.DataFrame) -> pd.DataFrame:
    """Per gene × type: cells (of datasets measuring the gene), fraction detected, mean value,
    and the mean scaled 0–1 across types per gene."""
    m = vals.dropna(subset=["count"])
    if m.empty:
        return pd.DataFrame(columns=["gene", "type", "cells", "fraction", "mean", "scaled"])
    agg = m.groupby(["gene", "type"]).agg(cells=("count", "size"), fraction=("count", lambda s: float((s > 0).mean())),
                                          mean=("value", "mean")).reset_index()
    lo = agg.groupby("gene")["mean"].transform("min")
    hi = agg.groupby("gene")["mean"].transform("max")
    agg["scaled"] = np.where(hi > lo, (agg["mean"] - lo) / (hi - lo).where(hi > lo, 1), 0.0)
    return agg


def heatmap_donors(es, cells, genes, type_) -> pd.DataFrame:
    """Per gene × donor, within one type: the pseudobulk log2 CPM (counts summed over the donor's
    cells of that type, over the library of the genes all its datasets measure)."""
    part = cells[cells["type"] == type_].rename(columns={"donor": "unit", "type": "cell_type"})
    if part.empty:
        return pd.DataFrame(columns=["gene", "donor", "log2cpm", "cells"])
    pb = es.pseudobulk(part[["dataset_id", "row", "unit", "cell_type"]])
    lib = pb.groupby("unit")["counts"].sum()
    pb = pb[pb["gene"].isin(genes)]
    pb = pb.assign(log2cpm=np.log2(pb["counts"] / pb["unit"].map(lib) * 1e6 + 1))
    return pb.rename(columns={"unit": "donor", "n_cells": "cells"})[["gene", "donor", "log2cpm", "cells"]]


def violin(vals: pd.DataFrame, max_cells=2000, seed=0) -> dict:
    """Per type × group: quartiles over cells, one mean per donor, and up to `max_cells` cells
    (a fixed random sample) to draw."""
    m = vals.dropna(subset=["value"])
    boxes, donors, sample = [], [], []
    rng = np.random.default_rng(seed)
    for (t, g), part in m.groupby(["type", "group"], dropna=False, sort=True):
        q = np.quantile(part["value"], [0.0, 0.25, 0.5, 0.75, 1.0])
        boxes.append({"type": t, "group": g, "cells": len(part), "min": q[0], "q1": q[1], "median": q[2], "q3": q[3],
                      "max": q[4]})
        for d, dp in part.groupby("donor", sort=True):
            donors.append({"type": t, "group": g, "donor": d, "cells": len(dp), "mean": float(dp["value"].mean())})
        take = part if len(part) <= max_cells else part.iloc[np.sort(rng.choice(len(part), max_cells, replace=False))]
        sample += [{"type": t, "group": g, "donor": r.donor, "value": float(r.value)} for r in take.itertuples()]
    return {"boxes": boxes, "donors": donors, "cells": sample}


def qc_distributions(frame: pd.DataFrame, bins=40) -> list[dict]:
    """Per QC column of an object table (columns of kind qc: `cells: total_counts` …): a
    histogram, the median, and cells outside median ± 3 MAD (on log1p for counts)."""
    out = []
    for c in frame.columns:
        name = c.split(": ", 1)[-1]
        if not any(k in name for k in ("total_counts", "n_genes", "n_counts", "pct_counts", "doublet_score",
                                       "transcript_counts", "control_probe_counts")):
            continue
        v = pd.to_numeric(frame[c], errors="coerce").dropna().to_numpy(float)
        if not len(v):
            continue
        logged = "count" in name or "n_genes" in name
        t = np.log1p(v) if logged else v
        med = float(np.median(t))
        mad = float(np.median(np.abs(t - med))) * 1.4826
        lo, hi = med - 3 * mad, med + 3 * mad
        outside = int(((t < lo) | (t > hi)).sum()) if mad > 0 else 0
        counts, edges = np.histogram(v, bins=bins)
        out.append({"metric": name, "cells": int(len(v)), "median": float(np.median(v)),
                    "low": float(np.expm1(lo) if logged else lo), "high": float(np.expm1(hi) if logged else hi),
                    "outside_3mad": outside,
                    "histogram": [{"from": float(a), "to": float(b), "cells": int(n)}
                                  for a, b, n in zip(edges[:-1], edges[1:], counts, strict=True)]})
    return out
