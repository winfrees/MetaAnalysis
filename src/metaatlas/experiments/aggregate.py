"""From objects to units (task M4.4): composition and feature summaries per donor (or specimen,
region, dataset), computed with DuckDB over the object tables.

- composition: per unit and type, the count, the unit's total over the compared types, and the
  proportion; types a unit has no cells of are present with count 0.
- feature: per unit (and type), the number of cells with a value, their mean, median and
  standard deviation (cell-weighted across the unit's datasets), and the number of datasets.

The same summaries per dataset are kept too, for models with datasets nested in donors (M5).
"""
from __future__ import annotations

import pandas as pd

from .spec import Composition, Feature, Spatial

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


def feature(objects_store, units: pd.DataFrame, feat: Feature, level="unit") -> pd.DataFrame:
    """unit, [cell_type], n_cells, mean, median, sd, n_datasets."""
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
    for i, (ds, unit) in enumerate(sorted(zip(units["dataset_id"], units["unit"], strict=True))):
        frame = objects_store.read(ds)
        r = dataset_table(frame, sp.from_, sp.to, sp.radius_um, sp.permutations, seed + i, sp.level)
        rows.append({"unit": ds, "parent_unit": unit, "from": sp.from_, "to": sp.to, "radius_um": sp.radius_um, **r})
    d = pd.DataFrame(rows)
    ok = d.dropna(subset=["z"])
    u = (ok.assign(w=ok["n_from"], wz=ok["z"] * ok["n_from"]).groupby("parent_unit")
         .agg(z=("wz", "sum"), w=("w", "sum"), n_datasets=("unit", "count")).reset_index())
    u["z"] = u["z"] / u["w"]
    u = u.rename(columns={"parent_unit": "unit", "w": "n_from"})
    u.insert(1, "from", sp.from_)
    u.insert(2, "to", sp.to)
    return u, d
