"""Any object table (task M2.5): a CSV or Parquet file with a column map.

The column map says what each column is, so tables from other tools (QuPath, MCMICRO,
CellProfiler, published supplementary tables) can join an experiment. Give it as the option
`columns`, a dict (or a JSON / YAML file path) from column name to a description:

    object_id:   {role: object_id}
    Centroid X µm: {role: centroid, axis: x, unit: um}
    Area µm^2:   {role: size, unit: um2}
    Class:       {role: cell_type}
    CD68: Cell: Mean: {role: feature, kind: intensity, channel: CD68, stat: mean, objects: cells}

Columns not in the map are kept as `other` features unless option `drop_unmapped` is true.
Options `objects` (default `objects`) and `ndim` (2 or 3) as for the other adapters.
"""
from __future__ import annotations

import json
from pathlib import Path

import pandas as pd
import yaml

from . import ROLES, AdapterError, Column, RawTable


def _column_map(spec):
    if isinstance(spec, (str, Path)):
        p = Path(spec)
        text = p.read_text(encoding="utf-8")
        spec = json.loads(text) if p.suffix == ".json" else yaml.safe_load(text)
    if not isinstance(spec, dict):
        raise AdapterError("the column map must be a mapping from column name to description")
    return spec


class TableAdapter:
    name = "table"
    version = "1"

    def detect(self, path: Path) -> bool:  # never chosen automatically: it needs a column map
        return False

    def read(self, path: Path, options) -> RawTable:
        if "columns" not in options:
            raise AdapterError("the table adapter needs a column map (option columns=…)")
        spec = _column_map(options["columns"])
        frame = pd.read_parquet(path) if path.suffix.lower() == ".parquet" else pd.read_csv(path)
        objects = options.get("objects", "objects")
        cols = {}
        for name, d in spec.items():
            if name not in frame.columns:
                raise AdapterError(f"the column map names {name!r}, which is not in {path.name}")
            d = dict(d or {})
            role = d.pop("role", "feature")
            if role not in ROLES:
                raise AdapterError(f"{name}: unknown role {role!r} (roles: {', '.join(ROLES)})")
            d.setdefault("objects", objects if role != "object_id" else "")
            if role == "feature":
                d.setdefault("stat", name)
            try:
                cols[name] = Column(role, **d)
            except TypeError as e:
                raise AdapterError(f"{name}: {e}") from None
        if not options.get("drop_unmapped"):
            for c in frame.columns:
                if c not in cols:
                    cols[c] = Column("feature", objects, stat=c, kind="other")
        ndim = int(options["ndim"]) if options.get("ndim") else None
        return RawTable(frame, cols, objects, ndim, source=options.get("source", "table"))
