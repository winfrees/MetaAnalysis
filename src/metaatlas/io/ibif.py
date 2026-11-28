"""IBIF napari outputs (task M2.2): measurement tables and saved workspaces.

Measurement tables (Measurements section, CSV or Excel) have one row per object and time
point / position: `T`, `P` (when the layer has those axes), `label`, `voxels`,
`volume (µm³)` or `area (µm²)`, `equivalent diameter (µm)`, `centroid Z/Y/X (µm)` (px instead
of µm when the image had no voxel size), and `<channel> <stat>` per channel. A joined table
("All objects (one row per label)") prefixes every column but the keys with its layer:
`cells: CD68 mean`. A typed table exported from Cytometry adds `phenotype`,
`phenotype path`, `phenotype level N` and one column per gate.

A workspace (`name.ibif`) is a folder with `workspace.json` and `measurements/*.csv`. Its
phenotypes are rules over the table (vtea-core), not stored per object, so they are read from
a typed-table export; recomputing them from the workspace waits for the headless recipe in
IBIF napari (UPSTREAM.md, U1).

Options: `objects` (the primary layer of a joined table; default: the first), `table` (which
table of a workspace; default: the joined table, else the only one).
"""
from __future__ import annotations

import json
import re
from pathlib import Path

import pandas as pd

from . import AdapterError, Column, RawTable

STATS = ("mean", "median", "min", "max", "std", "sum")
COMBINED = "All objects (one row per label)"
_SIZE = re.compile(r"^(volume|area) \((µm|px)([³²])\)$")
_DIAM = re.compile(r"^equivalent diameter \((µm|px)\)$")
_CENTROID = re.compile(r"^centroid ([ZYX]) \((µm|px)\)$")
_INTENSITY = re.compile(rf"^(.+) ({'|'.join(STATS)})$")
_LEVEL = re.compile(r"^phenotype level \d+$")


def _unit(u):
    return "um" if u == "µm" else "px"


def describe(frame: pd.DataFrame, objects: str | None = None):
    """Column descriptions for an IBIF napari table, and (primary layer, ndim)."""
    layers = []
    for c in frame.columns:
        if ": " in c:
            layer = c.split(": ", 1)[0]
            if layer not in layers:
                layers.append(layer)
    if objects and layers and objects not in layers:
        raise AdapterError(f"no layer {objects!r} in the joined table (layers: {', '.join(layers)})")
    primary = objects or (layers[0] if layers else "")
    cols, ndim = {}, None
    for c in frame.columns:
        layer, rest = (c.split(": ", 1) if ": " in c else (primary, c))
        if c in ("T", "P"):
            cols[c] = Column("t" if c == "T" else "position")
        elif c.startswith("axis") and c[4:].isdigit():
            cols[c] = Column("position", description="an extra leading axis of the layer")
        elif c == "label":
            cols[c] = Column("object_id", objects="")
        elif rest == "voxels":
            cols[c] = Column("feature", layer, stat="voxels", kind="geometry")
        elif rest == "pieces":
            cols[c] = Column("feature", layer, stat="pieces", kind="geometry",
                             description="number of separate parts of the object")
        elif m := _SIZE.match(rest):
            ndim = 3 if m.group(3) == "³" else 2
            cols[c] = Column("size", layer, unit=_unit(m.group(2)) + ("3" if ndim == 3 else "2"))
        elif m := _DIAM.match(rest):
            cols[c] = Column("feature", layer, unit=_unit(m.group(1)), stat="equivalent diameter",
                             kind="geometry")
        elif m := _CENTROID.match(rest):
            cols[c] = Column("centroid", layer, axis=m.group(1).lower(), unit=_unit(m.group(2)))
        elif rest == "phenotype":
            cols[c] = Column("cell_type", layer)
        elif rest == "phenotype path" or _LEVEL.match(rest):
            cols[c] = Column("feature", layer, stat=rest, kind="class")
        elif m := _INTENSITY.match(rest):
            cols[c] = Column("feature", layer, channel=m.group(1), stat=m.group(2), kind="intensity")
        elif frame[c].dropna().isin([True, False, "True", "False"]).all() and len(frame[c].dropna()):
            cols[c] = Column("feature", layer, stat=rest, kind="class", description="gate membership")
        else:
            cols[c] = Column("feature", layer, stat=rest, kind="other")
    return cols, primary, ndim


def read_table(path: Path):
    if path.suffix.lower() in (".xlsx", ".xlsm"):
        return pd.read_excel(path)
    return pd.read_csv(path)


def _looks_ibif(frame):
    cols = set(frame.columns)
    stripped = {c.split(": ", 1)[-1] for c in cols}
    return "label" in cols and any(_SIZE.match(c) or _CENTROID.match(c) for c in stripped)


class TableAdapter:
    name = "ibif-table"
    version = "1"

    def detect(self, path: Path) -> bool:
        if path.is_dir() or path.suffix.lower() not in (".csv", ".xlsx", ".xlsm"):
            return False
        try:
            head = pd.read_csv(path, nrows=5) if path.suffix.lower() == ".csv" else pd.read_excel(path, nrows=5)
        except Exception:
            return False
        return _looks_ibif(head)

    def read(self, path: Path, options) -> RawTable:
        frame = read_table(path)
        if not _looks_ibif(frame):
            raise AdapterError(f"{path.name} is not an IBIF napari measurement table")
        cols, primary, ndim = describe(frame, options.get("objects"))
        return RawTable(frame, cols, primary, ndim, source="ibif-napari phenotype")


class WorkspaceAdapter:
    name = "ibif-workspace"
    version = "1"

    def detect(self, path: Path) -> bool:
        return path.is_dir() and (path / "workspace.json").exists() and path.suffix == ".ibif"

    def read(self, path: Path, options) -> RawTable:
        state = json.loads((path / "workspace.json").read_text(encoding="utf-8"))
        if state.get("format") != "ibif-napari workspace":
            raise AdapterError(f"{path}: not an IBIF napari workspace")
        tables = state.get("measurements") or {}
        if not tables:
            raise AdapterError(f"{path.name}: the workspace has no measurement tables")
        name = options.get("table")
        if name is None:
            name = COMBINED if COMBINED in tables else (next(iter(tables)) if len(tables) == 1 else None)
            if name is None:
                raise AdapterError(f"{path.name}: several tables ({', '.join(tables)}); choose one with table=…")
        if name not in tables:
            raise AdapterError(f"{path.name}: no table {name!r} (tables: {', '.join(tables)})")
        frame = pd.read_csv(path / tables[name])
        cols, primary, ndim = describe(frame, options.get("objects"))
        if not primary:  # a single layer's table: the layer is the table's name
            primary = name
            for c in cols.values():
                if c.objects == "" and c.role != "object_id":
                    c.objects = name
        notes = []
        cyto = (state.get("extensions") or {}).get("cytometry")
        if cyto and cyto.get("derived"):
            derived = pd.read_csv(path / cyto["derived"])
            keys = [k for k in ("T", "P", "label") if k in frame.columns and k in derived.columns]
            extra = [c for c in derived.columns if c not in keys]
            frame = frame.merge(derived, on=keys, how="left")
            for c in extra:
                cols[c] = Column("feature", primary, stat=c, kind="derived",
                                 description="Cytometry clustering / map column")
        if cyto and len(cyto.get("phenotypes") or {}):
            notes.append(f"{path.name}: phenotypes are rules, not stored per object; export the typed "
                         "table from Cytometry to read them")
        labels = {e["name"]: str(path / e["file"]) for e in state.get("layers", [])
                  if e.get("type") == "labels" and e.get("file")}
        return RawTable(frame, cols, primary, ndim, source="ibif-napari phenotype", notes=notes,
                        napari=str(path), labels=labels)
