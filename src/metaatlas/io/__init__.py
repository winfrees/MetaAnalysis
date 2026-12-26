"""Dataset adapters (milestone M2): read each tool's output into one object table.

An adapter reads the files of one dataset and describes every column it found with a
`Column` (what the column is: an object ID, a centroid in px, a channel's mean …). It does
not convert anything. `normalize.normalize` then turns that description into the atlas's
object table: core columns in µm, features named by marker, and a data dictionary. Keeping
reading and normalising apart means every format gets the same unit and marker rules.

    from metaatlas.io import adapter_for, read_dataset
    table = read_dataset(catalog, "D0001-S1-cortex-3d-cytometry")   # -> ObjectTable
    table.frame, table.dictionary, table.notes

Built-in adapters: `ibif-workspace`, `ibif-table`, `vtea-table`, `anndata`, `spatialdata`,
`xenium` (10x Xenium output bundles, E1), `visium` (Space Ranger outputs, E2),
`10x-matrix` (Cell Ranger matrices), `h5seurat` (Seurat objects), `table` (any CSV / Parquet with a column map). Others can be added as entry points in the
group `metaatlas.adapters`.
"""
from __future__ import annotations

from dataclasses import dataclass, field
from importlib.metadata import entry_points
from pathlib import Path
from typing import Any, Protocol

import pandas as pd

ROLES = ("t", "position", "object_id", "centroid", "size", "cell_type", "cell_type_cl",
         "confidence", "feature", "ignore")
KINDS = ("intensity", "geometry", "derived", "class", "expression", "qc", "other")


@dataclass
class Column:
    """What one raw column is. Units are as found in the file; `normalize` converts them."""

    role: str                     # one of ROLES
    objects: str = ""             # the segmentation / object set (e.g. "nuclei", "cells")
    axis: str = ""                # centroid axis: "z", "y" or "x"
    unit: str = ""                # um, nm, mm, px (lengths); um3, um2, px3, px2, voxels (sizes)
    channel: str | int | None = None  # a channel name (IBIF) or index (vtea) for intensities
    stat: str = ""                # mean, median, min, max, std, sum, … ; or the measure name
    kind: str = "other"           # one of KINDS, for features
    description: str = ""


@dataclass
class RawTable:
    """What an adapter returns: the table as read, and what each column is."""

    frame: pd.DataFrame
    columns: dict[str, Column]
    primary: str = ""             # the object set whose IDs and positions are the core columns
    ndim: int | None = None       # 2 or 3 spatial dimensions, if known
    source: str = ""              # cell_type_source for cell type columns
    notes: list[str] = field(default_factory=list)
    napari: str | None = None     # what to open in IBIF napari for this dataset (M7)
    labels: dict[str, str] = field(default_factory=dict)  # object set -> labels image path
    # counts for the expression store (E1.3): {"matrix": cells × features (scipy sparse, in
    # the table's row order), "features": DataFrame [id, name, type], "cell_ids", "meta"}
    expression: Any = None


@dataclass
class ObjectTable:
    """One dataset's objects in the atlas schema (see `normalize.CORE`)."""

    dataset: str
    frame: pd.DataFrame
    dictionary: pd.DataFrame
    adapter: str
    notes: list[str] = field(default_factory=list)
    napari: str | None = None
    labels: dict[str, str] = field(default_factory=dict)
    expression: Any = None
    typed_from: str | None = None       # the ingested table (its ingest_key) this one adds cell types to


class AdapterError(ValueError):
    pass


class Adapter(Protocol):
    name: str
    version: str

    def detect(self, path: Path) -> bool:
        """Whether this adapter can read `path` (used when a file has no `format`)."""

    def read(self, path: Path, options: dict[str, Any]) -> RawTable:
        """Read one dataset's file. Options come from the caller (e.g. which table)."""


def adapters() -> dict[str, Adapter]:
    from . import generic, h5seurat, ibif, omics, tenx, visium, vtea, xenium
    found: dict[str, Adapter] = {}
    for a in (ibif.WorkspaceAdapter(), ibif.TableAdapter(), vtea.TableAdapter(),
              omics.AnnDataAdapter(), omics.SpatialDataAdapter(), xenium.XeniumAdapter(), visium.VisiumAdapter(),
              tenx.TenxMatrixAdapter(), h5seurat.H5SeuratAdapter(), generic.TableAdapter()):
        found[a.name] = a
    for ep in entry_points(group="metaatlas.adapters"):
        a = ep.load()()
        found[a.name] = a
    return found


def adapter_for(path: Path, fmt: str | None = None) -> Adapter:
    """The adapter for a file: the one its `format` names, else the first that detects it.
    The generic `table` adapter is never chosen by detection (it needs a column map)."""
    found = adapters()
    if fmt:
        if fmt not in found:
            raise AdapterError(f"no adapter for format {fmt!r} (known: {', '.join(found)})")
        return found[fmt]
    for name, a in found.items():
        if name != "table" and a.detect(Path(path)):
            return a
    raise AdapterError(f"no adapter recognises {path}; set the file's format in the manifest")


def read_dataset(catalog, dataset: str, options: dict | None = None, adapter: str | None = None):
    """Read and normalise one dataset of the catalogue. Returns an ObjectTable."""
    from ..catalog.manifest import uri_to_path
    from .normalize import normalize

    options = dict(options or {})
    ds = {d["id"]: d for d in catalog.records("dataset")}.get(dataset)
    if ds is None:
        raise AdapterError(f"no dataset {dataset!r}")
    files = [f for f in catalog.records("file") if f["dataset"] == dataset]
    candidates = [f for f in files if f.get("role") in ("table", "workspace", "omics")] or files
    if adapter is None:
        chosen = []
        for f in candidates:
            try:
                chosen.append((f, adapter_for(uri_to_path(f["uri"]), f.get("format"))))
            except AdapterError:
                continue
        if not chosen:
            raise AdapterError(f"{dataset}: no file an adapter can read "
                               f"({', '.join(f['path'] for f in files) or 'no files'})")
        if len(chosen) > 1 and "file" not in options:
            raise AdapterError(f"{dataset}: several readable files "
                               f"({', '.join(f['path'] for f, _ in chosen)}); choose one with file=…")
        if "file" in options:
            chosen = [c for c in chosen if c[0]["path"] == options["file"]] or chosen[:0]
            if not chosen:
                raise AdapterError(f"{dataset}: no readable file {options['file']!r}")
        f, a = chosen[0]
    else:
        a = adapters()[adapter]
        pick = [f for f in candidates if f["path"] == options.get("file")] or candidates
        if not pick:
            raise AdapterError(f"{dataset}: no files")
        f = pick[0]
    options.pop("file", None)
    if a.name == "10x-matrix" and ds.get("modality") == "visium":
        raise AdapterError(f"{dataset}: {f['path']} holds counts without positions; a Visium dataset needs the Space "
                           "Ranger output folder (docs/visium.md)")
    raw = a.read(uri_to_path(f["uri"]), options)
    channels = [c for c in catalog.records("channel") if c["dataset"] == dataset]
    out = normalize(raw, ds, channels, adapter=a.name)
    out.notes = raw.notes + out.notes
    out.expression = raw.expression
    px = (raw.expression or {}).get("meta", {}).get("pixel_size_um") if raw.expression else None
    for axis in ("voxel_x_um", "voxel_y_um"):
        if px is not None and ds.get(axis) is not None and abs(float(ds[axis]) - float(px)) > 1e-6:
            raise AdapterError(f"{dataset}: the bundle's pixel size is {px} µm, the catalogue's {axis} {ds[axis]} µm")
    if out.expression is not None and ds.get("panel"):
        out.notes += panel_notes(catalog, ds, out.expression["features"])
    return out


def panel_notes(catalog, ds, features) -> list[str]:
    """Compare a dataset's measured genes with its catalogue panel (E1.2, E1.13)."""
    panels = {p["id"]: p for p in catalog.records("panel")}
    panel = panels.get(ds["panel"])
    if panel is None:
        raise AdapterError(f"{ds['id']}: panel {ds['panel']!r} is not in the catalogue")
    measured = set(features.loc[features["type"] == "Gene Expression", "name"])
    listed = set(panel.get("genes") or [])
    extra, absent = sorted(measured - listed), sorted(listed - measured)
    notes = []
    if extra:
        raise AdapterError(f"{ds['id']}: {len(extra)} gene(s) in the data are not on panel {panel['id']!r} "
                           f"(e.g. {', '.join(extra[:8])}); is the panel right?")
    if absent:
        notes.append(f"{len(absent)} gene(s) of panel {panel['id']!r} have no counts in the data "
                     f"(e.g. {', '.join(absent[:8])})")
    return notes


__all__ = ["Adapter", "AdapterError", "Column", "ObjectTable", "RawTable", "adapter_for", "adapters",
           "read_dataset"]
