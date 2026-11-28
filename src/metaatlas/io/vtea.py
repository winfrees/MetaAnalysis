"""vtea-core table exports (task M2.3): `objects.csv` or `.parquet` with
`objects.dictionary.csv` beside it.

Columns: `object_id`, `centroid-0 … centroid-N` (array-index coordinates, i.e. voxels, in
array axis order), `count` (voxels), `volume` (physical, when the spacing was known), and
intensities `mean_ch2`, `max_ch0` … (`<measurement>_ch<index>`; a single-channel table has
no suffix). The data dictionary says, per column, its kind (identifier, geometry,
intensity, derived, unrecorded), measurement, channel index, segmentation and the step that
produced it; when present it is trusted over the column name.

Options: `axes` (centroid axis order, default `zyx` for three centroids and `yx` for two),
`volume_unit` (default `um3`, vtea-core's default spacing unit), `channel` (the channel index
of a single-channel table, default 0), `objects` (the segmentation name, default: from the
dictionary, else `objects`).
"""
from __future__ import annotations

import re
from pathlib import Path

import pandas as pd

from . import AdapterError, Column, RawTable

DICTIONARY_SUFFIX = ".dictionary.csv"
KNOWN = {"count", "mean", "min", "max", "sum", "stddev", "threshold_mean", "median"}
_CH = re.compile(r"^(.+)_ch(\d+)$")


def dictionary_path(path: Path) -> Path:
    return path.with_name(path.stem + DICTIONARY_SUFFIX)


def _read(path: Path):
    return pd.read_parquet(path) if path.suffix.lower() == ".parquet" else pd.read_csv(path)


class TableAdapter:
    name = "vtea-table"
    version = "1"

    def detect(self, path: Path) -> bool:
        if path.is_dir() or path.suffix.lower() not in (".csv", ".parquet"):
            return False
        if path.name.endswith(DICTIONARY_SUFFIX):
            return False
        try:
            cols = list(pd.read_parquet(path).columns) if path.suffix.lower() == ".parquet" \
                else list(pd.read_csv(path, nrows=0).columns)
        except Exception:
            return False
        return "object_id" in cols and any(c.startswith("centroid-") for c in cols)

    def read(self, path: Path, options) -> RawTable:
        frame = _read(path)
        if "object_id" not in frame.columns:
            raise AdapterError(f"{path.name}: a vtea-core table has an object_id column")
        dpath = dictionary_path(path)
        raw = describe(frame, pd.read_csv(dpath) if dpath.exists() else None, options)
        if not dpath.exists():
            raw.notes.append(f"{path.name}: no data dictionary; columns described from their names")
        return raw


def describe(frame: pd.DataFrame, dictionary: pd.DataFrame | None, options) -> RawTable:
    """Column descriptions for a vtea-core table, using its data dictionary when given."""
    dictionary = dictionary.set_index("column") if dictionary is not None else None
    notes = []
    segs = []
    if dictionary is not None and "segmentation" in dictionary.columns:
        segs = sorted({s for s in dictionary["segmentation"].dropna().astype(str) if s})
    objects = options.get("objects") or (segs[0] if len(segs) == 1 else "objects")
    centroids = sorted(c for c in frame.columns if c.startswith("centroid-"))
    axes = options.get("axes") or ("zyx" if len(centroids) == 3 else "yx" if len(centroids) == 2 else "")
    if len(axes) != len(centroids):
        raise AdapterError(f"{len(centroids)} centroid columns; give their axes with axes=…")
    ndim = len(centroids) if len(centroids) in (2, 3) else None
    cols = {}
    for c in frame.columns:
        info = dictionary.loc[c] if dictionary is not None and c in dictionary.index else None
        kind = str(info["kind"]) if info is not None and pd.notna(info.get("kind")) else ""
        if c == "object_id":
            cols[c] = Column("object_id", objects="")
        elif c == "T":
            cols[c] = Column("t")
        elif c in centroids:
            cols[c] = Column("centroid", objects, axis=axes[centroids.index(c)], unit="px",
                             description="vtea-core centroid in array-index (voxel) coordinates")
        elif c == "count":
            cols[c] = Column("feature", objects, stat="voxels", kind="geometry")
        elif c == "volume":
            unit = options.get("volume_unit", "um3" if ndim == 3 else "um2")
            cols[c] = Column("size", objects, unit=unit)
        elif kind == "derived":
            cols[c] = Column("feature", objects, stat=c, kind="derived",
                             description=str(info.get("produced_by") or ""))
        elif kind in ("unrecorded", "identifier"):
            cols[c] = Column("feature", objects, stat=c, kind="other")
        else:
            m = _CH.match(c)
            measurement, channel = (m.group(1), int(m.group(2))) if m else (c, None)
            if info is not None and pd.notna(info.get("channel")) and str(info.get("channel")) != "":
                channel = int(float(info["channel"]))
            if measurement in KNOWN and (kind in ("", "intensity")):
                if channel is None:
                    channel = int(options.get("channel", 0))
                cols[c] = Column("feature", objects, channel=channel, stat=measurement, kind="intensity",
                                 unit=str(info["units"]) if info is not None and pd.notna(info.get("units")) else "")
            else:
                cols[c] = Column("feature", objects, stat=c, kind=kind if kind in ("geometry", "class") else "other")
    return RawTable(frame, cols, objects, ndim, source="vtea-core", notes=notes)
