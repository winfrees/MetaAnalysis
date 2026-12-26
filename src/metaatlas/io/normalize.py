"""Turn an adapter's RawTable into the atlas object table (PLAN §4, task M2.6).

Core columns, in this order:

    dataset_id, object_id, t, position, region_id,
    centroid_z_um, centroid_y_um, centroid_x_um, volume_um3, area_um2,
    cell_type, cell_type_cl, cell_type_source, confidence

then the feature columns, sorted by name:

    "<objects>: <marker> <stat>"     an intensity, e.g. "cells: CD68 mean"
    "<objects>: <measure> (<unit>)"  a geometry feature, e.g. "nuclei: volume (µm³)"
    "<objects>: <name>"              anything else (derived, class, QC, expression)

Rules:
- Lengths are converted to µm: px with the dataset's voxel size (z, y, x), nm and mm by their
  factor. A size in px³ / voxels uses the voxel volume. A table in px from a dataset with no
  voxel size is refused rather than silently left in px.
- Channels are matched to the dataset's channel records: by index (vtea) or by name (IBIF),
  and named by their canonical marker. So two datasets that list the same markers in a
  different channel order give the same columns (requirement VV-IO-04). A channel with no
  record keeps its own name and is flagged `mapped = False` in the dictionary.
- The data dictionary has one row per column: what it is, its unit, its marker, channel,
  HGNC target and reagent, and the raw column it came from.
"""
from __future__ import annotations

import numpy as np
import pandas as pd

from . import AdapterError, ObjectTable, RawTable

CORE = ["dataset_id", "object_id", "t", "position", "region_id", "centroid_z_um", "centroid_y_um",
        "centroid_x_um", "volume_um3", "area_um2", "cell_type", "cell_type_cl", "cell_type_source",
        "confidence"]
CORE_UNITS = {"centroid_z_um": "µm", "centroid_y_um": "µm", "centroid_x_um": "µm",
              "volume_um3": "µm³", "area_um2": "µm²"}
DICTIONARY = ["column", "kind", "objects", "marker", "stat", "units", "channel_index", "channel_name",
              "target_hgnc", "reagent", "mapped", "source_column", "adapter", "description"]

LENGTH = {"um": 1.0, "µm": 1.0, "micron": 1.0, "nm": 1e-3, "mm": 1e3}
SIZE3 = {"um3": 1.0, "µm³": 1.0, "nm3": 1e-9, "mm3": 1e9}
SIZE2 = {"um2": 1.0, "µm²": 1.0, "nm2": 1e-6, "mm2": 1e6}
STAT_ALIASES = {"stddev": "std", "sd": "std", "average": "mean", "avg": "mean", "total": "sum"}


def _voxel(ds):
    return {"z": ds.get("voxel_z_um"), "y": ds.get("voxel_y_um"), "x": ds.get("voxel_x_um")}


def _length_factor(unit, axis, ds, what):
    u = (unit or "um").lower()
    if u in LENGTH:
        return LENGTH[u]
    if u in ("px", "pixel", "voxel"):
        v = _voxel(ds)[axis]
        if not v:
            raise AdapterError(f"{ds['id']}: {what} is in px but the dataset has no voxel_{axis}_um")
        return float(v)
    raise AdapterError(f"{ds['id']}: unknown length unit {unit!r} for {what}")


def _size_factor(unit, ndim, ds, what):
    u = (unit or "").lower()
    table = SIZE3 if ndim == 3 else SIZE2
    if u in table:
        return table[u]
    if u in ("px3", "px2", "voxels", "pixels", "px"):
        axes = "zyx" if ndim == 3 else "yx"
        v = _voxel(ds)
        if not all(v[a] for a in axes):
            raise AdapterError(f"{ds['id']}: {what} is in {unit} but the dataset has no voxel size")
        return float(np.prod([v[a] for a in axes]))
    raise AdapterError(f"{ds['id']}: unknown size unit {unit!r} for {what}")


def _isotropic(ds, ndim):
    v = _voxel(ds)
    axes = "zyx" if (ndim or (3 if v["z"] else 2)) == 3 else "yx"
    vals = [v[a] for a in axes]
    return all(vals) and len({round(float(x), 12) for x in vals}) == 1


def _ndim_from_unit(unit, ds):
    u = (unit or "").lower()
    if u.endswith("3") or u.endswith("³"):
        return 3
    if u.endswith("2") or u.endswith("²"):
        return 2
    return 3 if ds.get("voxel_z_um") else 2  # voxels / pixels: 3D when the dataset has a Z step


def _match_channel(ref, channels):
    """The channel record a raw channel reference means, or None."""
    if ref is None:
        return None
    if isinstance(ref, (int, np.integer)):
        return next((c for c in channels if int(c["index"]) == int(ref)), None)
    exact = [c for c in channels if c["name"] == ref]
    if exact:
        return exact[0]
    low = [c for c in channels if c["name"].lower() == str(ref).lower()]
    if len(low) == 1:
        return low[0]
    # IBIF napari layer names often start with the file name ("sample_file DAPI"): accept a
    # channel whose name ends the reference, if exactly one does
    tail = [c for c in channels if str(ref).endswith(" " + c["name"])]
    return tail[0] if len(tail) == 1 else None


def normalize(raw: RawTable, ds: dict, channels: list[dict], adapter: str) -> ObjectTable:
    f = raw.frame.reset_index(drop=True)
    n = len(f)
    notes: list[str] = []
    out = {c: pd.Series([None] * n, dtype=object) for c in CORE}
    for c in ("centroid_z_um", "centroid_y_um", "centroid_x_um", "volume_um3", "area_um2", "confidence"):
        out[c] = pd.Series(np.full(n, np.nan))
    for c in ("t", "position"):
        out[c] = pd.Series(pd.array([pd.NA] * n, dtype="Int64"))
    out["dataset_id"] = pd.Series([ds["id"]] * n, dtype=object)
    out["region_id"] = pd.Series([ds.get("region")] * n, dtype=object)

    primary = raw.primary
    ndim = raw.ndim
    dictionary = []
    features: dict[str, pd.Series] = {}
    have_id = False
    unmatched: dict[str, str | int | None] = {}     # intensity columns without a channel record

    def is_primary(col):
        return not col.objects or not primary or col.objects == primary

    for name, col in raw.columns.items():
        if name not in f.columns:
            raise AdapterError(f"{ds['id']}: the adapter described a column {name!r} that is not in the table")
        s = f[name]
        if col.role == "ignore":
            continue
        if col.role == "object_id" and is_primary(col):
            if s.isna().any():
                raise AdapterError(f"{ds['id']}: object IDs are missing in {name!r}")
            out["object_id"] = pd.Series(pd.to_numeric(s).astype("int64").to_numpy())
            have_id = True
            continue
        if col.role in ("t", "position"):
            out[col.role] = pd.Series(pd.array(pd.to_numeric(s, errors="coerce"), dtype="Int64"))
            continue
        if col.role == "centroid":
            factor = _length_factor(col.unit, col.axis, ds, name)
            values = pd.to_numeric(s, errors="coerce").to_numpy(float) * factor
            if is_primary(col):
                out[f"centroid_{col.axis}_um"] = pd.Series(values)
                continue
            features[f"{col.objects}: centroid {col.axis.upper()} (µm)"] = pd.Series(values)
            dictionary.append(_entry(f"{col.objects}: centroid {col.axis.upper()} (µm)", "geometry", col,
                                     "µm", name, adapter, stat=f"centroid {col.axis.upper()}"))
            continue
        if col.role == "size":
            d = ndim or _ndim_from_unit(col.unit, ds)
            factor = _size_factor(col.unit, d, ds, name)
            values = pd.to_numeric(s, errors="coerce").to_numpy(float) * factor
            core, unit, measure = ("volume_um3", "µm³", "volume") if d == 3 else ("area_um2", "µm²", "area")
            if is_primary(col):
                out[core] = pd.Series(values)
                continue
            cname = f"{col.objects}: {measure} ({unit})"
            features[cname] = pd.Series(values)
            dictionary.append(_entry(cname, "geometry", col, unit, name, adapter, stat=measure))
            continue
        if col.role in ("cell_type", "cell_type_cl"):
            out[col.role] = pd.Series(s.astype(object).where(s.notna(), None).to_numpy())
            if col.role == "cell_type":
                out["cell_type_source"] = pd.Series([raw.source or adapter] * n, dtype=object)
            continue
        if col.role == "confidence":
            out["confidence"] = pd.Series(pd.to_numeric(s, errors="coerce").to_numpy(float))
            continue
        if col.role != "feature":
            raise AdapterError(f"unknown column role {col.role!r}")
        objects = col.objects or primary or "objects"
        stat = STAT_ALIASES.get(col.stat, col.stat)
        if col.kind == "intensity":
            ch = _match_channel(col.channel, channels)
            marker = (ch.get("marker") or ch["name"]) if ch else str(col.channel)
            cname = f"{objects}: {marker} {stat}"
            if ch is None:
                unmatched[cname] = col.channel
            if cname in features:
                raise AdapterError(f"{ds['id']}: two columns map to {cname!r} (two channels with marker "
                                   f"{marker!r}?); give the channels distinct markers")
            features[cname] = pd.Series(pd.to_numeric(s, errors="coerce").to_numpy(float))
            dictionary.append(_entry(cname, "intensity", col, col.unit or "a.u.", name, adapter, stat=stat,
                                     marker=marker, ch=ch, mapped=ch is not None))
            continue
        if col.kind == "geometry":
            u = (col.unit or "").lower()
            if u in LENGTH:
                values, unit = pd.to_numeric(s, errors="coerce").to_numpy(float) * LENGTH[u], "µm"
            elif u == "px" and _isotropic(ds, ndim):
                values, unit = pd.to_numeric(s, errors="coerce").to_numpy(float) * float(ds["voxel_x_um"]), "µm"
            elif u == "px":
                # A length measured in px on anisotropic voxels (e.g. an equivalent diameter) has
                # no single factor to µm: keep it in px rather than convert it wrongly.
                values, unit = pd.to_numeric(s, errors="coerce").to_numpy(float), "px"
                notes.append(f"{ds['id']}: {name!r} is a length in px on anisotropic voxels; kept in px")
            else:
                values, unit = s.to_numpy(), col.unit
            cname = f"{objects}: {stat}" + (f" ({unit})" if unit else "")
            features[cname] = pd.Series(np.asarray(values))
            dictionary.append(_entry(cname, "geometry", col, unit, name, adapter, stat=stat))
            continue
        cname = f"{objects}: {stat or name}"
        features[cname] = s.reset_index(drop=True)
        dictionary.append(_entry(cname, col.kind, col, col.unit, name, adapter, stat=stat or name))

    if len(unmatched) > 3:                          # a whole panel: one note, not one per marker
        notes.append(f"{ds['id']}: {len(unmatched)} channels have no channel record; kept under their own names "
                     f"({', '.join(map(str, unmatched.values()))})")
    else:
        notes += [f"{ds['id']}: channel {ch!r} has no channel record; kept as {cname!r}" for cname, ch in unmatched.items()]
    if not have_id:
        out["object_id"] = pd.Series(np.arange(1, n + 1, dtype="int64"))
        notes.append(f"{ds['id']}: no object ID column; objects numbered 1..{n} in table order")
    keys = ["object_id"] + [k for k in ("t", "position") if out[k].notna().any()]
    frame = pd.DataFrame(out)
    if frame.duplicated(keys).any():
        raise AdapterError(f"{ds['id']}: object IDs are not unique per {' / '.join(keys[1:]) or 'dataset'}")
    feat = pd.DataFrame({k: features[k] for k in sorted(features)})
    frame = pd.concat([frame, feat], axis=1)
    core_dict = [{"column": c, "kind": "core", "objects": primary, "units": CORE_UNITS.get(c, ""),
                  "adapter": adapter} for c in CORE]
    dict_df = pd.DataFrame(core_dict + sorted(dictionary, key=lambda d: d["column"]), columns=DICTIONARY)
    return ObjectTable(ds["id"], frame, dict_df, adapter, notes, raw.napari, dict(raw.labels), raw.expression)


def _entry(column, kind, col, units, source, adapter, stat="", marker="", ch=None, mapped=None):
    return {"column": column, "kind": kind, "objects": col.objects, "marker": marker, "stat": stat,
            "units": units or "", "channel_index": ch["index"] if ch else (col.channel if isinstance(col.channel, int) else None),
            "channel_name": ch["name"] if ch else (col.channel if isinstance(col.channel, str) else None),
            "target_hgnc": ch.get("target_hgnc") if ch else None, "reagent": ch.get("reagent") if ch else None,
            "mapped": mapped, "source_column": source, "adapter": adapter, "description": col.description}
