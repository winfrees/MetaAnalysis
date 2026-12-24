"""The input contract (task M3.5): which datasets a pipeline may run on, and their channels.

A dataset fits when its modality and QC state are allowed, its voxel size is within range,
and every channel role the pipeline needs (e.g. `nuclei: DAPI`) is matched by one of its
channel records' markers. The result maps each role to a channel index. Datasets that do not
fit are listed with every reason; they are excluded, never run with a guessed channel.
"""
from __future__ import annotations

from dataclasses import dataclass, field

import pandas as pd

from .spec import PipelineSpec


@dataclass
class Fit:
    dataset: str
    ok: bool
    channels: dict[str, int] = field(default_factory=dict)   # role -> channel index
    reasons: list[str] = field(default_factory=list)


def _marker(ch):
    return ch.get("marker") or ch["name"]


def check(spec: PipelineSpec, dataset: dict, channels: list[dict], has_input: bool = True,
          missing_input: str = "no image file (role raw) to run on") -> Fit:
    req = spec.requires
    reasons: list[str] = []
    if req.modality and dataset["modality"] not in req.modality:
        reasons.append(f"modality {dataset['modality']} is not one of {', '.join(req.modality)}")
    if req.qc and dataset.get("qc", "pending") not in req.qc:
        reasons.append(f"QC is {dataset.get('qc', 'pending')} (needs {' or '.join(req.qc)})")
    for axis, (lo, hi) in req.voxel_size_um.items():
        names = ["voxel_z_um"] if axis == "z" else ["voxel_y_um", "voxel_x_um"]
        for n in names:
            v = dataset.get(n)
            if v is None:
                reasons.append(f"no {n} (needs {lo}–{hi} µm)")
            elif not lo <= float(v) <= hi:
                reasons.append(f"{n} = {v} µm is outside {lo}–{hi} µm")
    mapping = {}
    for role, want in req.channels.items():
        wanted = [want] if isinstance(want, str) else list(want)
        matches = [c for c in sorted(channels, key=lambda c: int(c["index"])) if _marker(c) in wanted]
        if not matches:
            have = ", ".join(sorted({_marker(c) for c in channels})) or "no channel records"
            reasons.append(f"no channel for {role} ({' or '.join(wanted)}; the dataset has {have})")
        else:
            mapping[role] = int(matches[0]["index"])
    if not has_input:
        reasons.append(missing_input)
    return Fit(dataset["id"], not reasons, mapping, reasons)


def check_all(catalog, spec: PipelineSpec, datasets=None, release=None) -> list[Fit]:
    """The contract for each dataset (default: every dataset in the catalogue)."""
    ds = {d["id"]: d for d in catalog.records("dataset", release=release)}
    chans = pd.DataFrame(catalog.records("channel", release=release))
    files = catalog.records("file", release=release)
    has_raw = {f["dataset"] for f in files if f.get("role") == "raw" or f.get("format") == "image"}
    has_visium = {f["dataset"] for f in files if f.get("format") == "visium"}
    targets = list(ds) if datasets is None else list(datasets)
    out = []
    for d in targets:
        if d not in ds:
            out.append(Fit(d, False, reasons=["no such dataset in the catalogue"]))
            continue
        ch = chans[chans["dataset"] == d].to_dict("records") if len(chans) else []
        if spec.adapter == "deconvolution":
            out.append(check(spec, ds[d], ch, has_input=d in has_visium,
                             missing_input="no Visium output (a file with format visium) to run on"))
            continue
        if spec.adapter == "cell-typing":
            from ..objects import ObjectStore
            out.append(check(spec, ds[d], ch, has_input=ObjectStore.of(catalog).meta(d) is not None,
                             missing_input="no object table to type (metaatlas objects ingest)"))
            continue
        needs_image = spec.adapter in ("ibif-napari", "vtea-core", "external-command")
        out.append(check(spec, ds[d], ch, has_input=(d in has_raw) or not needs_image))
    return out


def report(fits: list[Fit]) -> pd.DataFrame:
    return pd.DataFrame([{"dataset": f.dataset, "fits": f.ok,
                          "channels": ", ".join(f"{r}={i}" for r, i in f.channels.items()),
                          "reasons": "; ".join(f.reasons)} for f in fits],
                        columns=["dataset", "fits", "channels", "reasons"])
