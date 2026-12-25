"""Pipeline specifications (task M3.1, PLAN §5).

A `PipelineSpec` is a dataset-level analysis defined once and applied to many datasets:

    metaatlas_pipeline_version: 1
    name: cortex-immune-3d
    version: 3
    description: nuclei, whole cells, measurements
    adapter: ibif-napari                 # or vtea-core, external-command, deconvolution (E2.5), cell-typing
    requires:                            # the input contract (see contract.py)
      modality: [3d-cytometry]
      qc: [passed]
      channels: {nuclei: DAPI, membrane: [WGA, PECAM1]}
      voxel_size_um: {z: [0.3, 2.0], xy: [0.1, 0.6]}
    steps:                               # adapter-specific
      - {step: segment, name: nuclei, method: classic, channel: nuclei, settings: {threshold: otsu}}
      - {step: secondary, name: cells, from: nuclei, kind: expand, distance: 2.0}
      - {step: measure, objects: [nuclei, cells]}

Its **hash** covers what changes results: the adapter, the contract and the steps, in canonical
form (keys sorted, integral floats written as integers, so `1.0` and `1` and JSON vs YAML give
the same hash). The name, version number and description are labels: changing them does not
change the hash, so a renamed pipeline reuses its cached results.
"""
from __future__ import annotations

import hashlib
import json
from pathlib import Path
from typing import Any

import yaml
from pydantic import BaseModel, ConfigDict, Field, field_validator

FORMAT_VERSION = 1
ADAPTERS = ("ibif-napari", "vtea-core", "external-command", "deconvolution", "cell-typing")
INFORMATIONAL_PROTOCOL_KEYS = ("created", "environment", "source")


class Requires(BaseModel):
    model_config = ConfigDict(extra="forbid")
    modality: list[str] = []
    qc: list[str] = ["passed"]
    channels: dict[str, str | list[str]] = {}       # role -> marker, or any of several markers
    voxel_size_um: dict[str, list[float]] = {}      # "z" / "xy" -> [min, max]

    @field_validator("voxel_size_um")
    @classmethod
    def _ranges(cls, v):
        for axis, rng in v.items():
            if axis not in ("z", "xy"):
                raise ValueError(f"voxel_size_um axes are z and xy, not {axis!r}")
            if len(rng) != 2 or rng[0] > rng[1]:
                raise ValueError(f"voxel_size_um.{axis} must be [min, max]")
        return v


class PipelineSpec(BaseModel):
    model_config = ConfigDict(extra="forbid")
    metaatlas_pipeline_version: int = FORMAT_VERSION
    name: str = Field(min_length=1, max_length=128, pattern=r"^[A-Za-z0-9][A-Za-z0-9_.\-]*$")
    version: int = Field(ge=1)
    description: str = ""
    adapter: str
    requires: Requires = Requires()
    steps: list[dict[str, Any]] = Field(min_length=1)
    outputs: dict[str, Any] = {}

    @field_validator("adapter")
    @classmethod
    def _adapter(cls, v):
        if v not in ADAPTERS:
            raise ValueError(f"adapter must be one of {', '.join(ADAPTERS)}")
        return v

    @field_validator("metaatlas_pipeline_version")
    @classmethod
    def _format(cls, v):
        if v != FORMAT_VERSION:
            raise ValueError(f"this metaatlas reads pipeline format {FORMAT_VERSION}, not {v}")
        return v

    @property
    def ref(self) -> str:
        return f"{self.name}@{self.version}"

    def computational(self) -> dict:
        """What the hash covers."""
        d = self.model_dump(mode="json")
        return {k: d[k] for k in ("metaatlas_pipeline_version", "adapter", "requires", "steps", "outputs")}

    def hash(self) -> str:
        return digest(self.computational())

    def step_hash(self, index: int) -> str:
        return digest({"adapter": self.adapter, "step": self.steps[index]})


def normalise(value):
    """Canonical JSON values: integral floats as ints, tuples as lists, keys as strings."""
    if isinstance(value, bool) or value is None or isinstance(value, str):
        return value
    if isinstance(value, float):
        if value != value or value in (float("inf"), float("-inf")):
            raise ValueError("pipeline parameters cannot be NaN or infinite")
        return int(value) if value.is_integer() else value
    if isinstance(value, int):
        return value
    if isinstance(value, dict):
        return {str(k): normalise(v) for k, v in value.items()}
    if isinstance(value, (list, tuple)):
        return [normalise(v) for v in value]
    if hasattr(value, "item"):  # numpy scalar
        return normalise(value.item())
    raise TypeError(f"not a pipeline parameter value: {type(value).__name__}")


def canonical(value) -> str:
    return json.dumps(normalise(value), sort_keys=True, separators=(",", ":"), ensure_ascii=False)


def digest(value) -> str:
    return hashlib.sha256(canonical(value).encode("utf-8")).hexdigest()


def load(path) -> PipelineSpec:
    """A spec from a YAML or JSON file. A vtea-core step may name a protocol file
    (`protocol: x.vtea.json`), and a cell-typing step a marker table (`markers: x.csv`); they are
    inlined, so the hash covers their content. A table of labelled cells (`labelled: x.csv`) is
    too large for that, so its SHA-256 is added."""
    path = Path(path)
    text = path.read_text(encoding="utf-8")
    data = json.loads(text) if path.suffix.lower() == ".json" else yaml.safe_load(text)
    if not isinstance(data, dict):
        raise ValueError(f"{path}: a pipeline spec is a mapping")
    for step in data.get("steps") or []:
        if isinstance(step, dict) and isinstance(step.get("protocol"), str):
            p = Path(step["protocol"])
            p = p if p.is_absolute() else path.parent / p
            protocol = json.loads(p.read_text(encoding="utf-8"))
            # informational fields that change on every save without changing results
            for key in INFORMATIONAL_PROTOCOL_KEYS:
                protocol.pop(key, None)
            step["protocol"] = protocol
            step.setdefault("protocol_file", p.name)
        if isinstance(step, dict) and isinstance(step.get("markers"), str):     # a marker table (cell-typing)
            from .typing import read_markers
            p = Path(step["markers"])
            p = p if p.is_absolute() else path.parent / p
            step["markers"] = read_markers(p)
            step.setdefault("markers_file", p.name)
        if isinstance(step, dict) and isinstance(step.get("labelled"), str):    # labelled cells (cell-typing)
            from .typing import file_digest
            p = path.parent / step["labelled"]
            if p.exists():
                step["labelled_sha256"] = file_digest(p)
    return PipelineSpec(**data)
