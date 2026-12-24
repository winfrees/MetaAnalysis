"""Planning a pipeline run (M3; the cohort-level planner of M4 builds on this).

For each dataset that fits the pipeline's input contract, every step gets its cache key before
anything runs, so the plan says exactly what is cached, what will run and what is excluded,
and why.
"""
from __future__ import annotations

import datetime
import json
import platform
import sys
import uuid
from dataclasses import asdict, dataclass, field
from pathlib import Path

import pandas as pd

from .. import __version__
from ..catalog.manifest import uri_to_path
from ..pipelines import contract
from ..pipelines.adapters import adapter as get_adapter
from ..pipelines.spec import PipelineSpec, digest
from .cache import Cache


@dataclass
class StepPlan:
    index: int
    name: str
    key: str
    deps: dict[str, str]
    cached: bool


@dataclass
class DatasetTask:
    """Everything a worker needs to run one dataset, with no database access."""

    run_id: str
    dataset: dict
    channels: list[dict]
    roles: dict[str, int]
    files: list[dict]
    image_path: str | None
    image_axes: str | None
    steps: list[StepPlan]
    spec: dict
    cache_root: str
    objects_root: str
    seed: int
    inputs_digest: str

    def to_json(self):
        return json.dumps(asdict(self), indent=1, default=str)

    @classmethod
    def from_json(cls, text):
        d = json.loads(text)
        d["steps"] = [StepPlan(**s) for s in d["steps"]]
        return cls(**d)


@dataclass
class Plan:
    run_id: str
    spec: PipelineSpec
    fits: list[contract.Fit]
    tasks: list[DatasetTask] = field(default_factory=list)

    @property
    def excluded(self):
        return [f for f in self.fits if not f.ok]

    def table(self) -> pd.DataFrame:
        rows = []
        for t in self.tasks:
            for s in t.steps:
                rows.append({"dataset": t.dataset["id"], "step": s.name, "status": "cached" if s.cached else "to run",
                             "key": s.key[:16]})
        for f in self.excluded:
            rows.append({"dataset": f.dataset, "step": "", "status": "excluded", "key": "", "reasons": "; ".join(f.reasons)})
        return pd.DataFrame(rows, columns=["dataset", "step", "status", "key", "reasons"])

    def to_run(self) -> list[tuple[str, str]]:
        return [(t.dataset["id"], s.name) for t in self.tasks for s in t.steps if not s.cached]

    def summary(self):
        n = sum(len(t.steps) for t in self.tasks)
        cached = n - len(self.to_run())
        return (f"{self.spec.ref}: {len(self.tasks)} dataset(s) fit, {len(self.excluded)} excluded; "
                f"{n} step(s): {cached} cached, {n - cached} to run")


def _clean(rec):
    return {k: v for k, v in rec.items() if not k.startswith("_")}


def environment():
    return {"metaatlas": __version__, "python": sys.version.split()[0], "platform": platform.platform()}


def new_run_id():
    return datetime.datetime.now(datetime.timezone.utc).strftime("%Y%m%dT%H%M%SZ") + "-" + uuid.uuid4().hex[:6]


def results_root(store_dir: Path, spec: PipelineSpec) -> Path:
    """Where a pipeline's object tables go: one object store per pipeline version."""
    return Path(store_dir) / "pipelines" / spec.ref / "objects"


def make_plan(catalog, spec: PipelineSpec, datasets=None, seed=0, image_axes=None, release=None) -> Plan:
    if catalog.store_dir is None:
        raise ValueError("running a pipeline needs a store folder (open the catalogue with store_dir=…)")
    adapter = get_adapter(spec.adapter)
    names = adapter.steps(spec)
    versions = adapter.versions()
    cache = Cache(Path(catalog.store_dir) / "cache")
    fits = contract.check_all(catalog, spec, datasets, release=release)
    ds = {d["id"]: d for d in catalog.records("dataset", release=release)}
    files = catalog.records("file", release=release)
    chans = catalog.records("channel", release=release)
    plan = Plan(new_run_id(), spec, fits)
    for fit in fits:
        if not fit.ok:
            continue
        d = ds[fit.dataset]
        dfiles = [_clean(f) for f in files if f["dataset"] == d["id"]]
        raw = [f for f in dfiles if f.get("role") == "raw" or f.get("format") == "image"]
        image = raw[0] if raw else None
        dch = sorted((_clean(c) for c in chans if c["dataset"] == d["id"]), key=lambda c: int(c["index"]))
        inputs = {  # what can change a result: not names, notes or QC state
            "voxel": [d.get("voxel_z_um"), d.get("voxel_y_um"), d.get("voxel_x_um")],
            "image": {"sha256": image["sha256"], "axes": image_axes} if image else None,
            "labels": sorted((f["path"], f["sha256"]) for f in dfiles if f.get("role") == "labels"),
            "channels": [{"index": c["index"], "name": c["name"], "marker": c.get("marker")} for c in dch],
            "roles": fit.channels,
        }
        omics = sorted((f["path"], f["sha256"]) for f in dfiles if f.get("role") == "omics")
        if omics:                       # spot and count data (E2.5): their checksums are inputs too
            inputs["omics"] = omics
        if hasattr(adapter, "inputs"):  # what the adapter reads from the store
            inputs["store"] = adapter.inputs(catalog.store_dir, spec, d["id"])
        inputs_digest = digest(inputs)
        steps, keys = [], {}
        for i, name in enumerate(names):
            deps = {n: keys[n] for n in adapter.depends(spec, i)}
            missing = [n for n in adapter.depends(spec, i) if n not in keys]
            if missing:
                raise ValueError(f"step {name!r} reads {', '.join(missing)}, which no earlier step makes")
            key = digest({"adapter": spec.adapter, "step": spec.steps[i], "deps": deps, "inputs": inputs_digest,
                          "versions": versions, "seed": seed})
            keys[name] = key
            steps.append(StepPlan(i, name, key, deps, cache.has(key)))
        plan.tasks.append(DatasetTask(
            plan.run_id, _clean(d), dch, fit.channels, dfiles,
            str(uri_to_path(image["uri"])) if image else None, image_axes, steps,
            spec.model_dump(mode="json"), str(cache.root), str(results_root(catalog.store_dir, spec)),
            seed, inputs_digest))
    return plan
