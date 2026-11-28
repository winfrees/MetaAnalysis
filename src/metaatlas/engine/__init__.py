"""Running pipelines across datasets (milestone M3).

    from metaatlas.engine import Engine
    engine = Engine(catalog)
    plan = engine.plan("cortex-immune-3d@3", datasets=None)    # contract, cache keys, cached / to run
    print(plan.summary()); plan.table()
    run = engine.run(plan, executor="local", workers=8)        # or "serial", "slurm"
    run["results"]                                             # per dataset: steps ran / cached, rows

Each run writes `<store>/runs/<run id>/`: `plan.csv`, `tasks/*.json` (one per dataset),
`results/*.json` and `run.json`. Each step's output and provenance is in the cache
(`engine.cache`), and the final object tables in `<store>/pipelines/<name>@<version>/objects/`.
"""
from __future__ import annotations

import datetime
import json
from pathlib import Path

from ..pipelines.spec import PipelineSpec
from .cache import Cache
from .executors import executor as make_executor
from .plan import Plan, make_plan, results_root


class Engine:
    def __init__(self, catalog):
        if catalog.store_dir is None:
            raise ValueError("the engine needs a store folder (open the catalogue with store_dir=…)")
        self.catalog = catalog
        self.store = Path(catalog.store_dir)
        self.cache = Cache(self.store / "cache")

    def spec(self, pipeline) -> PipelineSpec:
        if isinstance(pipeline, PipelineSpec):
            return pipeline
        return self.catalog.pipeline(pipeline)

    def plan(self, pipeline, datasets=None, where=None, cohorts=None, seed=0, image_axes=None,
             release=None) -> Plan:
        spec = self.spec(pipeline)
        if where or cohorts:
            view = self.catalog.datasets(where, cohorts, release=release)
            chosen = set(view["id"]) if len(view) else set()
            datasets = sorted(chosen if datasets is None else chosen & set(datasets))
        return make_plan(self.catalog, spec, datasets, seed=seed, image_axes=image_axes, release=release)

    def run(self, plan: Plan, executor="serial", workers=None, slurm_config=None, progress=None) -> dict:
        ex = make_executor(executor, workers, slurm_config) if isinstance(executor, str) else executor
        run_dir = self.store / "runs" / plan.run_id
        (run_dir / "tasks").mkdir(parents=True)
        plan.table().to_csv(run_dir / "plan.csv", index=False)
        files = []
        for i, t in enumerate(plan.tasks):
            f = run_dir / "tasks" / f"{i:05d}.json"
            f.write_text(t.to_json(), encoding="utf-8", newline="\n")
            files.append(f)
        started = _now()
        results = ex.run(run_dir, files, progress) if files else []
        record = {"run_id": plan.run_id, "pipeline": plan.spec.ref, "pipeline_hash": plan.spec.hash(),
                  "executor": ex.name, "started": started, "finished": _now(),
                  "datasets": len(plan.tasks), "excluded": [{"dataset": f.dataset, "reasons": f.reasons}
                                                            for f in plan.excluded],
                  "results": results,
                  "summary": {s: sum(r["status"] == s for r in results) for s in ("ok", "failed")},
                  "objects": str(results_root(self.store, plan.spec))}
        (run_dir / "run.json").write_text(json.dumps(record, indent=1, default=str) + "\n",
                                          encoding="utf-8", newline="\n")
        return record

    def runs(self):
        root = self.store / "runs"
        if not root.exists():
            return []
        return [json.loads((d / "run.json").read_text(encoding="utf-8"))
                for d in sorted(root.iterdir()) if (d / "run.json").exists()]

    def objects(self, pipeline):
        from ..objects import ObjectStore
        return ObjectStore(results_root(self.store, self.spec(pipeline)))


def _now():
    return datetime.datetime.now(datetime.timezone.utc).isoformat(timespec="seconds")


__all__ = ["Engine", "Plan"]
