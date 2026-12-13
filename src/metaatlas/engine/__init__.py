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
import time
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

    def run(self, plan: Plan, executor="serial", workers=None, slurm_config=None, progress=None,
            retries: int = 0, backoff_seconds: float = 5.0, priority: dict | None = None) -> dict:
        """Run a plan. Failed datasets are tried again up to `retries` times, waiting
        `backoff_seconds`, then twice that, … in between. `priority` (dataset -> number) runs
        higher numbers first. `cancel(run_id)` stops the run before each dataset's next step."""
        ex = make_executor(executor, workers, slurm_config) if isinstance(executor, str) else executor
        run_dir = self.store / "runs" / plan.run_id
        (run_dir / "tasks").mkdir(parents=True)
        plan.table().to_csv(run_dir / "plan.csv", index=False)
        tasks = sorted(plan.tasks, key=lambda t: -(priority or {}).get(t.dataset["id"], 0))
        files = []
        for i, t in enumerate(tasks):
            f = run_dir / "tasks" / f"{i:05d}.json"
            f.write_text(t.to_json(), encoding="utf-8", newline="\n")
            files.append(f)
        started = _now()
        results = {r["dataset"]: dict(r, attempts=1) for r in (ex.run(run_dir, files, progress) if files else [])}
        by_dataset = {json.loads(f.read_text(encoding="utf-8"))["dataset"]["id"]: f for f in files}
        for attempt in range(retries):
            failed = [d for d, r in results.items() if r["status"] == "failed"]
            if not failed or (run_dir / "CANCEL").exists():
                break
            time.sleep(backoff_seconds * 2 ** attempt)
            again = ex.run(run_dir, [by_dataset[d] for d in failed], progress)
            for r in again:
                results[r["dataset"]] = dict(r, attempts=attempt + 2)
        results = [results[d] for d in by_dataset if d in results]
        from ..pipelines.adapters import adapter as get_adapter
        adapter = get_adapter(plan.spec.adapter)
        if hasattr(adapter, "collect"):             # e.g. deconvolution results into their store (E2.5)
            for r in results:
                if r["status"] != "ok" or not r.get("steps"):
                    continue
                key = r["steps"][-1]["key"]
                try:
                    m = adapter.collect(self.catalog, plan.spec, r["dataset"], self.cache.path(key), key)
                    r["stored"] = m.get("key") if m else None
                except ValueError as e:
                    r["status"], r["error"] = "failed", f"storing the result: {e}"
        record = {"run_id": plan.run_id, "pipeline": plan.spec.ref, "pipeline_hash": plan.spec.hash(),
                  "executor": ex.name, "started": started, "finished": _now(),
                  "datasets": len(plan.tasks), "excluded": [{"dataset": f.dataset, "reasons": f.reasons}
                                                            for f in plan.excluded],
                  "results": results,
                  "summary": {s: sum(r["status"] == s for r in results) for s in ("ok", "failed", "cancelled")},
                  "objects": str(results_root(self.store, plan.spec))}
        (run_dir / "run.json").write_text(json.dumps(record, indent=1, default=str) + "\n",
                                          encoding="utf-8", newline="\n")
        return record

    def cancel(self, run_id):
        """Ask a running run to stop: each dataset stops before its next step. For a SLURM run,
        the job is also cancelled with scancel."""
        run_dir = self.store / "runs" / run_id
        if not run_dir.exists():
            raise ValueError(f"no run {run_id!r}")
        (run_dir / "CANCEL").write_text(_now() + "\n", encoding="utf-8")
        job = run_dir / "slurm_job.txt"
        if job.exists():
            import subprocess
            subprocess.run(["scancel", job.read_text(encoding="utf-8").strip()], capture_output=True)

    def estimate(self, plan: Plan) -> dict:
        """Expected run time of the steps to run, from how long the same steps took before
        (on any dataset): the sum of their median times, and how many have no history."""
        import statistics

        from ..pipelines.adapters import adapter as get_adapter
        from ..pipelines.spec import digest
        timings = self.cache.timings()
        adapter = get_adapter(plan.spec.adapter)
        total, unknown = 0.0, 0
        for t in plan.tasks:
            for s in t.steps:
                if s.cached:
                    continue
                seen = timings.get(digest({"adapter": adapter.name, "step": plan.spec.steps[s.index]}))
                if seen:
                    total += statistics.median(seen)
                else:
                    unknown += 1
        return {"seconds": round(total, 1), "steps_without_history": unknown,
                "steps_to_run": len(plan.to_run())}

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
