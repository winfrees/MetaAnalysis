"""Run one dataset's task: every step not in the cache, then its object table.

The same function runs in-process, in a local process pool and in a SLURM array job
(`python -m metaatlas.engine.worker RUN_FOLDER INDEX`), so every executor runs the same code.
A worker needs no database: everything it needs is in the task file.
"""
from __future__ import annotations

import contextlib
import datetime
import io
import json
import os
import platform
import socket
import sys
import time
import traceback
from pathlib import Path

import numpy as np

from ..objects import ObjectStore
from ..pipelines.adapters import StepContext
from ..pipelines.adapters import adapter as get_adapter
from ..pipelines.spec import PipelineSpec, digest
from .cache import Cache
from .plan import DatasetTask, environment


def _now():
    return datetime.datetime.now(datetime.timezone.utc).isoformat(timespec="milliseconds")


def _sha(path):
    import hashlib
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for block in iter(lambda: f.read(1 << 20), b""):
            h.update(block)
    return h.hexdigest()


def run_step(task: DatasetTask, step, cache: Cache, executor: str) -> dict:
    """Run one step into the cache; returns its provenance record."""
    spec = PipelineSpec(**task.spec)
    adapter = get_adapter(spec.adapter)
    if task.image_path and Path(task.image_path).exists():
        image_sha = _sha(task.image_path)
        expected = next((f["sha256"] for f in task.files if f.get("role") == "raw" or f.get("format") == "image"), None)
        if expected and image_sha != expected:
            raise RuntimeError(f"{task.dataset['id']}: the image changed since it was registered "
                               f"(SHA-256 {image_sha[:12]}…, catalogue {expected[:12]}…); re-import it")
    tmp = cache.begin()
    log = io.StringIO()
    started, t0 = _now(), time.perf_counter()
    try:
        np.random.seed(task.seed)
        ctx = StepContext(task.dataset, task.channels, task.roles,
                          Path(task.image_path) if task.image_path else None, task.image_axes,
                          {n: cache.path(k) for n, k in step.deps.items()}, tmp, task.files,
                          store=Path(task.cache_root).parent)
        with contextlib.redirect_stdout(log), contextlib.redirect_stderr(log):
            adapter.run(spec, step.index, ctx)
    except BaseException:
        cache.abort(tmp)
        raise
    record = {
        "key": step.key, "run_id": task.run_id, "executor": executor,
        "pipeline": {"name": spec.name, "version": spec.version, "hash": spec.hash(), "spec": task.spec},
        "step": {"index": step.index, "name": step.name, "spec": spec.steps[step.index],
                 "digest": digest({"adapter": spec.adapter, "step": spec.steps[step.index]})},
        "adapter": {"name": spec.adapter, "versions": adapter.versions()},
        "dataset": task.dataset, "channels": task.channels, "roles": task.roles,
        "inputs": {"image": {"path": task.image_path, "axes": task.image_axes,
                             "sha256": next((f["sha256"] for f in task.files
                                             if f.get("role") == "raw" or f.get("format") == "image"), None)},
                   "files": task.files,
                   "steps": step.deps, "digest": task.inputs_digest},
        "seed": task.seed, "environment": environment(),
        "host": socket.gethostname(), "pid": os.getpid(),
        "started": started, "finished": _now(), "seconds": round(time.perf_counter() - t0, 3),
        "log": log.getvalue()[-20000:],
    }
    if log.getvalue():
        (tmp / "log.txt").write_text(log.getvalue(), encoding="utf-8")
    cache.commit(tmp, step.key, record)
    return record


def reproduce(cache_root, key) -> dict:
    """Run a cached step again from its provenance record alone, in a scratch cache, and
    compare the outputs' checksums with the record's (requirement VV-EXEC-05)."""
    import shutil
    import tempfile

    from .plan import StepPlan
    cache = Cache(cache_root)
    rec = cache.record(key)
    scratch = Path(tempfile.mkdtemp(prefix="metaatlas-reproduce-"))
    try:
        tmp_cache = Cache(scratch / "cache")
        for dep_key in rec["inputs"]["steps"].values():   # the inputs it read, from the real cache
            target = tmp_cache.path(dep_key)
            target.parent.mkdir(parents=True, exist_ok=True)
            shutil.copytree(cache.path(dep_key), target)
        task = DatasetTask(rec["run_id"], rec["dataset"], rec["channels"], rec["roles"], rec["inputs"]["files"],
                           rec["inputs"]["image"]["path"], rec["inputs"]["image"]["axes"],
                           [], rec["pipeline"]["spec"], str(tmp_cache.root), str(scratch / "objects"),
                           rec["seed"], rec["inputs"]["digest"])
        step = StepPlan(rec["step"]["index"], rec["step"]["name"], key, rec["inputs"]["steps"], False)
        run_step(task, step, tmp_cache, "reproduce")
        actual = tmp_cache.record(key)["outputs"]
        return {"key": key, "match": actual == rec["outputs"], "expected": rec["outputs"], "actual": actual}
    finally:
        shutil.rmtree(scratch, ignore_errors=True)


def run_task(task: DatasetTask, executor="serial", cancel: Path | None = None) -> dict:
    """Run a dataset's steps (skipping cached ones) and write its object table. If the file
    `cancel` appears, the task stops before its next step (status "cancelled")."""
    cache = Cache(task.cache_root)
    spec = PipelineSpec(**task.spec)
    out = {"dataset": task.dataset["id"], "run_id": task.run_id, "executor": executor, "steps": [],
           "started": _now(), "status": "ok", "error": None, "rows": None, "host": socket.gethostname()}
    try:
        for step in task.steps:
            if cancel is not None and cancel.exists():
                out["status"] = "cancelled"
                out["finished"] = _now()
                return out
            if cache.has(step.key):
                out["steps"].append({"name": step.name, "key": step.key, "status": "cached"})
                continue
            rec = run_step(task, step, cache, executor)
            out["steps"].append({"name": step.name, "key": step.key, "status": "ran", "seconds": rec["seconds"]})
        adapter = get_adapter(spec.adapter)
        folders = {s.name: cache.path(s.key) for s in task.steps}
        table = adapter.objects(spec, folders, task.dataset, task.channels)
        if table is not None:
            final = task.steps[-1].key
            store = ObjectStore(task.objects_root)
            meta = store.meta(task.dataset["id"])
            if not meta or meta.get("ingest_key") != final:
                store.write(table, final, {}, [{"path": f["path"], "sha256": f["sha256"]} for f in task.files],
                            extra={"pipeline": spec.ref, "pipeline_hash": spec.hash(),
                                   "steps": {s.name: s.key for s in task.steps},
                                   **({"typed_from": table.typed_from} if table.typed_from else {})})
            out["rows"] = len(table.frame)
    except Exception as e:
        out["status"], out["error"] = "failed", f"{type(e).__name__}: {e}"
        out["traceback"] = traceback.format_exc()
    out["finished"] = _now()
    return out


def run_task_file(path, executor="local") -> dict:
    task = DatasetTask.from_json(Path(path).read_text(encoding="utf-8"))
    run_dir = Path(path).parent.parent
    result = run_task(task, executor, cancel=run_dir / "CANCEL")
    write_result(run_dir / "results", task.dataset["id"], result)
    return result


def write_result(folder: Path, dataset: str, result: dict):
    folder.mkdir(parents=True, exist_ok=True)
    tmp = folder / f".{dataset}.json.tmp"
    tmp.write_text(json.dumps(result, indent=1, default=str) + "\n", encoding="utf-8", newline="\n")
    os.replace(tmp, folder / f"{dataset}.json")


def main(argv=None):
    """python -m metaatlas.engine.worker RUN_FOLDER INDEX  (a SLURM array task)."""
    argv = sys.argv[1:] if argv is None else argv
    run_dir, index = Path(argv[0]), int(argv[1])
    tasks = sorted((run_dir / "tasks").glob("*.json"))
    result = run_task_file(tasks[index], executor=f"slurm:{os.environ.get('SLURM_JOB_ID', '?')}")
    print(json.dumps({"dataset": result["dataset"], "status": result["status"], "host": platform.node()}))
    return 0 if result["status"] == "ok" else 1


if __name__ == "__main__":
    sys.exit(main())
