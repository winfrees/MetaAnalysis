"""Executors (task M3.7): where dataset tasks run.

- `SerialExecutor`: in this process, one dataset after another (tests, small runs, debugging).
- `LocalExecutor`: a pool of worker processes on this machine.
- `SlurmExecutor`: a SLURM array job, one array task per dataset, on a cluster whose nodes
  share the store's file system with the machine that submits it. Run it on the login node
  (or any host with `sbatch`). Results are collected from the run folder.

Every executor runs the same worker code (`engine.worker.run_task`) on the same task files,
so the results do not depend on where they ran (requirement VV-EXEC-03). The IBIF facility
GPU server is not yet an executor; Cellpose steps can run on a SLURM GPU partition meanwhile.
"""
from __future__ import annotations

import json
import os
import re
import shlex
import subprocess
import sys
import time
from concurrent.futures import ProcessPoolExecutor
from dataclasses import dataclass, field
from multiprocessing import get_context
from pathlib import Path

from .worker import run_task, run_task_file


class SerialExecutor:
    name = "serial"

    def run(self, run_dir: Path, task_files: list[Path], progress=None) -> list[dict]:
        out = []
        for i, f in enumerate(task_files):
            out.append(run_task_file(f, executor=self.name))
            if progress:
                progress(i + 1, len(task_files))
        return out


class LocalExecutor:
    name = "local"

    def __init__(self, workers: int | None = None):
        self.workers = workers or max(1, (os.cpu_count() or 2) - 1)

    def run(self, run_dir: Path, task_files: list[Path], progress=None) -> list[dict]:
        out = []
        # spawn: the same behaviour on Linux, macOS and Windows, and no forked database handles
        with ProcessPoolExecutor(self.workers, mp_context=get_context("spawn")) as pool:
            futures = [pool.submit(run_task_file, str(f), self.name) for f in task_files]
            for i, fut in enumerate(futures):
                out.append(fut.result())
                if progress:
                    progress(i + 1, len(task_files))
        return out


@dataclass
class SlurmConfig:
    partition: str | None = None
    time: str = "04:00:00"
    mem: str = "16G"
    cpus: int = 4
    gpus: int = 0
    max_parallel: int | None = None
    account: str | None = None
    extra: list[str] = field(default_factory=list)       # more #SBATCH lines, e.g. "--qos=short"
    setup: list[str] = field(default_factory=list)       # shell lines before the worker (module load …)
    python: str = sys.executable
    poll_seconds: float = 10.0
    timeout_hours: float = 72.0
    sbatch: str | list[str] = "sbatch"   # a command; a list for one with arguments
    squeue: str | list[str] = "squeue"

    @classmethod
    def load(cls, path):
        import yaml
        return cls(**(yaml.safe_load(Path(path).read_text(encoding="utf-8")) or {}))


class SlurmExecutor:
    name = "slurm"

    def __init__(self, config: SlurmConfig | None = None):
        self.config = config or SlurmConfig()

    def script(self, run_dir: Path, n: int) -> str:
        """The job script. It runs on the cluster's (Linux) nodes, so its paths are POSIX."""
        c = self.config
        array = f"0-{n - 1}" + (f"%{c.max_parallel}" if c.max_parallel else "")
        rd = Path(run_dir).as_posix()
        lines = ["#!/bin/bash", f"#SBATCH --job-name=metaatlas-{Path(run_dir).name}", f"#SBATCH --array={array}",
                 f"#SBATCH --output={rd}/logs/%a.out", f"#SBATCH --time={c.time}",
                 f"#SBATCH --mem={c.mem}", f"#SBATCH --cpus-per-task={c.cpus}"]
        if c.partition:
            lines.append(f"#SBATCH --partition={c.partition}")
        if c.account:
            lines.append(f"#SBATCH --account={c.account}")
        if c.gpus:
            lines.append(f"#SBATCH --gres=gpu:{c.gpus}")
        lines += [f"#SBATCH {e}" for e in c.extra]
        lines += ["set -e", *c.setup,
                  f"{shlex.quote(c.python)} -m metaatlas.engine.worker {shlex.quote(rd)} $SLURM_ARRAY_TASK_ID"]
        return "\n".join(lines) + "\n"

    def run(self, run_dir: Path, task_files: list[Path], progress=None) -> list[dict]:
        (run_dir / "logs").mkdir(exist_ok=True)
        script = run_dir / "job.sbatch"
        script.write_text(self.script(run_dir, len(task_files)), encoding="utf-8", newline="\n")
        proc = subprocess.run([*_cmd(self.config.sbatch), str(script)], capture_output=True, text=True)
        if proc.returncode != 0:
            raise RuntimeError(f"sbatch failed: {proc.stderr.strip() or proc.stdout.strip()}")
        m = re.search(r"(\d+)", proc.stdout)
        job = m.group(1) if m else "?"
        (run_dir / "slurm_job.txt").write_text(job + "\n", encoding="utf-8", newline="\n")
        datasets = [json.loads(f.read_text(encoding="utf-8"))["dataset"]["id"] for f in task_files]
        results = run_dir / "results"
        deadline = time.time() + self.config.timeout_hours * 3600
        gone_since = None
        while True:
            done = [d for d in datasets if (results / f"{d}.json").exists()]
            if progress:
                progress(len(done), len(datasets))
            if len(done) == len(datasets):
                break
            if time.time() > deadline:
                raise TimeoutError(f"SLURM job {job}: {len(datasets) - len(done)} task(s) unfinished")
            if not self._running(job):
                # the job left the queue; give the file system a moment, then report what is missing
                gone_since = gone_since or time.time()
                if time.time() - gone_since > max(3 * self.config.poll_seconds, 5):
                    break
            time.sleep(self.config.poll_seconds)
        out = []
        for d, f in zip(datasets, task_files, strict=True):
            p = results / f"{d}.json"
            if p.exists():
                out.append(json.loads(p.read_text(encoding="utf-8")))
            else:
                log = run_dir / "logs" / f"{task_files.index(f)}.out"
                tail = log.read_text(encoding="utf-8", errors="replace")[-2000:] if log.exists() else ""
                out.append({"dataset": d, "status": "failed", "steps": [],
                            "error": f"SLURM task wrote no result (job {job}); log: {tail.strip()[-500:]}"})
        return out

    def _running(self, job):
        try:
            proc = subprocess.run([*_cmd(self.config.squeue), "-h", "-j", job], capture_output=True, text=True,
                                  timeout=60)
        except (OSError, subprocess.TimeoutExpired):
            return True  # cannot tell: keep waiting for results
        return proc.returncode == 0 and bool(proc.stdout.strip())


def _cmd(c):
    return shlex.split(c) if isinstance(c, str) else list(c)


def executor(name: str, workers=None, slurm_config=None):
    if name == "serial":
        return SerialExecutor()
    if name == "local":
        return LocalExecutor(workers)
    if name == "slurm":
        return SlurmExecutor(SlurmConfig.load(slurm_config) if slurm_config else SlurmConfig())
    raise ValueError(f"unknown executor {name!r} (serial, local, slurm)")


__all__ = ["LocalExecutor", "SerialExecutor", "SlurmConfig", "SlurmExecutor", "executor", "run_task"]
