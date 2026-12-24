"""Where an analysis runs (E4.0): here, in a local process, or as a SLURM job (optionally on a
GPU node). Every route runs the same code (`python -m metaatlas.unsupervised.submit STORE REF`)
on the same store, so the results do not depend on where it ran.

    job = submit(catalog, "kidney-states@2", executor="slurm", slurm_config=SlurmConfig(partition="gpu"))
    status(catalog, job["id"])

Jobs are recorded in `<store>/analyses/<name>/jobs/<id>.json` (executor, command, SLURM job id,
the script, when). The run itself writes its run folder as usual.
"""
from __future__ import annotations

import datetime as dt
import json
import shlex
import subprocess
import sys
import uuid
from pathlib import Path


def _now():
    return dt.datetime.now(dt.timezone.utc).replace(microsecond=0).isoformat()


def command(catalog, ref, python=sys.executable) -> list[str]:
    store = str(catalog.url) if getattr(catalog, "url", None) and "://" in str(catalog.url) else str(catalog.store_dir)
    cmd = [python, "-m", "metaatlas.unsupervised.submit", store, ref]
    if "://" in store:
        cmd += ["--store-dir", str(catalog.store_dir)]
    return cmd


def slurm_script(catalog, ref, job_dir: Path, config) -> str:
    c = config
    lines = ["#!/bin/bash", f"#SBATCH --job-name=metaatlas-analysis-{ref.split('@')[0]}",
             f"#SBATCH --output={Path(job_dir).as_posix()}/slurm-%j.out", f"#SBATCH --time={c.time}",
             f"#SBATCH --mem={c.mem}", f"#SBATCH --cpus-per-task={c.cpus}"]
    if c.partition:
        lines.append(f"#SBATCH --partition={c.partition}")
    if c.account:
        lines.append(f"#SBATCH --account={c.account}")
    if c.gpus:
        lines.append(f"#SBATCH --gres=gpu:{c.gpus}")
    lines += [f"#SBATCH {e}" for e in c.extra]
    lines += ["set -e", *c.setup, " ".join(shlex.quote(x) for x in command(catalog, ref, c.python))]
    return "\n".join(lines) + "\n"


def submit(catalog, spec_or_ref, executor=None, slurm_config=None, wait=False) -> dict:
    """Register the spec (if given one) and run it: `executor` local (a separate process; with
    `wait`, until it ends) or slurm (sbatch; the spec's `compute.device: gpu` asks for one GPU
    unless the config already does). Default: the spec's `compute.executor`."""
    from . import Analyses
    a = Analyses(catalog)
    spec = a.get(spec_or_ref) if isinstance(spec_or_ref, str) else spec_or_ref
    ref = a.register(spec)
    executor = executor or spec.compute.executor
    jid = f"{dt.datetime.now(dt.timezone.utc):%Y%m%dT%H%M%S}-{uuid.uuid4().hex[:6]}"
    job_dir = Path(catalog.store_dir) / "analyses" / spec.name / "jobs"
    job_dir.mkdir(parents=True, exist_ok=True)
    rec = {"id": jid, "ref": ref, "executor": executor, "device": spec.compute.device, "submitted": _now()}
    if executor == "local":
        cmd = command(catalog, ref)
        log = open(job_dir / f"{jid}.log", "w", encoding="utf-8")  # noqa: SIM115 (the child writes to it)
        proc = subprocess.Popen(cmd, stdout=log, stderr=subprocess.STDOUT)
        rec.update(command=cmd, pid=proc.pid)
        if wait:
            rec["returncode"] = proc.wait()
            log.close()
    elif executor == "slurm":
        from dataclasses import replace

        from ..engine.executors import SlurmConfig, _cmd
        cfg = slurm_config or SlurmConfig()
        if spec.compute.device == "gpu" and not cfg.gpus:
            cfg = replace(cfg, gpus=1)
        script = job_dir / f"{jid}.sbatch"
        script.write_text(slurm_script(catalog, ref, job_dir, cfg), encoding="utf-8", newline="\n")
        proc = subprocess.run([*_cmd(cfg.sbatch), str(script)], capture_output=True, text=True)
        if proc.returncode != 0:
            raise RuntimeError(f"sbatch failed: {proc.stderr.strip() or proc.stdout.strip()}")
        import re
        m = re.search(r"(\d+)", proc.stdout)
        rec.update(script=str(script), slurm_job=m.group(1) if m else None, gpus=cfg.gpus)
    else:
        raise ValueError(f"unknown executor {executor!r} (local or slurm)")
    (job_dir / f"{jid}.json").write_text(json.dumps(rec, indent=1) + "\n", encoding="utf-8")
    return rec


def jobs(catalog, name=None) -> list[dict]:
    root = Path(catalog.store_dir) / "analyses"
    out = []
    for f in sorted(root.glob(f"{name or '*'}/jobs/*.json")):
        out.append(json.loads(f.read_text(encoding="utf-8")))
    return out


def main(argv=None):
    import argparse
    p = argparse.ArgumentParser(prog="python -m metaatlas.unsupervised.submit")
    p.add_argument("store")
    p.add_argument("ref")
    p.add_argument("--store-dir")
    a = p.parse_args(argv)
    from ..catalog import Catalog
    from . import Analyses
    with Catalog.open(a.store, store_dir=a.store_dir) as cat:
        r = Analyses(cat).run(a.ref)
    print(json.dumps({k: r[k] for k in ("run_id", "folder") if k in r}))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
