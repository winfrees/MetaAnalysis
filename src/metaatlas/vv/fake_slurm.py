"""A stand-in for SLURM's sbatch and squeue, for testing the SLURM executor (VV-EXEC-03).

    python -m metaatlas.vv.fake_slurm sbatch job.sbatch     -> "Submitted batch job N"
    python -m metaatlas.vv.fake_slurm squeue -h -j N        -> a line while job N runs

`sbatch` reads the script's `#SBATCH --array=0-K` line and runs the script once per array
index with bash, in the background and one after another, with SLURM_ARRAY_TASK_ID and
SLURM_JOB_ID set and output to the script's `--output` pattern (`%a` = index). The job is
"in the queue" while that background process lives. Needs bash (Linux, macOS).
"""
from __future__ import annotations

import os
import re
import subprocess
import sys
import tempfile
from pathlib import Path

STATE = Path(os.environ.get("FAKE_SLURM_STATE", Path(tempfile.gettempdir()) / "metaatlas-fake-slurm"))


def sbatch(script: Path):
    text = script.read_text(encoding="utf-8")
    m = re.search(r"^#SBATCH --array=(\d+)-(\d+)", text, re.M)
    lo, hi = (int(m.group(1)), int(m.group(2))) if m else (0, 0)
    out = re.search(r"^#SBATCH --output=(.+)$", text, re.M)
    STATE.mkdir(parents=True, exist_ok=True)
    job = str(max([int(p.stem) for p in STATE.glob("*.pid")] + [4000]) + 1)
    pattern = out.group(1).strip() if out else str(script.parent / "%a.out")
    runner = "; ".join(
        f"SLURM_JOB_ID={job} SLURM_ARRAY_TASK_ID={i} bash {sh(script)} > {sh(pattern.replace('%a', str(i)))} 2>&1"
        for i in range(lo, hi + 1))
    proc = subprocess.Popen(["bash", "-c", runner], start_new_session=True,
                            stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
    (STATE / f"{job}.pid").write_text(str(proc.pid), encoding="utf-8")
    print(f"Submitted batch job {job}")


def squeue(job: str):
    pid_file = STATE / f"{job}.pid"
    if not pid_file.exists():
        return
    pid = int(pid_file.read_text(encoding="utf-8"))
    try:
        os.kill(pid, 0)
        done = Path(f"/proc/{pid}/stat").exists() and Path(f"/proc/{pid}/stat").read_text().split()[2] == "Z"
    except OSError:
        done = True
    if not done:
        print(f"{job} fake RUNNING")


def sh(s):
    import shlex
    return shlex.quote(str(s))


def main(argv=None):
    argv = sys.argv[1:] if argv is None else argv
    if argv[0] == "sbatch":
        sbatch(Path(argv[-1]))
    elif argv[0] == "squeue":
        squeue(argv[argv.index("-j") + 1])
    return 0


if __name__ == "__main__":
    sys.exit(main())
