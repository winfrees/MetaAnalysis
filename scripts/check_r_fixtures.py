"""Compare R's freshly written reference values with the committed ones, within a tolerance.

`scripts/make_stats_fixtures.py` overwrites the fixtures in the working tree. The last digits of R's
numbers change with the machine and its BLAS, so equal text is too strict: this compares every
number with the committed one (`git show REV:FILE`) to a relative tolerance. The default, 1e-6, is
100 times stricter than the closest comparison VV-STAT-07 makes with these values.

    python scripts/make_stats_fixtures.py && python scripts/check_r_fixtures.py
"""
from __future__ import annotations

import argparse
import io
import subprocess
import sys
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
FOLDER = "src/metaatlas/vv/fixtures/stats"
TOLERANCE = 1e-6


def differences(new: pd.DataFrame, old: pd.DataFrame, tol=TOLERANCE) -> tuple[list[str], float]:
    """What differs between two tables (columns, rows, text, numbers beyond the relative tolerance),
    and the largest relative difference of their numbers."""
    if list(new.columns) != list(old.columns) or len(new) != len(old):
        return [f"another shape or other columns: {list(new.columns)} × {len(new)}, "
                f"committed {list(old.columns)} × {len(old)}"], np.inf
    out, worst = [], 0.0
    for c in new.columns:
        if not (pd.api.types.is_numeric_dtype(new[c]) and pd.api.types.is_numeric_dtype(old[c])):
            if not new[c].astype(str).equals(old[c].astype(str)):
                out.append(f"{c}: other values")
            continue
        a, b = new[c].to_numpy(float), old[c].to_numpy(float)
        same = (a == b) | (np.isnan(a) & np.isnan(b))
        with np.errstate(divide="ignore", invalid="ignore"):
            rel = np.where(same, 0.0, np.abs(a - b) / np.maximum(np.abs(a), np.abs(b)))
        rel = np.where(np.isfinite(rel), rel, np.inf)          # NaN or infinite on one side only
        worst = max(worst, float(rel.max(initial=0.0)))
        out += [f"{c}, row {i + 1}: {a[i]!r}, committed {b[i]!r}" for i in np.flatnonzero(rel > tol)]
    return out, worst


def main(argv=None) -> int:
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--tolerance", type=float, default=TOLERANCE)
    p.add_argument("--rev", default="HEAD", help="the commit to compare with")
    a = p.parse_args(argv)
    names = subprocess.run(["git", "ls-tree", "--name-only", a.rev, FOLDER + "/"], cwd=ROOT, check=True,
                           capture_output=True, text=True).stdout.split()
    names = [n for n in names if n.endswith("_r.csv")]
    if not names:
        print(f"no reference values (*_r.csv) in {FOLDER} at {a.rev}")
        return 1
    bad = False
    for n in names:
        old = subprocess.run(["git", "show", f"{a.rev}:{n}"], cwd=ROOT, check=True, capture_output=True).stdout
        diff, worst = differences(pd.read_csv(ROOT / n), pd.read_csv(io.BytesIO(old)), a.tolerance)
        print(f"{Path(n).name}: largest relative difference {worst:.1e} (tolerance {a.tolerance:g})")
        for d in diff:
            print(f"  {d}")
        bad |= bool(diff)
    return int(bad)


if __name__ == "__main__":
    sys.exit(main())
