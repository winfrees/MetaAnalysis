"""The V&V suite itself: the quick suite passes, and the requirements document is current."""
from pathlib import Path

import pytest

from metaatlas.vv import report
from metaatlas.vv.requirements import REQUIREMENTS, gated, markdown
from metaatlas.vv.run import run

ROOT = Path(__file__).resolve().parents[1]


MODULES = {"vtea-core": "vtea_core", "ibif-napari": "ibif_napari", "anndata": "anndata", "numpyro": "numpyro",
           "qt": "PySide6", "server": "fastapi"}


def _missing(req):
    """The optional tools (or the POSIX platform) a requirement needs that are not here."""
    import importlib.util
    import os
    return [n for n in req.needs if (os.name != "posix" if n == "posix"
                                     else importlib.util.find_spec(MODULES.get(n, n)) is None)]


@pytest.mark.req(*[r.id for r in gated() if not r.planned])
def test_quick_suite_passes(atlas, tmp_path):
    """Every gated requirement passes, except those whose optional tool is not installed here:
    the V&V workflow installs them all and runs with --strict."""
    from metaatlas.vv.requirements import BY_ID
    # few simulated studies: the calibration bands widen with them (the V&V workflow runs more,
    # the weekly calibration workflow the full numbers)
    small = {"int03_reps": 20, "stat_reps": 80, "stat_bayes_reps": 6, "stat_spatial_reps": 20, "stat_fdr_reps": 12,
             "bayes_warmup": 150, "bayes_samples": 300, "exp01_selections": 20, "pipe03_donors": 3,
             "xen05_reps": 20, "viz07_cells": 200_000, "nbh06_reps": 10, "nbh06_donors": 10}
    doc = run(atlas, tmp_path / "results", limits=small)
    failed = {r["id"]: r["criteria"] or r["notes"] for r in doc["requirements"]
              if r["gated"] and r["status"] != "PASS"
              and not (r["status"] == "NOT RUN" and _missing(BY_ID[r["id"]]))}
    assert not failed, failed
    html = report.write(tmp_path / "results")
    assert html.exists() and "PASSED" in html.read_text(encoding="utf-8")


def test_requirements_doc_is_current():
    assert (ROOT / "docs" / "vv" / "requirements.md").read_text(encoding="utf-8") == markdown(), \
        "run: metaatlas-vv requirements --out docs/vv/requirements.md"


def test_every_goal_and_requirement_traced():
    ids = [r.id for r in REQUIREMENTS]
    assert len(ids) == len(set(ids))
    assert {g for r in REQUIREMENTS for g in r.goals} == {f"G{i}" for i in range(1, 8)}
    from metaatlas.vv.run import CHECKS
    assert all(r.check in CHECKS for r in REQUIREMENTS if not r.planned)


def test_generated_truth_has_lf_line_endings(atlas):
    """VV-H-01 compares SHA-256 across operating systems: no file may get CRLF on Windows."""
    crlf = [p.name for p in atlas.rglob("*") if p.is_file() and p.suffix in (".csv", ".json", ".tsv")
            and b"\r\n" in p.read_bytes()]
    assert not crlf
