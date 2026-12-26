"""The V&V suite itself: the quick suite passes, and the requirements document is current."""
from pathlib import Path

import pytest

from metaatlas.vv import report
from metaatlas.vv.requirements import (
    BY_ID,
    KNOWN_FAILURES,
    REQUIREMENTS,
    gated,
    known_failure,
    markdown,
)
from metaatlas.vv.run import excused, known, run, strict_ok

ROOT = Path(__file__).resolve().parents[1]


MODULES = {"vtea-core": "vtea_core", "ibif-napari": "ibif_napari", "anndata": "anndata", "numpyro": "numpyro",
           "qt": "PySide6", "server": "fastapi"}


def _missing(req):
    """The optional tools (or the POSIX platform) a requirement needs that are not here."""
    import importlib.util
    import os
    return [n for n in req.needs if (os.name != "posix" if n == "posix"
                                     else importlib.util.find_spec(MODULES.get(n, n)) is None)]


@pytest.mark.vv_suite
@pytest.mark.req(*[r.id for r in gated() if not r.planned])
def test_quick_suite_passes(atlas, tmp_path):
    """Every requirement with a check passes, except the criteria listed in KNOWN_FAILURES and the
    requirements whose optional tool is not installed here: the V&V workflow installs them all and
    runs with --strict."""
    # few simulated studies: the calibration bands widen with them (the V&V workflow runs more,
    # the weekly calibration workflow the full numbers)
    small = {"int03_reps": 20, "stat_reps": 80, "stat_bayes_reps": 6, "stat_spatial_reps": 20, "stat_fdr_reps": 12,
             "bayes_warmup": 150, "bayes_samples": 300, "exp01_selections": 20, "pipe03_donors": 3,
             "xen05_reps": 20, "viz07_cells": 200_000, "nbh06_reps": 10, "nbh06_donors": 10}
    doc = run(atlas, tmp_path / "results", limits=small)
    failed = {r["id"]: r["criteria"] or r["notes"] for r in doc["requirements"]
              if r["gated"] and r["status"] != "PASS" and not excused(r)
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


def _entry(rid, *criteria, status=None):
    """A result entry; criteria: (name, passed)."""
    status = status or ("PASS" if all(ok for _, ok in criteria) else "FAIL")
    return {"id": rid, "gated": True, "selected": True, "status": status, "criteria": [
        {"name": n, "passed": ok, "measured": "x", "limit": "",
         "known_failure": not ok and bool(known_failure(rid, n))} for n, ok in criteria]}


def test_gate_covers_every_check_and_allows_only_known_failures():
    assert {r.id for r in gated()} == {r.id for r in REQUIREMENTS if not r.planned}
    assert all(k.id in BY_ID and not BY_ID[k.id].planned and k.reason and k.next for k in KNOWN_FAILURES)
    k = KNOWN_FAILURES[0]
    name = k.criterion + ", more words"
    other = _entry("VV-CAT-01", ("fine", True))

    def ok(*entries):
        return strict_ok({"requirements": [other, *entries]})
    assert ok(_entry(k.id, (name, True), ("another", True)))
    assert ok(_entry(k.id, (name, False), ("another", True)))
    assert not ok(_entry(k.id, (name, False), ("another", False)))       # a new failure beside the known one
    assert not ok(_entry("VV-CAT-02", (name, False)))                     # the entry is for one requirement
    assert not ok(_entry(k.id, (name, False), status="NOT RUN")) and not ok(_entry(k.id, status="FAIL"))
    assert known({"requirements": [_entry(k.id, (name, False))]}) == ([(k.id, name, "x")], [])
    assert known({"requirements": [_entry(k.id, (name, True))]}) == ([], [k.id])


def test_peak_memory_is_in_gb_on_every_system():
    import numpy as np

    from metaatlas.vv.checks.unsupervised import _peak_gb
    held = np.ones(40_000_000)                                 # 0.3 GB
    assert held.nbytes / 1024 ** 3 < _peak_gb() < 64


def test_r_fixtures_are_compared_within_a_tolerance():
    import importlib.util

    import pandas as pd
    spec = importlib.util.spec_from_file_location("check_r_fixtures", ROOT / "scripts" / "check_r_fixtures.py")
    m = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(m)
    old = pd.DataFrame({"term": ["a", "b"], "p": [0.0, 3.42430125771193e-07], "x": [1.5, float("nan")]})
    new = old.assign(p=[0.0, 3.42430125773578e-07])
    assert m.differences(new, old)[0] == [] and 0 < m.differences(new, old)[1] < 1e-10
    assert len(m.differences(old.assign(p=[0.0, 3.4244e-07]), old)[0]) == 1
    assert m.differences(old.assign(x=[float("nan"), 1.5]), old)[0]      # a missing value on one side
    assert m.differences(old.assign(term=["a", "c"]), old)[0] and m.differences(old.iloc[:1], old)[0]


def test_generated_truth_has_lf_line_endings(atlas):
    """VV-H-01 compares SHA-256 across operating systems: no file may get CRLF on Windows."""
    crlf = [p.name for p in atlas.rglob("*") if p.is_file() and p.suffix in (".csv", ".json", ".tsv")
            and b"\r\n" in p.read_bytes()]
    assert not crlf


def test_shards_select_by_area_and_merge(tmp_path):
    """--only / --skip take IDs or areas; merge takes each requirement from the shard that ran it
    and leaves the rest NOT RUN, so a strict gate over the merge fails on a forgotten one."""
    import json

    import pytest

    from metaatlas.vv.run import chosen, merge, strict_ok
    assert chosen("VV-UNS-15", ["UNS"]) and not chosen("VV-UNS-15", ["UNS"], ["VV-UNS-15"])
    assert chosen("VV-CAT-01", None, ["UNS"]) and not chosen("VV-UNSX-01", ["UNS"]) and chosen("VV-A-1")

    def shard(name, statuses):
        reqs = [{"id": i, "gated": True, "status": st if sel else "NOT RUN", "selected": sel, "seconds": 1.0,
                 "tables": [f"tables/{i}.csv"] if sel else [], "notes": []}
                for i, (st, sel) in statuses.items()]
        (tmp_path / name / "tables").mkdir(parents=True)
        for r in reqs:
            for t in r["tables"]:
                (tmp_path / name / t).write_text("x\n")
        doc = {"milestone": "M6", "environment": {"database": "sqlite"}, "requirements": reqs}
        (tmp_path / name / "results.json").write_text(json.dumps(doc))
        return doc
    a = shard("a", {"VV-A-1": ("PASS", True), "VV-B-1": (None, False), "VV-C-1": (None, False)})
    shard("b", {"VV-A-1": (None, False), "VV-B-1": ("PASS", True), "VV-C-1": (None, False)})
    assert strict_ok(a, selected_only=True) and not strict_ok(a)
    doc = merge(tmp_path / "m", [tmp_path / "a", tmp_path / "b"])
    st = {r["id"]: r["status"] for r in doc["requirements"]}
    assert st == {"VV-A-1": "PASS", "VV-B-1": "PASS", "VV-C-1": "NOT RUN"} and not strict_ok(doc)
    assert (tmp_path / "m" / "tables" / "VV-B-1.csv").exists()
    shard("c", {"VV-A-1": (None, False), "VV-B-1": (None, False), "VV-C-1": ("PASS", True)})
    assert strict_ok(merge(tmp_path / "m2", [tmp_path / p for p in "abc"]))
    shard("d", {"VV-A-1": ("PASS", True), "VV-B-1": (None, False), "VV-C-1": (None, False)})
    with pytest.raises(ValueError, match="more than one shard"):
        merge(tmp_path / "m3", [tmp_path / "a", tmp_path / "d"])
