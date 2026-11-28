"""The V&V suite itself: the quick suite passes, and the requirements document is current."""
from pathlib import Path

import pytest

from metaatlas.vv import report
from metaatlas.vv.requirements import REQUIREMENTS, gated, markdown
from metaatlas.vv.run import run, strict_ok

ROOT = Path(__file__).resolve().parents[1]


@pytest.mark.req(*[r.id for r in gated() if not r.planned])
def test_quick_suite_passes(atlas, tmp_path):
    doc = run(atlas, tmp_path / "results")
    failed = {r["id"]: r["criteria"] or r["notes"] for r in doc["requirements"]
              if r["gated"] and r["status"] != "PASS"}
    assert strict_ok(doc), failed
    html = report.write(tmp_path / "results")
    assert html.exists() and "PASSED" in html.read_text()


def test_requirements_doc_is_current():
    assert (ROOT / "docs" / "vv" / "requirements.md").read_text() == markdown(), \
        "run: metaatlas-vv requirements > docs/vv/requirements.md"


def test_every_goal_and_requirement_traced():
    ids = [r.id for r in REQUIREMENTS]
    assert len(ids) == len(set(ids))
    assert {g for r in REQUIREMENTS for g in r.goals} == {f"G{i}" for i in range(1, 8)}
    from metaatlas.vv.checks.catalog import CHECKS
    assert all(r.check in CHECKS for r in REQUIREMENTS if not r.planned)
