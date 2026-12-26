"""Run the V&V checks and write results.json, tables/*.csv; then the report."""
from __future__ import annotations

import datetime
import json
import platform
import sys
import time
import traceback
from dataclasses import asdict
from importlib import metadata
from pathlib import Path

from .. import __version__
from ..ontology import Ontologies
from .checks import Context
from .checks.adjacent import CHECKS as _ADJ
from .checks.catalog import CHECKS as _CATALOG
from .checks.deconv import CHECKS as _DEC
from .checks.experiments import CHECKS as _EXP
from .checks.gui import CHECKS as _GUI
from .checks.integration import CHECKS as _INT
from .checks.io import CHECKS as _IO
from .checks.nbh_visium import CHECKS as _NBHV
from .checks.neighbourhoods import CHECKS as _NBH
from .checks.niche_expression import CHECKS as _NEX
from .checks.nuclear import CHECKS as _NUC
from .checks.pipelines import CHECKS as _PIPE
from .checks.programmes import CHECKS as _PROG
from .checks.regions import CHECKS as _REG
from .checks.spot_stats import CHECKS as _SPOT
from .checks.statistics import CHECKS as _STAT
from .checks.unsupervised import CHECKS as _UNS
from .checks.views import CHECKS as _VIZ
from .checks.visium import CHECKS as _VIS
from .checks.xenium import CHECKS as _XEN
from .requirements import KNOWN_FAILURES, LIMITS, REQUIREMENTS, gated, known_failure
from .synth.atlas import AtlasSpec, CohortSpec

CHECKS = {**_CATALOG, **_IO, **_PIPE, **_EXP, **_STAT, **_INT, **_GUI, **_XEN, **_VIZ, **_VIS, **_DEC, **_NBH, **_NBHV, **_SPOT, **_ADJ, **_NEX, **_PROG, **_NUC, **_REG, **_UNS}


def load_spec(truth: Path) -> AtlasSpec:
    d = json.loads((truth / "truth" / "atlas.json").read_text(encoding="utf-8"))["spec"]
    d["cohorts"] = [CohortSpec(**c) for c in d["cohorts"]]
    d["sites"] = tuple(d["sites"])
    return AtlasSpec(**d)


def environment(db):
    def ver(pkg):
        try:
            return metadata.version(pkg)
        except metadata.PackageNotFoundError:
            return None
    return {"metaatlas": __version__, "python": sys.version.split()[0], "platform": platform.platform(),
            "sqlalchemy": ver("sqlalchemy"), "pydantic": ver("pydantic"), "pandas": ver("pandas"),
            "numpy": ver("numpy"), "database": "postgresql" if db else "sqlite",
            "ontologies": Ontologies().snapshot_info()}


def chosen(req_id, only=None, skip=None) -> bool:
    """Whether a requirement is selected: `only` and `skip` hold IDs (VV-UNS-15) or areas'
    codes (UNS, for every VV-UNS-*)."""
    def hit(tokens):
        return any(t == req_id or (not t.startswith("VV-") and req_id.startswith(f"VV-{t}-")) for t in tokens)
    return (not only or hit(only)) and not (skip and hit(skip))


def run(truth, results, only=None, limits=None, db=None, milestone=None, skip=None):
    truth, results = Path(truth), Path(results)
    (results / "tables").mkdir(parents=True, exist_ok=True)
    lim = {**LIMITS, **(limits or {})}
    ctx = Context(truth=truth, work=results / "work", limits=lim, spec=load_spec(truth), db=db)
    gate = {r.id for r in gated(milestone)}
    out = []
    try:
        for req in REQUIREMENTS:
            entry = {"id": req.id, "area": req.area, "title": req.title, "kind": req.kind,
                     "risk": req.risk, "milestone": req.milestone, "goals": list(req.goals),
                     "gated": req.id in gate, "criteria": [], "metrics": {}, "tables": [],
                     "notes": [], "seconds": 0.0, "selected": chosen(req.id, only, skip)}
            if req.planned:
                entry["status"] = "PLANNED"
            elif not entry["selected"]:
                entry["status"] = "NOT RUN"
                entry["notes"].append("not selected (--only, --skip)")
            else:
                t0 = time.perf_counter()
                try:
                    res = CHECKS[req.check](ctx)
                    entry["status"] = "PASS" if res.passed else "FAIL"
                    entry["criteria"] = [{**asdict(c), "known_failure": not c.passed and bool(
                        known_failure(req.id, c.name))} for c in res.criteria]
                    entry["metrics"] = res.metrics
                    entry["notes"] = res.notes
                    for name, df in res.tables.items():
                        df.to_csv(results / "tables" / f"{name}.csv", index=False)
                        entry["tables"].append(f"tables/{name}.csv")
                except Exception:
                    entry["status"] = "NOT RUN"
                    entry["notes"].append("the check raised an error:\n" + traceback.format_exc())
                entry["seconds"] = round(time.perf_counter() - t0, 2)
                print(f"{req.id:12s} {entry['status']:8s} {entry['seconds']:7.2f} s  {req.title}")
            out.append(entry)
    finally:
        ctx.close()
    doc = {"generated": datetime.datetime.now(datetime.timezone.utc).isoformat(timespec="seconds"),
           "milestone": milestone, "truth": str(truth), "limits": lim,
           "environment": environment(db), "requirements": out}
    (results / "results.json").write_text(json.dumps(doc, indent=2, default=str) + "\n", encoding="utf-8", newline="\n")
    return doc


def excused(entry) -> bool:
    """Whether a requirement failed only on criteria listed in KNOWN_FAILURES."""
    failed = [c for c in entry.get("criteria", []) if not c["passed"]]
    return entry["status"] == "FAIL" and bool(failed) and all(c.get("known_failure") for c in failed)


def strict_ok(doc, selected_only=False):
    """Every gated requirement passed, or failed only on criteria listed in KNOWN_FAILURES (NOT RUN
    counts as a failure). With `selected_only`, only those selected for this run (a shard of the
    suite) count."""
    return all(r["status"] == "PASS" or excused(r) for r in doc["requirements"]
               if r["gated"] and (r.get("selected", True) or not selected_only))


def gate_name(doc) -> str:
    return f"gate {doc['milestone']}" if doc.get("milestone") else "gate, every checked requirement"


def known(doc) -> tuple[list[tuple], list[str]]:
    """What a run says of the known failures: (requirement, criterion's name, measured) of those
    that failed, and the ones that ran and did not fail (their entry may be out of date)."""
    failing, passing = [], []
    for k in KNOWN_FAILURES:
        r = next((r for r in doc["requirements"] if r["id"] == k.id), None)
        hits = [c for c in (r or {}).get("criteria", []) if c["name"].startswith(k.criterion)]
        failing += [(k.id, c["name"], c["measured"]) for c in hits if not c["passed"]]
        if hits and all(c["passed"] for c in hits):
            passing.append(k.id)
    return failing, passing


def merge(results, parts) -> dict:
    """One results folder from shards of the suite (each run with --only / --skip): each
    requirement from the shard that selected it, its tables copied. A requirement no shard
    selected stays NOT RUN, so a strict gate over the merge fails on it; one selected by two
    shards is an error."""
    import shutil
    results = Path(results)
    (results / "tables").mkdir(parents=True, exist_ok=True)
    docs = [json.loads((Path(p) / "results.json").read_text(encoding="utf-8")) for p in parts]
    out, sources = [], {}
    for i, entry in enumerate(docs[0]["requirements"]):
        rid = entry["id"]
        picks = [(p, d["requirements"][i]) for p, d in zip(parts, docs, strict=True)
                 if d["requirements"][i].get("selected") and d["requirements"][i]["status"] != "PLANNED"]
        if any(d["requirements"][i]["id"] != rid for d in docs):
            raise ValueError("the shards list different requirements: were they run from the same version?")
        if len(picks) > 1:
            raise ValueError(f"{rid} was selected by more than one shard: {[str(p) for p, _ in picks]}")
        if picks:
            part, entry = picks[0]
            for t in entry["tables"]:
                shutil.copy(Path(part) / t, results / t)
            sources[rid] = str(part)
        elif entry["status"] != "PLANNED":
            entry = {**entry, "status": "NOT RUN", "notes": ["selected by no shard"]}
        out.append(entry)
    envs = {d["environment"].get("database") for d in docs}
    doc = {**docs[0], "requirements": out, "shards": [str(p) for p in parts],
           "seconds_per_shard": {str(p): round(sum(r["seconds"] for r in d["requirements"]), 1)
                                 for p, d in zip(parts, docs, strict=True)}}
    if len(envs) > 1:
        raise ValueError(f"the shards ran on different databases: {sorted(envs)}")
    (results / "results.json").write_text(json.dumps(doc, indent=2, default=str) + "\n", encoding="utf-8", newline="\n")
    return doc
