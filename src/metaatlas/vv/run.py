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
from .requirements import CURRENT_MILESTONE, LIMITS, REQUIREMENTS, gated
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


def run(truth, results, only=None, limits=None, db=None, milestone=CURRENT_MILESTONE):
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
                     "notes": [], "seconds": 0.0}
            if req.planned:
                entry["status"] = "PLANNED"
            elif only and req.id not in only:
                entry["status"] = "NOT RUN"
                entry["notes"].append("not selected (--only)")
            else:
                t0 = time.perf_counter()
                try:
                    res = CHECKS[req.check](ctx)
                    entry["status"] = "PASS" if res.passed else "FAIL"
                    entry["criteria"] = [asdict(c) for c in res.criteria]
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


def strict_ok(doc):
    """Every requirement gated at the milestone passed (NOT RUN counts as a failure)."""
    return all(r["status"] == "PASS" for r in doc["requirements"] if r["gated"])
