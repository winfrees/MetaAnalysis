"""`metaatlas analyses`, `metaatlas hierarchy`, `metaatlas markers` and `metaatlas annotations`
(E4): unsupervised analyses, their runs and jobs, node proposals, the versioned hierarchy,
marker comparability records and annotation sources.

    metaatlas analyses run STORE SPEC.yaml|NAME[@V]
    metaatlas analyses submit STORE SPEC.yaml|NAME[@V] [--executor local|slurm] [--slurm-config FILE] [--wait]
    metaatlas analyses runs STORE [NAME] | analyses jobs STORE [NAME]
    metaatlas analyses candidates STORE NAME[@V] --hierarchy H@V [--run ID] [--resolution R] [--csv FILE]
    metaatlas analyses propose STORE NAME[@V] CLUSTER --node NAME --author WHO --hierarchy H@V [--parent P] [--cl CL:…]
    metaatlas analyses review STORE PROPOSAL accept|reject --reviewer WHO [--note TEXT]
    metaatlas analyses proposals STORE [--kind node|marker] [--status proposed|accepted|rejected]
    metaatlas hierarchy register STORE NAME HIERARCHY.yaml [--note TEXT] | hierarchy list STORE | hierarchy show STORE NAME@V
    metaatlas markers propose STORE MARKER --author WHO [--datasets D ...] [--key site]
    metaatlas markers review STORE PROPOSAL accept|reject --adjudicator WHO [--note TEXT]
    metaatlas markers status STORE [--key site]
    metaatlas annotations from-run STORE NAME[@V] [--run ID] [--resolution R]
    metaatlas annotations import-napari STORE DATASET DERIVED.csv [--workspace FILE] [--as-run NAME]
    metaatlas annotations list STORE
"""
from __future__ import annotations

import json
from pathlib import Path

import pandas as pd


def add_parsers(sub, store):
    an = sub.add_parser("analyses", help="unsupervised analyses: runs, jobs, node proposals (E4)")
    asub = an.add_subparsers(dest="acmd", required=True)
    sp = store(asub.add_parser("run", help="register a spec (or take a registered one) and run it here"))
    sp.add_argument("spec", help="an analysis spec (YAML) or NAME[@VERSION]")
    sp = store(asub.add_parser("submit", help="run it in another process or as a SLURM job"))
    sp.add_argument("spec")
    sp.add_argument("--executor", choices=["local", "slurm"])
    sp.add_argument("--slurm-config")
    sp.add_argument("--wait", action="store_true", help="local: wait until it ends")
    for name in ("runs", "jobs"):
        sp = store(asub.add_parser(name))
        sp.add_argument("name", nargs="?")
    sp = store(asub.add_parser("candidates", help="screen a run's clusters as new hierarchy nodes"))
    sp.add_argument("analysis")
    sp.add_argument("--hierarchy", required=True)
    sp.add_argument("--run")
    sp.add_argument("--resolution", type=float)
    sp.add_argument("--csv")
    sp = store(asub.add_parser("propose", help="propose a cluster as a new node, with its evidence"))
    sp.add_argument("analysis")
    sp.add_argument("cluster", type=int)
    sp.add_argument("--node", required=True, help="the new node's name")
    sp.add_argument("--author", required=True)
    sp.add_argument("--hierarchy", required=True)
    sp.add_argument("--parent")
    sp.add_argument("--cl", help="a Cell Ontology term (default: one whose label matches, else an atlas term)")
    sp.add_argument("--run")
    sp.add_argument("--resolution", type=float)
    sp.add_argument("--description", default="")
    sp = store(asub.add_parser("review", help="accept or reject a node proposal (not its author)"))
    sp.add_argument("proposal")
    sp.add_argument("decision", choices=["accept", "reject"])
    sp.add_argument("--reviewer", required=True)
    sp.add_argument("--note", default="")
    sp = store(asub.add_parser("proposals"))
    sp.add_argument("--kind", choices=["node", "marker"])
    sp.add_argument("--status", choices=["proposed", "accepted", "rejected"])
    hi = sub.add_parser("hierarchy", help="the atlas hierarchy as versioned records (E4.16)")
    hsub = hi.add_subparsers(dest="hcmd", required=True)
    sp = store(hsub.add_parser("register"))
    sp.add_argument("name")
    sp.add_argument("file", help="YAML with nodes and mappings")
    sp.add_argument("--note", default="")
    store(hsub.add_parser("list"))
    sp = store(hsub.add_parser("show"))
    sp.add_argument("ref")
    mk = sub.add_parser("markers", help="imaging marker comparability records (E4.17)")
    msub = mk.add_subparsers(dest="mcmd", required=True)
    sp = store(msub.add_parser("propose"))
    sp.add_argument("marker")
    sp.add_argument("--author", required=True)
    sp.add_argument("--datasets", nargs="+", help="default: every imaging dataset that measures it")
    sp.add_argument("--key", default="site")
    sp = store(msub.add_parser("review"))
    sp.add_argument("proposal")
    sp.add_argument("decision", choices=["accept", "reject"])
    sp.add_argument("--adjudicator", required=True)
    sp.add_argument("--note", default="")
    sp = store(msub.add_parser("status"))
    sp.add_argument("--key", default="site")
    ao = sub.add_parser("annotations", help="label sources from clusters and IBIF napari (E4.5)")
    osub = ao.add_subparsers(dest="ocmd", required=True)
    sp = store(osub.add_parser("from-run"))
    sp.add_argument("analysis")
    sp.add_argument("--run")
    sp.add_argument("--resolution", type=float)
    sp = store(osub.add_parser("import-napari"))
    sp.add_argument("dataset")
    sp.add_argument("derived", help="the workspace's cytometry/derived.csv")
    sp.add_argument("--workspace", help="the saved workspace JSON (for each clustering's settings)")
    sp.add_argument("--as-run", help="also write an analysis run of this name")
    store(osub.add_parser("list"))
    return [*asub.choices.values(), *hsub.choices.values(), *msub.choices.values(), *osub.choices.values()]


def _folder(cat, analysis, run=None):
    from ..experiments.aggregate import analysis_run
    from ..objects import ObjectStore
    return analysis_run(ObjectStore.of(cat), analysis, run)


def _spec_or_ref(a, cat):
    from . import load
    return load(a.spec) if Path(a.spec).suffix.lower() in (".yaml", ".yml") else a.spec


def run(a, cat, out) -> int:
    from . import Analyses
    if a.cmd == "analyses":
        if a.acmd == "run":
            r = Analyses(cat).run(_spec_or_ref(a, cat))
            print(json.dumps({k: r.get(k) for k in ("ref", "run_id", "cells", "clusters", "folder")}, default=str))
        elif a.acmd == "submit":
            from ..engine.executors import SlurmConfig
            from .submit import submit
            cfg = SlurmConfig.load(a.slurm_config) if a.slurm_config else None
            print(json.dumps(submit(cat, _spec_or_ref(a, cat), a.executor, cfg, a.wait), default=str))
        elif a.acmd == "runs":
            an = Analyses(cat)
            names = [a.name] if a.name else sorted(p.parent.parent.name for p in an.root.glob("*/runs/*"))
            rows = [r for n in dict.fromkeys(names) for r in an.runs(n)]
            out(pd.DataFrame(rows))
        elif a.acmd == "jobs":
            from .submit import jobs
            out(pd.DataFrame(jobs(cat, a.name)))
        elif a.acmd == "candidates":
            from .proposals import candidates
            out(candidates(cat, _folder(cat, a.analysis, a.run), a.hierarchy, a.resolution), a.csv)
        elif a.acmd == "propose":
            from .proposals import propose
            p = propose(cat, _folder(cat, a.analysis, a.run), a.cluster, a.node, a.author, a.hierarchy, a.parent,
                        a.cl, a.resolution, a.description)
            print(json.dumps({"id": p.id, "content": p.content, "eligible": p.evidence["eligible"],
                              "checks": p.evidence["checks"]}, indent=1, default=str))
        elif a.acmd == "review":
            from .proposals import accept, reject
            if a.decision == "accept":
                p, new = accept(cat, a.proposal, a.reviewer, a.note)
                print(f"accepted {p.id}: new hierarchy {new.ref}")
            else:
                p = reject(cat, a.proposal, a.reviewer, a.note)
                print(f"rejected {p.id}")
        elif a.acmd == "proposals":
            from ..curation import ProposalRegistry
            ps = ProposalRegistry.of(cat).list(a.kind, a.status)
            out(pd.DataFrame([{"id": p.id, "kind": p.kind, "status": p.status, "author": p.author,
                               "created": p.created, "reviewer": (p.decision or {}).get("reviewer"),
                               "content": json.dumps(p.content, default=str)[:80]} for p in ps]))
        return 0
    if a.cmd == "hierarchy":
        from ..integrate.hierarchy import HierarchyRegistry
        reg = HierarchyRegistry.of(cat)
        if a.hcmd == "register":
            import yaml
            d = yaml.safe_load(Path(a.file).read_text(encoding="utf-8"))
            print(reg.register(a.name, d["nodes"], d.get("mappings", []), note=a.note).ref)
        elif a.hcmd == "list":
            out(pd.DataFrame([{"name": n, "versions": ", ".join(map(str, reg.versions(n)))} for n in reg.names()]))
        else:
            rec = reg.get(a.ref)
            print(f"{rec.ref} (from {rec.parent or '-'}; {rec.change or rec.note})")
            out(rec.hierarchy().table())
        return 0
    if a.cmd == "markers":
        from . import comparability as C
        if a.mcmd == "propose":
            ds = a.datasets or [d["id"] for d in cat.records("dataset")
                                if d.get("modality") in ("3d-cytometry", "multiplex-if", "codex", "imc")]
            p = C.propose(cat, ds, a.marker, a.author, a.key)
            print(json.dumps({"id": p.id, "suggested": p.evidence["suggested"], "min_r": p.evidence["min_r"],
                              "levels": p.evidence["levels"]}, default=str))
        elif a.mcmd == "review":
            p = C.adjudicate(cat, a.proposal, "accepted" if a.decision == "accept" else "rejected", a.adjudicator,
                             a.note)
            print(f"{p.status} {p.id}")
        else:
            out(C.status(cat, a.key))
        return 0
    if a.cmd == "annotations":
        from . import annotations as A
        if a.ocmd == "from-run":
            print(A.from_run(cat, _folder(cat, a.analysis, a.run), a.resolution))
        elif a.ocmd == "import-napari":
            r = A.import_napari(cat, a.dataset, a.derived, a.workspace, a.as_run)
            print(json.dumps({"sources": r["sources"], "unmatched": r["unmatched"],
                              "run": (r["run"] or {}).get("run_id")}))
        else:
            st = A.AnnotationStore.of(cat)
            out(pd.DataFrame([{"source": s, **{k: v for k, v in st.meta(s).items() if k in ("kind", "objects")}}
                              for s in st.sources()]))
        return 0
    raise ValueError(a.cmd)
