"""`metaatlas`: the command line over the catalogue (M1.8).

    metaatlas init STORE
    metaatlas import STORE MANIFEST [--dry-run] [--retire-missing] [--issues issues.csv]
    metaatlas check STORE MANIFEST
    metaatlas query STORE KIND [WHERE] [--release TAG] [--csv FILE]
    metaatlas datasets STORE [WHERE] [--cohort C ...] [--release TAG] [--csv FILE]
    metaatlas cohort STORE COHORT [--release TAG]
    metaatlas counts STORE [--release TAG]
    metaatlas coverage STORE [--release TAG] [--csv FILE]
    metaatlas verify-files STORE [--release TAG]
    metaatlas release freeze STORE ATLAS TAG [--note TEXT]
    metaatlas release list STORE
    metaatlas release diff STORE TAG_A TAG_B [--datasets] [--csv FILE]
    metaatlas release verify STORE TAG
    metaatlas ontology
    metaatlas objects ingest STORE [DATASET ...] [--adapter NAME] [--option KEY=VALUE ...] [--force]
    metaatlas objects list STORE
    metaatlas objects show STORE DATASET [--dictionary] [--csv FILE]
    metaatlas objects sql STORE "SELECT … FROM objects JOIN datasets …" [--csv FILE]
    metaatlas pipeline register STORE SPEC.yaml [--note TEXT]
    metaatlas pipeline list | show NAME[@V] | diff A B          STORE first
    metaatlas pipeline check STORE NAME[@V] [DATASET ...] [--where Q] [--cohort C]
    metaatlas pipeline run STORE NAME[@V] [DATASET ...] [--where Q] [--cohort C]
                       [--executor serial|local|slurm] [--workers N] [--slurm-config FILE] [--plan-only]
    metaatlas pipeline try STORE NAME[@V] DATASET ...            run a few datasets here, now
    metaatlas pipeline runs STORE
    metaatlas pipeline reproduce STORE KEY                       re-run a step from its provenance
    metaatlas pipeline cancel STORE RUN_ID
    metaatlas cache verify STORE | cache gc STORE
    metaatlas deconvolution import STORE DATASET FILE --method M --reference R [--mapping FILE] [--replace]
    metaatlas deconvolution import STORE --folder DIR --suffix .rctd.csv --method M --reference R
    metaatlas deconvolution list STORE [DATASET]
    metaatlas reference build STORE REFERENCE.yaml       a deconvolution reference (E2.10)
    metaatlas reference list STORE | reference show STORE NAME[@V]
    metaatlas xenium qc BUNDLE ... | --store STORE [DATASET ...]  [--limits FILE] [--csv FILE] [--json]
    metaatlas experiment plan STORE EXPERIMENT.yaml [--csv FILE]       selection, groups, confounding, cost
    metaatlas experiment run STORE EXPERIMENT.yaml [--executor …] [--workers N] [--retries N]
    metaatlas experiment status STORE [NAME]
    metaatlas experiment diff STORE NAME RUN_A RUN_B [--variant V]
    metaatlas experiment analyse STORE NAME [RUN] [--models propeller dirichlet-multinomial bayesian]
    metaatlas integrate check SPEC.yaml|HIERARCHY.yaml            the hierarchy and mappings, offline
    metaatlas integrate plan STORE INTEGRATION.yaml [--csv FILE]
    metaatlas integrate run STORE INTEGRATION.yaml                donor table, concordance, plug-ins
    metaatlas integrate runs STORE [NAME] | integrate plugins
    metaatlas analyses run|submit|runs|jobs|candidates|propose|review|proposals STORE …   (E4; see below)
    metaatlas hierarchy register|list|show STORE …   metaatlas markers propose|review|status STORE …
    metaatlas annotations from-run|import-napari|list STORE …
    metaatlas gui [STORE] [--server URL] [--release TAG]        the desktop application (M7)
    metaatlas serve STORE [--host H] [--port P]                 the REST server for the GUI and web (M7)
    metaatlas power feature|composition --n 8 15 30 --effect 0.2 --sd 0.15 [--reps 500] [--model M]

STORE is a folder (the database is catalog.sqlite inside it) or a database URL such as
postgresql+psycopg://user@host/atlas; with a URL, --store-dir names the folder for object
tables and the RRID cache. Exit status 1 means errors were found.
"""
from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

import pandas as pd

from . import __version__
from .catalog import Catalog, CatalogError
from .catalog.query import QueryError
from .ontology import Ontologies


def _out(df: pd.DataFrame, csv=None):
    if csv:
        df.to_csv(csv, index=False)
        print(f"{len(df)} row(s) written to {csv}")
    else:
        with pd.option_context("display.max_rows", 200, "display.max_columns", 30, "display.width", 160):
            print(df.to_string(index=False) if len(df) else "(no rows)")


def _drop_internal(df):
    return df.drop(columns=[c for c in ("_key", "_version") if c in df.columns])


def main(argv=None):
    argv = list(sys.argv[1:] if argv is None else argv)
    if argv[:1] == ["gui"]:                 # the GUI has its own arguments (and needs Qt)
        from .gui.app import main as gui_main
        return gui_main(argv[1:])
    if argv[:1] == ["serve"]:
        import argparse as _ap
        sp = _ap.ArgumentParser(prog="metaatlas serve", description="the metaatlas REST server (M7.0, D1)")
        sp.add_argument("store")
        sp.add_argument("--store-dir")
        sp.add_argument("--host", default="127.0.0.1")
        sp.add_argument("--port", type=int, default=8765)
        a = sp.parse_args(argv[1:])
        from .server import serve
        serve(a.store, a.host, a.port, a.store_dir)
        return 0
    p = argparse.ArgumentParser(prog="metaatlas", description=__doc__,
                                formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--version", action="version", version=f"metaatlas {__version__}")
    sub = p.add_subparsers(dest="cmd", required=True)

    def store(sp):
        sp.add_argument("store")
        return sp

    store(sub.add_parser("init", help="create an empty catalogue"))
    for name, hlp in (("import", "validate and import a manifest"), ("check", "validate a manifest only")):
        sp = store(sub.add_parser(name, help=hlp))
        sp.add_argument("manifest")
        sp.add_argument("--issues", help="write every issue to this CSV file")
        if name == "import":
            sp.add_argument("--dry-run", action="store_true")
            sp.add_argument("--retire-missing", action="store_true",
                            help="retire records of the manifest's sheets that it no longer lists (a data release "
                                 "that dropped runs)")
    sp = store(sub.add_parser("query", help="list records of one kind"))
    sp.add_argument("kind")
    sp.add_argument("where", nargs="?")
    sp.add_argument("--atlas")
    sp.add_argument("--release")
    sp.add_argument("--csv")
    sp = store(sub.add_parser("datasets", help="datasets joined with specimen, region, donor"))
    sp.add_argument("where", nargs="?")
    sp.add_argument("--cohort", action="append")
    sp.add_argument("--atlas")
    sp.add_argument("--release")
    sp.add_argument("--csv")
    sp = store(sub.add_parser("cohort", help="donors in a cohort"))
    sp.add_argument("cohort")
    sp.add_argument("--atlas")
    sp.add_argument("--release")
    for name in ("counts", "coverage", "verify-files"):
        sp = store(sub.add_parser(name))
        sp.add_argument("--atlas")
        sp.add_argument("--release")
        if name == "coverage":
            sp.add_argument("--csv")
    rel = sub.add_parser("release", help="freeze, list, compare and verify releases")
    rsub = rel.add_subparsers(dest="rcmd", required=True)
    sp = store(rsub.add_parser("freeze"))
    sp.add_argument("atlas")
    sp.add_argument("tag")
    sp.add_argument("--note", default="")
    store(rsub.add_parser("list"))
    sp = store(rsub.add_parser("diff"))
    sp.add_argument("a")
    sp.add_argument("b")
    sp.add_argument("--datasets", action="store_true",
                    help="per dataset: added, removed, or what changed (fields, files, Xenium software, cells, "
                         "annotation)")
    sp.add_argument("--csv")
    sp = store(rsub.add_parser("verify"))
    sp.add_argument("tag")
    sub.add_parser("ontology", help="the bundled ontology snapshots")
    obj = sub.add_parser("objects", help="object tables: ingest, list, show, query (M2)")
    osub = obj.add_subparsers(dest="ocmd", required=True)
    sp = store(osub.add_parser("ingest", help="read datasets into the object store"))
    sp.add_argument("datasets", nargs="*", help="dataset IDs (default: every readable dataset)")
    sp.add_argument("--adapter")
    sp.add_argument("--option", action="append", default=[], metavar="KEY=VALUE",
                    help="adapter option; VALUE may be JSON (e.g. genes='[\"CD68\"]')")
    sp.add_argument("--force", action="store_true", help="read again even if nothing changed")
    store(osub.add_parser("list"))
    sp = store(osub.add_parser("show"))
    sp.add_argument("dataset")
    sp.add_argument("--dictionary", action="store_true")
    sp.add_argument("--csv")
    sp = store(osub.add_parser("sql", help="DuckDB SQL over the views objects, dictionary, datasets"))
    sp.add_argument("sql")
    sp.add_argument("--csv")
    for sp in osub.choices.values():
        sp.add_argument("--store-dir", help="folder for object tables when STORE is a database URL")
    pip = sub.add_parser("pipeline", help="register and run dataset pipelines (M3)")
    psub = pip.add_subparsers(dest="pcmd", required=True)
    sp = store(psub.add_parser("register"))
    sp.add_argument("spec")
    sp.add_argument("--note", default="")
    store(psub.add_parser("list"))
    sp = store(psub.add_parser("show"))
    sp.add_argument("ref")
    sp = store(psub.add_parser("diff"))
    sp.add_argument("a")
    sp.add_argument("b")
    for name in ("check", "run", "try"):
        sp = store(psub.add_parser(name))
        sp.add_argument("ref")
        sp.add_argument("datasets", nargs="*")
        sp.add_argument("--where")
        sp.add_argument("--cohort", action="append")
        sp.add_argument("--axes", help="image axes when the file does not say (e.g. CZYX)")
        sp.add_argument("--seed", type=int, default=0)
        if name == "run":
            sp.add_argument("--executor", default="serial", choices=["serial", "local", "slurm"])
            sp.add_argument("--workers", type=int)
            sp.add_argument("--slurm-config", help="YAML: partition, time, mem, cpus, gpus, setup, …")
            sp.add_argument("--plan-only", action="store_true", help="show what would run, run nothing")
    store(psub.add_parser("runs"))
    sp = store(psub.add_parser("reproduce"))
    sp.add_argument("key")
    sp = store(psub.add_parser("cancel", help="stop a running run before each dataset's next step"))
    sp.add_argument("run_id")
    cache = sub.add_parser("cache", help="the pipeline result cache")
    csub = cache.add_subparsers(dest="ccmd", required=True)
    store(csub.add_parser("verify"))
    store(csub.add_parser("gc", help="remove entries no run record refers to"))
    exp = sub.add_parser("experiment", help="comparison experiments across cohorts (M4)")
    esub = exp.add_subparsers(dest="ecmd", required=True)
    sp = store(esub.add_parser("plan"))
    sp.add_argument("spec")
    sp.add_argument("--csv", help="write every dataset with why it is or is not used")
    sp = store(esub.add_parser("run"))
    sp.add_argument("spec")
    sp.add_argument("--executor", choices=["serial", "local", "slurm"])
    sp.add_argument("--workers", type=int)
    sp.add_argument("--slurm-config")
    sp.add_argument("--retries", type=int, default=0)
    sp = store(esub.add_parser("status"))
    sp.add_argument("name", nargs="?")
    sp = store(esub.add_parser("diff"))
    sp.add_argument("name")
    sp.add_argument("a")
    sp.add_argument("b")
    sp.add_argument("--variant", default="base")
    sp = store(esub.add_parser("analyse", help="fit the statistical models of a run (M5)"))
    sp.add_argument("name")
    sp.add_argument("run", nargs="?")
    sp.add_argument("--models", nargs="+", choices=["propeller", "dirichlet-multinomial", "bayesian"])
    integ = sub.add_parser("integrate", help="multimodal integration: harmonised types, donor table, concordance (M6)")
    isub = integ.add_subparsers(dest="icmd", required=True)
    sp = isub.add_parser("check", help="check a hierarchy and its mappings (no catalogue needed)")
    sp.add_argument("spec", help="an integration spec, or a hierarchy file with nodes and mappings")
    sp = store(isub.add_parser("plan", help="the datasets and donors an integration would use"))
    sp.add_argument("spec")
    sp.add_argument("--csv", help="write every dataset with why it is or is not used")
    sp = store(isub.add_parser("run"))
    sp.add_argument("spec")
    sp = store(isub.add_parser("runs"))
    sp.add_argument("name", nargs="?")
    isub.add_parser("plugins", help="the integration plug-ins found")
    dec = sub.add_parser("deconvolution", help="deconvolution results of spot data: import, list (E2.5)")
    dsub = dec.add_subparsers(dest="dcmd", required=True)
    sp = store(dsub.add_parser("import", help="check and store a deconvolution table (barcode + one column per type)"))
    sp.add_argument("dataset", nargs="?")
    sp.add_argument("file", nargs="?")
    sp.add_argument("--method", required=True, help="e.g. rctd, cell2location, enigma")
    sp.add_argument("--reference", required=True, help="the single-cell reference it used, e.g. atlas-snrna@1")
    sp.add_argument("--mapping", help="a CSV / YAML of column -> atlas node (empty: not a cell type)")
    sp.add_argument("--barcode", help="the barcode column (default: barcode, spot, or the first)")
    sp.add_argument("--folder", help="import <DATASET><suffix> for every file in this folder")
    sp.add_argument("--suffix", default=".csv")
    sp.add_argument("--replace", action="store_true", help="replace a stored result of the same method and reference")
    sp = store(dsub.add_parser("list"))
    sp.add_argument("dataset", nargs="?")
    ref = sub.add_parser("reference", help="deconvolution references from single-cell datasets (E2.10)")
    rsub = ref.add_subparsers(dest="rcmd", required=True)
    sp = store(rsub.add_parser("build", help="build (or find) a reference from a spec"))
    sp.add_argument("spec", help="a reference spec (YAML)")
    store(rsub.add_parser("list"))
    sp = store(rsub.add_parser("show", help="a reference's types, coverage and merges"))
    sp.add_argument("name", help="name@version, or name for its latest version")
    for sp in dsub.choices.values():
        sp.add_argument("--store-dir", help="folder for the stores when STORE is a database URL")
    xen = sub.add_parser("xenium", help="Xenium bundles: QC (E1)")
    xsub = xen.add_subparsers(dest="xcmd", required=True)
    sp = xsub.add_parser("qc", help="QC metrics of Xenium bundles, with pass / fail against limits")
    sp.add_argument("targets", nargs="*", help="bundle folders; with --store, dataset ids (default: every Xenium dataset)")
    sp.add_argument("--store", help="a catalogue: check its Xenium datasets' bundles")
    sp.add_argument("--store-dir", help="folder for the stores when --store is a database URL")
    sp.add_argument("--limits", help="a JSON file overriding the QC limits")
    sp.add_argument("--csv", help="write the metrics table to a CSV file")
    sp.add_argument("--json", action="store_true", help="print the full results as JSON")
    from .unsupervised.cli import add_parsers as _e4_parsers
    e4 = _e4_parsers(sub, store)
    pw = sub.add_parser("power", help="power of a design by simulation (M5)")
    pw.add_argument("kind", choices=["feature", "composition"])
    pw.add_argument("--n", type=int, nargs="+", default=[8, 15, 30], help="donors per group")
    pw.add_argument("--effect", type=float, required=True, help="log fold change (feature) or logit difference")
    pw.add_argument("--sd", type=float, required=True, help="donor-to-donor SD on the same scale")
    pw.add_argument("--reps", type=int, default=500)
    pw.add_argument("--alpha", type=float, default=0.05)
    pw.add_argument("--model", default="propeller", choices=["propeller", "dirichlet-multinomial", "bayesian"])
    for sp in list(psub.choices.values()) + list(csub.choices.values()) + list(esub.choices.values()) + \
            [isub.choices[n] for n in ("plan", "run", "runs")] + e4:
        sp.add_argument("--store-dir", help="folder for the cache and results when STORE is a database URL")

    a = p.parse_args(argv)
    try:
        return _run(a)
    except (CatalogError, QueryError, ValueError) as e:
        print(f"error: {e}", file=sys.stderr)
        return 1


def _run(a):
    if a.cmd == "power":
        from .stats.power import power
        _out(power(a.kind, a.n, a.effect, a.sd, a.reps, a.alpha, a.model).round(4))
        return 0
    if a.cmd == "ontology":
        print(json.dumps(Ontologies().snapshot_info(), indent=2))
        return 0
    if a.cmd == "xenium":
        return _xenium(a)
    if a.cmd == "integrate" and a.icmd in ("check", "plugins"):
        return _integrate_offline(a)
    with Catalog.open(a.store, store_dir=getattr(a, "store_dir", None)) as cat:
        if a.cmd == "objects":
            return _run_objects(a, cat)
        if a.cmd in ("pipeline", "cache"):
            return _run_pipeline(a, cat)
        if a.cmd == "experiment":
            return _run_experiment(a, cat)
        if a.cmd == "integrate":
            return _run_integrate(a, cat)
        if a.cmd == "deconvolution":
            return _run_deconvolution(a, cat)
        if a.cmd == "reference":
            return _run_reference(a, cat)
        if a.cmd in ("analyses", "hierarchy", "markers", "annotations"):
            from .unsupervised.cli import run as _e4_run
            return _e4_run(a, cat, _out)
        return _run_catalog(a, cat)


def _xenium(a):
    from .catalog.manifest import uri_to_path
    from .io import AdapterError, xenium
    limits = json.loads(Path(a.limits).read_text(encoding="utf-8")) if a.limits else None
    if a.store:
        with Catalog.open(a.store, store_dir=a.store_dir) as cat:
            xs = [d["id"] for d in cat.records("dataset") if d.get("modality") == "xenium"]
            want = a.targets or xs
            unknown = [d for d in want if d not in xs]
            if unknown:
                raise ValueError(f"not Xenium datasets of this catalogue: {', '.join(unknown)}")
            files = {f["dataset"]: uri_to_path(f["uri"]) for f in cat.records("file")
                     if f["dataset"] in want and f.get("format") == "xenium"}
            targets = [(d, files[d]) for d in want if d in files]
            missing = [d for d in want if d not in files]
            if missing:
                raise ValueError(f"no Xenium bundle catalogued for: {', '.join(missing)}")
    else:
        if not a.targets:
            raise ValueError("give bundle folders, or --store STORE")
        targets = [(Path(t).name, Path(t)) for t in a.targets]
    results, rows = {}, []
    for name, path in targets:
        try:
            q = xenium.qc(path, limits)
        except AdapterError as e:
            q = {"qc": "error", "reasons": [str(e)], "metrics": {}}
        results[name] = q
        rows.append({"dataset": name, "qc": q["qc"], **q["metrics"], "reasons": "; ".join(q["reasons"])})
    if a.json:
        print(json.dumps(results, indent=1, default=str))
    else:
        _out(pd.DataFrame(rows), a.csv)
    return 0 if all(q["qc"] == "passed" for q in results.values()) else 2


def _integrate_offline(a):
    from .integrate import Hierarchy, build_mappings
    from .integrate.plugins import plugins
    if a.icmd == "plugins":
        for name, obj in sorted(plugins().items()):
            print(f"{name:16s} {getattr(obj, 'version', '(entry point)')}")
        return 0
    import yaml
    raw = yaml.safe_load(open(a.spec, encoding="utf-8"))
    if isinstance(raw, dict) and "release" in raw:
        from .integrate import load
        h = load(a.spec).hierarchy
        nodes, maps = h.nodes, h.mappings
    else:
        nodes, maps = raw.get("nodes", []), raw.get("mappings", [])
    hier = Hierarchy.build(nodes)
    m = build_mappings(maps, hier)
    _out(hier.table())
    print(f"{len(hier.nodes)} nodes, {len(m)} mappings ({int(m['to'].isna().sum())} unmapped with a reason)")
    for i in hier.issues:
        print(f"note: {i}")
    return 0


def _read_mapping(path) -> dict:
    p = Path(path)
    if p.suffix in (".yaml", ".yml", ".json"):
        import yaml
        raw = yaml.safe_load(p.read_text(encoding="utf-8")) or {}
        return {str(k): (v or None) for k, v in raw.items()}
    df = pd.read_csv(p, dtype=str, keep_default_na=False)
    if not {"column", "node"} <= set(df.columns):
        raise ValueError(f"{p.name}: a mapping CSV needs columns column, node")
    return {r["column"]: (r["node"] or None) for _, r in df.iterrows()}


def _run_reference(a, cat):
    from .references import ReferenceRegistry, load
    reg = ReferenceRegistry.of(cat)
    if a.rcmd == "list":
        rows = [dict(r, types=len(r["types"])) for r in reg.list()]
        _out(pd.DataFrame(rows, columns=["ref", "release", "built", "types", "cells", "genes", "content_hash"]))
        return 0
    rec = reg.build(cat, load(a.spec)) if a.rcmd == "build" else reg.get(a.name)
    if a.rcmd == "build":
        print(f"{rec['ref']}: " + ("unchanged, the existing version" if rec.get("reused") else "built"))
    print(f"{rec['ref']}  release {rec['release']}  {rec['cells']} cells  {rec['genes']} genes  "
          f"{len(rec['datasets'])} datasets")
    _out(pd.DataFrame([{"type": t, **v} for t, v in rec["types"].items()]))
    for m in rec.get("merges", []):
        print(f"coarsened {m['type']} -> {m['into']} (because {m['because']}: {m['reason']})")
    if rec.get("missing_leaves"):
        print(f"hierarchy leaves without cells: {', '.join(rec['missing_leaves'])}")
    print(f"unresolved cells (left out): {rec['unresolved_cells']}; unmapped cells: {rec['unmapped_cells']}")
    return 0


def _run_deconvolution(a, cat):
    from .deconvolution import DeconvolutionError, DeconvolutionStore
    st = DeconvolutionStore.of(cat)
    if a.dcmd == "list":
        rows = [{k: m.get(k) for k in ("dataset", "key", "method", "reference", "kind", "origin", "rows", "spots",
                                       "spots_without_row", "zero_rows", "imported")} for m in st.results(a.dataset)]
        _out(pd.DataFrame(rows, columns=["dataset", "key", "method", "reference", "kind", "origin", "rows", "spots",
                                         "spots_without_row", "zero_rows", "imported"]))
        return 0
    mapping = _read_mapping(a.mapping) if a.mapping else None
    if a.folder:
        jobs = [(f.name[: -len(a.suffix)], f) for f in sorted(Path(a.folder).iterdir()) if f.name.endswith(a.suffix)]
        if a.dataset:
            jobs = [j for j in jobs if j[0] == a.dataset]
    elif a.dataset and a.file:
        jobs = [(a.dataset, Path(a.file))]
    else:
        raise ValueError("give DATASET FILE, or --folder DIR")
    if not jobs:
        raise ValueError(f"no file ends with {a.suffix!r} in {a.folder}")
    failed = 0
    for ds, f in jobs:
        try:
            m = st.import_table(cat, ds, f, a.method, a.reference, mapping, a.barcode, a.replace)
            print(f"{ds}: {m['key']}: {m['rows']} spots, {len(m['types'])} types, {m['kind']}"
                  + (f"; {m['spots_without_row']} spots without a row" if m["spots_without_row"] else "")
                  + (f"; {m['zero_rows']} all-zero rows" if m["zero_rows"] else ""))
        except DeconvolutionError as e:
            failed += 1
            print(f"{ds}: error: {e}", file=sys.stderr)
    return 1 if failed else 0


def _run_integrate(a, cat):
    from .integrate import Integrations, load
    integ = Integrations(cat)
    if a.icmd == "runs":
        for r in integ.runs(a.name):
            print(f"{r['run_id']}  {r['integration']:24s} donors {r['donors']:4d}  present {r['present']}")
        return 0
    spec = load(a.spec)
    if a.icmd == "plan":
        ds = integ.datasets(spec)
        used = ds[ds["selected"]]
        print(f"{len(used)} of {len(ds)} datasets used, {used['donor'].nunique() if len(used) else 0} donors")
        if len(used):
            _out(used.groupby("modality_group")["donor"].nunique().rename("donors").reset_index())
        if a.csv:
            ds.to_csv(a.csv, index=False)
            print(f"datasets written to {a.csv}")
        return 0
    run = integ.run(spec)
    print(f"{run['donors']} donors; present per modality: {run['present']}; "
          f"{run['unmapped_objects']} unmapped object(s)")
    for name, p in run["plugins"].items():
        if "error" in p:
            print(f"plug-in {name} failed: {p['error']}")
    print(f"results in {run['folder']}")
    return 0


def _run_pipeline(a, cat):
    from .engine import Engine
    from .engine.worker import reproduce
    from .pipelines import load
    from .pipelines.adapters import StepError
    from .pipelines.contract import report
    try:
        if a.cmd == "cache":
            eng = Engine(cat)
            if a.ccmd == "verify":
                keys = eng.cache.keys()
                bad = [k for k in keys if not eng.cache.verify(k)]
                for k in bad:
                    print(f"CHANGED {k}")
                print(f"{len(keys) - len(bad)} of {len(keys)} cache entries match their records")
                return 1 if bad else 0
            keep = {s["key"] for r in eng.runs() for res in r["results"] for s in res.get("steps", [])}
            print(f"removed {eng.cache.gc(keep)} entries not used by any run")
            return 0
        if a.pcmd == "register":
            from .pipelines.typing import keep_labelled
            spec = load(a.spec)
            keep_labelled(spec, Path(a.spec).parent, cat.store_dir)
            rec, new = cat.register_pipeline(spec, a.note)
            print(f"{'registered' if new else 'already registered'} {rec.name}@{rec.version} ({rec.spec_hash[:16]})")
            return 0
        if a.pcmd == "list":
            _out(cat.pipelines())
            return 0
        if a.pcmd == "show":
            import yaml
            print(yaml.safe_dump(cat.pipeline(a.ref).model_dump(mode="json"), sort_keys=False, allow_unicode=True))
            return 0
        if a.pcmd == "diff":
            _out(cat.pipeline_diff(a.a, a.b))
            return 0
        eng = Engine(cat)
        if a.pcmd == "runs":
            for r in eng.runs():
                print(f"{r['run_id']}  {r['pipeline']:28s} {r['executor']:7s} ok {r['summary']['ok']:4d} "
                      f"failed {r['summary']['failed']:3d}  excluded {len(r['excluded'])}")
            return 0
        if a.pcmd == "cancel":
            eng.cancel(a.run_id)
            print(f"asked run {a.run_id} to stop")
            return 0
        if a.pcmd == "reproduce":
            r = reproduce(eng.cache.root, a.key)
            print(f"{a.key[:16]}: {'reproduced exactly' if r['match'] else 'DIFFERENT outputs'}")
            if not r["match"]:
                for f in sorted(set(r["expected"]) | set(r["actual"])):
                    if r["expected"].get(f) != r["actual"].get(f):
                        print(f"  {f}: {str(r['expected'].get(f))[:12]} -> {str(r['actual'].get(f))[:12]}")
            return 0 if r["match"] else 1
        plan = eng.plan(a.ref, a.datasets or None, a.where, a.cohort, seed=a.seed, image_axes=a.axes)
        print(plan.summary())
        if a.pcmd == "check":
            _out(report(plan.fits))
            return 0 if all(f.ok for f in plan.fits) else 1
        if a.pcmd == "run" and a.plan_only:
            _out(plan.table())
            return 0
        if plan.excluded:
            print(f"excluded: {', '.join(f'{f.dataset} ({f.reasons[0]})' for f in plan.excluded[:10])}"
                  + (" …" if len(plan.excluded) > 10 else ""))
        executor = "serial" if a.pcmd == "try" else a.executor
        run = eng.run(plan, executor, getattr(a, "workers", None), getattr(a, "slurm_config", None))
        for r in run["results"]:
            ran = sum(s["status"] == "ran" for s in r["steps"])
            print(f"{r['status']:6s} {r['dataset']:40s} {ran} ran, {len(r['steps']) - ran} cached, "
                  f"{r.get('rows') or 0} objects  {r.get('error') or ''}")
        print(f"run {run['run_id']}: {run['summary']['ok']} ok, {run['summary']['failed']} failed; "
              f"objects in {run['objects']}")
        return 1 if run["summary"]["failed"] else 0
    except (StepError, FileNotFoundError) as e:
        print(f"error: {e}", file=sys.stderr)
        return 1


def _run_experiment(a, cat):
    from .experiments import Experiments, load
    ex = Experiments(cat)
    if a.ecmd in ("plan", "run"):
        plan = ex.plan(load(a.spec))
        print(plan.summary())
        if a.ecmd == "plan":
            if a.csv:
                plan.selection.datasets.to_csv(a.csv, index=False)
                print(f"datasets written to {a.csv}")
            _out(plan.selection.confounding.drop(columns=["table"]))
            return 0
        run = ex.run(plan, a.executor, a.workers, a.slurm_config, a.retries)
        for vid, s in run["variants"].items():
            print(f"{vid}: {s['datasets']} dataset(s), {s['units']} unit(s), {s['failed']} failed {s['values'] or ''}")
        print(f"results in {run['folder']}")
        return 1 if any(s["failed"] for s in run["variants"].values()) else 0
    if a.ecmd == "status":
        for r in ex.runs(a.name):
            v = ", ".join(f"{k}: {s['units']} units" for k, s in r["variants"].items())
            print(f"{r['experiment']:28s} {r['run_id']}  release {r['release']:16s} {v}"
                  + (f"  ({len(r['warnings'])} warning(s))" if r["warnings"] else ""))
        return 0
    if a.ecmd == "analyse":
        from .stats import analyse
        r = analyse(ex.folder(a.name, a.run), models=a.models)
        print(f"{r['tests']} test(s), {r['warnings']} warning(s), {r['flagged_disagreements']} model disagreement(s); "
              f"report in {r['folder']}/report.html")
        return 0
    if a.ecmd == "diff":
        d = ex.diff(ex.folder(a.name, a.a), ex.folder(a.name, a.b), a.variant)
        for name, table in d.items():
            print(f"== {name}: {len(table)} change(s)")
            if len(table):
                _out(table)
        return 0
    return 1


def _option(text):
    if "=" not in text:
        raise ValueError(f"--option needs KEY=VALUE, got {text!r}")
    key, value = text.split("=", 1)
    try:
        return key, json.loads(value)
    except json.JSONDecodeError:
        return key, value


def _run_objects(a, cat):
    from .io import AdapterError
    from .objects import ObjectStore
    store = ObjectStore.of(cat)
    try:
        if a.ocmd == "ingest":
            results = store.ingest(cat, a.datasets or None, dict(map(_option, a.option)), a.adapter, a.force)
            for r in results:
                print(f"{r.status:9s} {r.dataset:40s} {r.rows:8d} rows  {r.message}")
            counts = {s: sum(r.status == s for r in results) for s in ("written", "unchanged", "skipped", "failed")}
            print(", ".join(f"{n} {s}" for s, n in counts.items()))
            return 1 if counts["failed"] else 0
        if a.ocmd == "list":
            _out(store.list())
        elif a.ocmd == "show":
            _out(store.read(a.dataset, dictionary=a.dictionary), a.csv)
        elif a.ocmd == "sql":
            import duckdb
            try:
                _out(store.connect(cat).sql(a.sql).df(), a.csv)
            except duckdb.Error as e:
                raise AdapterError(f"SQL: {e}") from None
    except AdapterError as e:
        print(f"error: {e}", file=sys.stderr)
        return 1
    return 0


def _run_catalog(a, cat):
    if a.cmd == "init":
        print(f"catalogue ready: {cat.url}")
        return 0
    if a.cmd in ("import", "check"):
        if a.cmd == "check":
            m = cat.check_manifest(a.manifest)
            issues, ok = m.issues, not m.errors
            print(f"{m.atlas or '?'}: {len(m.errors)} error(s), {len(m.warnings)} warning(s)")
        else:
            r = cat.import_manifest(a.manifest, dry_run=a.dry_run, retire_missing=a.retire_missing)
            issues, ok = r.issues, r.ok
            print(r.summary())
            for kind, keys in r.missing.items():
                verb = "retired" if r.retired else "not in the manifest"
                print(f"  {verb}: {kind} {', '.join(keys[:20])}" + (" …" if len(keys) > 20 else ""))
        for i in issues[:200]:
            print("  " + str(i))
        if len(issues) > 200:
            print(f"  … and {len(issues) - 200} more (use --issues FILE)")
        if a.issues:
            pd.DataFrame([vars(i) for i in issues]).to_csv(a.issues, index=False)
        return 0 if ok else 1
    if a.cmd == "query":
        _out(_drop_internal(cat.query(a.kind, a.where, a.atlas, a.release)), a.csv)
    elif a.cmd == "datasets":
        _out(cat.datasets(a.where, a.cohort, a.atlas, a.release), a.csv)
    elif a.cmd == "cohort":
        print("\n".join(cat.cohort_donors(a.cohort, a.atlas, a.release)))
    elif a.cmd == "counts":
        for k, n in cat.counts(a.atlas, a.release).items():
            print(f"{k:10s} {n}")
    elif a.cmd == "coverage":
        _out(cat.coverage(a.atlas, a.release).reset_index(), a.csv)
    elif a.cmd == "verify-files":
        checks = cat.verify_files(a.atlas, a.release)
        bad = [c for c in checks if c.status != "ok"]
        for c in bad:
            print(f"{c.status:17s} {c.key}  ({c.uri})")
        print(f"{len(checks) - len(bad)} of {len(checks)} file(s) unchanged")
        return 1 if bad else 0
    elif a.cmd == "release":
        if a.rcmd == "freeze":
            r = cat.freeze(a.atlas, a.tag, a.note)
            print(f"release {r.tag} frozen: {r.catalogue_hash}")
        elif a.rcmd == "list":
            for r in cat.releases():
                print(f"{r.tag:24s} {r.atlas:16s} {r.frozen_at:%Y-%m-%d %H:%M} {r.catalogue_hash[:16]}  {r.note}")
        elif a.rcmd == "diff":
            _out(cat.dataset_diff(a.a, a.b) if a.datasets else cat.diff(a.a, a.b), a.csv)
        elif a.rcmd == "verify":
            ok = cat.verify_release(a.tag)
            print(f"release {a.tag}: {'intact' if ok else 'DOES NOT MATCH its hash'}")
            return 0 if ok else 1
    return 0


if __name__ == "__main__":
    sys.exit(main())
