"""`metaatlas`: the command line over the catalogue (M1.8).

    metaatlas init STORE
    metaatlas import STORE MANIFEST [--dry-run] [--issues issues.csv]
    metaatlas check STORE MANIFEST
    metaatlas query STORE KIND [WHERE] [--release TAG] [--csv FILE]
    metaatlas datasets STORE [WHERE] [--cohort C ...] [--release TAG] [--csv FILE]
    metaatlas cohort STORE COHORT [--release TAG]
    metaatlas counts STORE [--release TAG]
    metaatlas coverage STORE [--release TAG] [--csv FILE]
    metaatlas verify-files STORE [--release TAG]
    metaatlas release freeze STORE ATLAS TAG [--note TEXT]
    metaatlas release list STORE
    metaatlas release diff STORE TAG_A TAG_B
    metaatlas release verify STORE TAG
    metaatlas ontology
    metaatlas objects ingest STORE [DATASET ...] [--adapter NAME] [--option KEY=VALUE ...] [--force]
    metaatlas objects list STORE
    metaatlas objects show STORE DATASET [--dictionary] [--csv FILE]
    metaatlas objects sql STORE "SELECT … FROM objects JOIN datasets …" [--csv FILE]

STORE is a folder (the database is catalog.sqlite inside it) or a database URL such as
postgresql+psycopg://user@host/atlas; with a URL, --store-dir names the folder for object
tables and the RRID cache. Exit status 1 means errors were found.
"""
from __future__ import annotations

import argparse
import json
import sys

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

    a = p.parse_args(argv)
    try:
        return _run(a)
    except (CatalogError, QueryError, ValueError) as e:
        print(f"error: {e}", file=sys.stderr)
        return 1


def _run(a):
    if a.cmd == "ontology":
        print(json.dumps(Ontologies().snapshot_info(), indent=2))
        return 0
    with Catalog.open(a.store, store_dir=getattr(a, "store_dir", None)) as cat:
        if a.cmd == "objects":
            return _run_objects(a, cat)
        return _run_catalog(a, cat)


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
            r = cat.import_manifest(a.manifest, dry_run=a.dry_run)
            issues, ok = r.issues, r.ok
            print(r.summary())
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
            _out(cat.diff(a.a, a.b))
        elif a.rcmd == "verify":
            ok = cat.verify_release(a.tag)
            print(f"release {a.tag}: {'intact' if ok else 'DOES NOT MATCH its hash'}")
            return 0 if ok else 1
    return 0


if __name__ == "__main__":
    sys.exit(main())
