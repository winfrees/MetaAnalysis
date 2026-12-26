"""`metaatlas-vv`: the verification and validation suite.

    metaatlas-vv generate vv/truth [--quick] [--seed N] [--omics] [--xenium] [--visium]   the synthetic atlas;
                                                       --omics adds tier S3 (snRNA-seq AnnData),
                                                       --xenium tier S4 (Xenium bundles)
                                                       --visium tier S3b (Space Ranger outputs)
    metaatlas-vv run vv/truth vv/results [--only ID|AREA ...] [--skip ID|AREA ...] [--limits FILE] [--db URL] [--strict]
    metaatlas-vv merge vv/results SHARD ... [--strict]      one report from shards of the suite
    metaatlas-vv report vv/results                         report.html + report.md
    metaatlas-vv all vv [--quick] [--strict] [--db URL]    generate + run + report
    metaatlas-vv hash vv/truth                             SHA-256 of the generated truth
    metaatlas-vv demo demo/                                a demo store for the GUI (atlas + S3, ingested,
                                                           one experiment and one integration run)
    metaatlas-vv requirements [--out docs/vv/requirements.md]   the requirements document

--db runs the catalogue checks on PostgreSQL (one temporary database per check), e.g.
postgresql+psycopg://postgres@localhost/postgres. --strict exits with status 1 unless every
requirement that has a check passed; NOT RUN counts as a failure. Only the criteria listed in
KNOWN_FAILURES (requirements.py) may fail; they are printed and reported. With --only or
--skip (a shard of the suite), only the selected requirements count; `merge` gates over all of
them, so a requirement that no shard selected fails it. --only and --skip take IDs (VV-UNS-15) or
areas' codes (UNS: every VV-UNS-*).
"""
from __future__ import annotations

import argparse
import json
import os
import sys
from pathlib import Path

from . import report
from .requirements import MILESTONES, markdown
from .run import gate_name, known, merge, run, strict_ok
from .synth.atlas import AtlasSpec, folder_hash, generate, quick_spec


def _print_known(doc):
    """The known failures of a run; as warnings on the run's page in GitHub Actions."""
    failing, passing = known(doc)
    actions = os.environ.get("GITHUB_ACTIONS") == "true"
    for rid, name, measured in failing:
        print(f"{'::warning title=Known V&V failure::' if actions else 'known failure: '}{rid}: {name}: {measured}")
    for rid in passing:
        print(f"note: {rid} is listed as a known failure, and that criterion passed in this run")


def main(argv=None):
    p = argparse.ArgumentParser(prog="metaatlas-vv", description=__doc__,
                                formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = p.add_subparsers(dest="cmd", required=True)
    g = sub.add_parser("generate")
    g.add_argument("truth")
    g.add_argument("--omics", action="store_true", help="add tier S3: snRNA-seq AnnData files (needs anndata)")
    g.add_argument("--xenium", action="store_true", help="add tier S4: Xenium bundles, v1 and 5K panels (needs h5py)")
    g.add_argument("--visium", action="store_true", help="add tier S3b: Visium Space Ranger outputs (needs h5py)")
    r = sub.add_parser("run")
    r.add_argument("truth")
    r.add_argument("results")
    rep = sub.add_parser("report")
    rep.add_argument("results")
    a = sub.add_parser("all")
    a.add_argument("folder")
    h = sub.add_parser("hash")
    h.add_argument("truth")
    dm = sub.add_parser("demo")
    dm.add_argument("folder")
    mg = sub.add_parser("merge")
    mg.add_argument("results")
    mg.add_argument("shards", nargs="+")
    mg.add_argument("--strict", action="store_true")
    rq = sub.add_parser("requirements")
    rq.add_argument("--out", help="write to this file (UTF-8) instead of standard output")
    for sp in (g, a):
        sp.add_argument("--quick", action="store_true", help="fewer donors: a few times faster")
        sp.add_argument("--seed", type=int)
    for sp in (r, a):
        sp.add_argument("--only", nargs="+")
        sp.add_argument("--skip", nargs="+")
        sp.add_argument("--limits", help="JSON file overriding acceptance limits")
        sp.add_argument("--db", help="PostgreSQL server URL (default: SQLite)")
        sp.add_argument("--strict", action="store_true")
        sp.add_argument("--milestone", choices=MILESTONES,
                        help="gate only the milestones up to this one (default: every requirement with a check)")
    args = p.parse_args(argv)

    if args.cmd == "requirements":
        if args.out:
            Path(args.out).write_text(markdown(), encoding="utf-8", newline="\n")
        else:
            sys.stdout.reconfigure(encoding="utf-8")
            sys.stdout.write(markdown())
        return 0
    if args.cmd == "demo":
        from .synth.demo import build
        info = build(args.folder)
        print(f"demo store: {info['store']}  (metaatlas gui {info['store']})")
        return 0
    if args.cmd == "hash":
        print(folder_hash(args.truth))
        return 0
    if args.cmd == "report":
        print(report.write(args.results))
        return 0
    if args.cmd == "merge":
        doc = merge(args.results, args.shards)
        path = report.write(args.results)
        ok = strict_ok(doc)
        print(f"report: {path}  ({len(args.shards)} shards; {gate_name(doc)}: {'PASSED' if ok else 'NOT PASSED'})")
        _print_known(doc)
        return 0 if (ok or not args.strict) else 1

    def spec():
        s = quick_spec() if args.quick else AtlasSpec()
        if args.seed is not None:
            s.seed = args.seed
        return s

    if args.cmd == "generate":
        info = generate(args.truth, spec())
        print(f"synthetic atlas written to {args.truth}: {info['counts']}")
        if args.omics:
            from .synth import omics
            s3 = omics.add(args.truth)
            print(f"tier S3: {s3['datasets']} snRNA-seq dataset(s), {s3['nuclei']} nuclei")
        if args.xenium:
            from .synth import xenium
            s4 = xenium.add(args.truth)
            print(f"tier S4: {s4['datasets']} Xenium section(s), panels {s4['panels']}")
        if args.visium:
            from .synth import visium
            s3b = visium.add(args.truth)
            print(f"tier S3b: {s3b['datasets']} Visium section(s), {s3b['field_um']:.0f} µm fields")
        return 0
    truth = Path(args.truth) if args.cmd == "run" else Path(args.folder) / "truth"
    results = Path(args.results) if args.cmd == "run" else Path(args.folder) / "results"
    if args.cmd == "all":
        generate(truth, spec())
    limits = json.loads(Path(args.limits).read_text(encoding="utf-8")) if args.limits else None
    doc = run(truth, results, args.only, limits, args.db, args.milestone, skip=args.skip)
    path = report.write(results)
    ok = strict_ok(doc, selected_only=bool(args.only or args.skip))
    print(f"report: {path}  ({gate_name(doc)}: {'PASSED' if ok else 'NOT PASSED'})")
    _print_known(doc)
    return 0 if (ok or not args.strict) else 1


if __name__ == "__main__":
    sys.exit(main())
