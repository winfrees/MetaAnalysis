"""Checks for the M1 requirements: generator, catalogue, ontology terms, identifiers.

The expected values here are computed independently of the catalogue code: manifests are
read with the `csv` module, ontology snapshots are read straight from their gzipped TSV
files, and queries are evaluated row by row in plain Python.
"""
from __future__ import annotations

import csv
import gzip
import io
import json
import math
import operator
import re
from importlib import resources
from pathlib import Path

import numpy as np
import pandas as pd
from sqlalchemy import text
from sqlalchemy.orm import Session

from ...catalog import FrozenError
from ...catalog.manifest import uri_to_path
from ...catalog.phi import identifier_column
from ...catalog.store import Record, Release
from ..synth import atlas as synth
from . import Context, Result

# ---- independent readers --------------------------------------------------------------


def read_sheet(manifest: Path, sheet: str) -> list[dict]:
    with open(manifest / f"{sheet}.csv", newline="", encoding="utf-8") as f:
        return list(csv.DictReader(f))


def snapshot(kind) -> dict[str, dict]:
    """Snapshot terms read directly from the bundled file, without the ontology module."""
    data = resources.files("metaatlas.ontology").joinpath("data")
    index = json.loads(data.joinpath("snapshots.json").read_text(encoding="utf-8"))
    raw = gzip.decompress(data.joinpath(index[kind]["file"]).read_bytes()).decode()
    return {r["id"]: r for r in csv.DictReader(io.StringIO(raw), delimiter="\t")}


def _key(sheet, row):
    if sheet == "files":
        return f"{row['dataset']}:{row['path']}"
    if sheet == "channels":
        return f"{row['dataset']}:{row['index']}"
    return row["id"]


KIND = {"atlas": "atlas", "cohorts": "cohort", "donors": "donor", "specimens": "specimen",
        "regions": "region", "datasets": "dataset", "files": "file", "reagents": "reagent",
        "channels": "channel"}


def _same(cell: str, stored) -> bool:
    if isinstance(stored, list):
        return [c.strip() for c in cell.split(";") if c.strip()] == stored
    if isinstance(stored, bool):
        return cell.lower() == str(stored).lower()
    if isinstance(stored, (int, float)):
        try:
            return math.isclose(float(cell), float(stored), rel_tol=0, abs_tol=0)
        except ValueError:
            return False
    return cell == stored


def _stored_value(data: dict, column: str):
    for prefix, target in (("cov.", "covariates"), ("batch.", "batch")):
        if column.startswith(prefix):
            return (data.get(target) or {}).get(column[len(prefix):], None)
    return data.get(column)


# ---- VV-H-01 --------------------------------------------------------------------------


def h01_generator(ctx: Context) -> Result:
    res = Result()
    spec = ctx.spec
    a, b = ctx.scratch("h01-a"), ctx.scratch("h01-b")
    synth.generate(a, spec)
    synth.generate(b, spec)
    other_spec = type(spec)(**{**spec.__dict__, "seed": spec.seed + 1})
    c = ctx.scratch("h01-c")
    synth.generate(c, other_spec)
    ha, hb, hc = synth.folder_hash(a), synth.folder_hash(b), synth.folder_hash(c)
    res.metrics["sha256"] = ha

    donors = pd.read_csv(a / "truth" / "donors.csv")
    sizes = donors.groupby("cohort").size().to_dict()
    want = {co.id: co.donors for co in spec.cohorts}
    res.add("cohort sizes equal the specification", sizes == want, sizes, want)

    rows, worst = [], 0.0
    for co in spec.cohorts:
        mean = np.array([co.proportions[t] for t in synth.CELL_TYPES])
        mean = mean / mean.sum()
        sub = donors[donors["cohort"] == co.id]
        for t, m in zip(synth.CELL_TYPES, mean, strict=True):
            se = math.sqrt(m * (1 - m) / (spec.concentration + 1) / len(sub))
            z = (sub[t].mean() - m) / se
            worst = max(worst, abs(z))
            rows.append({"cohort": co.id, "cell_type": t, "specified": m, "observed": sub[t].mean(),
                         "se": se, "z": z})
    res.tables["h01_proportions"] = pd.DataFrame(rows)
    k = ctx.limits["h01_mean_se"]
    res.add("mean donor proportions within the limit (worst |z|)", worst <= k, f"{worst:.2f}", f"≤ {k}")

    cl, ub = snapshot("CL"), snapshot("UBERON")
    bad = [t for t in synth.CELL_TYPES.values() if t not in cl or cl[t]["obsolete"] == "1"]
    bad += [t for t in synth.REGIONS.values() if t not in ub or ub[t]["obsolete"] == "1"]
    res.add("every CL and UBERON term used exists in the snapshot", not bad, bad or "all present", "none missing")
    res.add("same seed gives identical files; another seed does not", ha == hb and ha != hc,
            f"same: {ha == hb}, other differs: {ha != hc}", "identical / different")
    return res


# ---- VV-CAT-01 ------------------------------------------------------------------------


def cat01_import(ctx: Context) -> Result:
    res = Result()
    cat = ctx.new_catalog("cat01")
    rep = cat.import_manifest(ctx.manifest)
    res.add("no errors", rep.ok, f"{len(rep.errors)} error(s)", "0")
    rows, compared, wrong = [], 0, []
    for sheet, kind in KIND.items():
        manifest_rows = read_sheet(ctx.manifest, sheet)
        stored = {r["_key"]: r for r in cat.records(kind)}
        rows.append({"sheet": sheet, "manifest_rows": len(manifest_rows), "stored": len(stored)})
        for i, row in enumerate(manifest_rows):
            data = stored.get(_key(sheet, row))
            if data is None:
                wrong.append((sheet, i + 2, "*", "missing"))
                continue
            for col, cell in row.items():
                if cell == "":
                    continue
                compared += 1
                if not _same(cell, _stored_value(data, col)):
                    wrong.append((sheet, i + 2, col, f"{cell!r} != {_stored_value(data, col)!r}"))
    counts = pd.DataFrame(rows)
    res.tables["cat01_counts"] = counts
    res.add("entity counts equal the manifest's rows", (counts.manifest_rows == counts.stored).all(),
            f"{int(counts.stored.sum())} records", f"{int(counts.manifest_rows.sum())} rows")
    res.tables["cat01_mismatches"] = pd.DataFrame(wrong, columns=["sheet", "row", "column", "problem"])
    res.add("every non-empty manifest cell equals the stored value",
            not wrong, f"{compared - len(wrong)} of {compared} cells", "100%")
    return res


# ---- VV-CAT-02 / 07 / SEC-01: planted errors ------------------------------------------


def _planted(ctx: Context, area: str, name: str, res: Result, write_check=False):
    cat = ctx.new_catalog(name)
    rows = []
    for planted, folder in ctx.variants():
        if planted.area != area:
            continue
        m = cat.check_manifest(folder)
        errs = [(i.sheet, i.row, i.column, i.code) for i in m.errors]
        want = (planted.sheet, planted.row, planted.column, planted.code)
        found = want in errs
        others = [e for e in errs if e != want]
        written = None
        if write_check:  # the catalogue is fresh, so any atlas in it was written by a variant
            written = cat.import_manifest(folder).written or bool(cat.atlases())
        rows.append({"variant": planted.name, "description": planted.description,
                     "expected": f"{planted.sheet} r{planted.row} {planted.column} [{planted.code}]",
                     "found": found, "other_errors": len(others),
                     "others": "; ".join(f"{s} r{r} {c} [{k}]" for s, r, c, k in others[:5]),
                     **({"written": written} if write_check else {})})
    table = pd.DataFrame(rows)
    res.tables[f"{name}_planted"] = table
    n = len(table)
    res.add("each planted error detected at the right cell and code", n and table.found.all(),
            f"{int(table.found.sum())} of {n}", "100%")
    res.add("no other error reported", n and (table.other_errors == 0).all(),
            f"{int(table.other_errors.sum())} other error(s)", "0")
    if write_check:
        res.add("nothing written to the catalogue", not table.written.any(),
                f"{int(table.written.sum())} written", "0")
    return table


def cat02_rejects(ctx: Context) -> Result:
    res = Result()
    _planted(ctx, "integrity", "cat02", res, write_check=True)
    return res


def cat07_terms(ctx: Context) -> Result:
    res = Result()
    cat = ctx.new_catalog("cat07")
    cat.import_manifest(ctx.manifest)
    snaps = {k: snapshot(k) for k in ("CL", "UBERON", "HGNC")}
    stored = [("UBERON", r["uberon"]) for r in cat.records("region")]
    stored += [("HGNC", r["target_hgnc"]) for r in cat.records("channel") if r.get("target_hgnc")]
    bad = [f"{k} {v}" for k, v in stored if v not in snaps[k] or snaps[k][v]["obsolete"] == "1"]
    res.add("every stored CL / UBERON / HGNC term exists and is not obsolete", not bad,
            f"{len(stored) - len(bad)} of {len(stored)}", "100%")
    with open(ctx.truth / "rrid_cache.tsv", encoding="utf-8") as f:
        cache = {r["rrid"] for r in csv.DictReader(f, delimiter="\t")}
    rrids = [r["rrid"] for r in cat.records("reagent") if r.get("rrid")]
    missing = [r for r in rrids if r not in cache]
    res.add("every stored RRID is in the resolved-RRID cache", not missing,
            f"{len(rrids) - len(missing)} of {len(rrids)}", "100%")
    _planted(ctx, "ontology", "cat07", res)
    res.criteria[-2].name = "each planted unknown, obsolete or malformed identifier rejected at the right cell"
    return res


def sec01_identifiers(ctx: Context) -> Result:
    res = Result()
    _planted(ctx, "identifier", "sec01", res)
    res.criteria[-2].name = "each planted identifier rejected at the right cell"
    cat = ctx.new_catalog("sec01-store")
    cat.import_manifest(ctx.manifest)
    donors = cat.table("donor")
    pseudo = donors["id"].map(lambda d: bool(re.fullmatch(r"D\d{4}", d))).all()
    flagged = [c for c in donors.columns if identifier_column("donor", c)]
    res.add("stored donor IDs are pseudonymous codes; no identifier-like column stored",
            pseudo and not flagged, f"pseudonymous: {pseudo}; flagged columns: {flagged or 'none'}",
            "all pseudonymous; none")
    return res


# ---- VV-CAT-03 ------------------------------------------------------------------------


def cat03_versions(ctx: Context) -> Result:
    res = Result()
    # One manifest folder throughout: file locations stay the same, so only edited rows change
    man = ctx.copy_manifest("cat03")
    cat = ctx.new_catalog("cat03")
    first = cat.import_manifest(man)
    total = sum(first.created.values())
    again = cat.import_manifest(man)
    changed = sum(again.created.values()) + sum(again.updated.values())
    res.add("second import changes 0 records", changed == 0 and not again.written,
            f"{changed} changed, {sum(again.unchanged.values())} unchanged", f"0 changed, {total} unchanged")

    k = int(ctx.limits["cat03_changed_rows"])
    donors = read_sheet(man, "donors")
    header = list(donors[0])
    picked = [donors[i]["id"] for i in range(1, 1 + 2 * k, 2)]
    before = {d: cat.history("donor", d)[0]["data"] for d in picked}
    for d in donors:
        if d["id"] in picked:
            d["diagnosis"] = d["diagnosis"] + " (revised)"
    with open(man / "donors.csv", "w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, header, lineterminator="\n")
        w.writeheader()
        w.writerows(donors)
    rep = cat.import_manifest(man)
    res.add("exactly k records updated", rep.updated == {"donor": k}, rep.updated, {"donor": k})
    versions = {}
    for kind in KIND.values():
        for r in cat.records(kind):
            versions[(kind, r["_key"])] = r["_version"]
    v2 = sorted(key for (kind, key), v in versions.items() if v == 2)
    others_v1 = all(v == 1 for (kind, key), v in versions.items() if key not in picked or kind != "donor")
    res.add("the changed records are at version 2, all others at version 1",
            v2 == sorted(picked) and others_v1, f"version 2: {v2}", f"version 2: {sorted(picked)}")
    kept = all(cat.history("donor", d)[0]["data"] == before[d] and len(cat.history("donor", d)) == 2
               for d in picked)
    res.add("the old versions are kept unchanged", kept, kept, True)
    return res


# ---- VV-CAT-04 ------------------------------------------------------------------------


def cat04_checksums(ctx: Context) -> Result:
    res = Result()
    man = ctx.copy_manifest("cat04")
    cat = ctx.new_catalog("cat04")
    cat.import_manifest(man)
    base = cat.verify_files()
    res.add("unchanged files: 0 reported", all(c.status == "ok" for c in base),
            f"{sum(c.status != 'ok' for c in base)} of {len(base)}", "0")
    files = cat.records("file")[: int(ctx.limits["cat04_files"])]
    rows = []
    for f in files:
        p = uri_to_path(f["uri"])
        data = p.read_bytes()
        pos = len(data) // 2
        p.write_bytes(data[:pos] + bytes([data[pos] ^ 0x01]) + data[pos + 1:])
        flagged = [(c.key, c.status) for c in cat.verify_files() if c.status != "ok"]
        p.write_bytes(data)
        rows.append({"file": f["_key"], "flagged": flagged,
                     "ok": flagged == [(f["_key"], "checksum_changed")]})
    table = pd.DataFrame(rows)
    res.tables["cat04_single_byte"] = table
    res.add("each single-byte change reported for that file only", table.ok.all(),
            f"{int(table.ok.sum())} of {len(table)}", "100%")
    victim = uri_to_path(files[0]["uri"])
    keep = victim.read_bytes()
    victim.unlink()
    flagged = [(c.key, c.status) for c in cat.verify_files() if c.status != "ok"]
    victim.write_bytes(keep)
    res.add("a deleted file reported as missing", flagged == [(files[0]["_key"], "missing")], flagged,
            [(files[0]["_key"], "missing")])
    return res


# ---- VV-CAT-05 ------------------------------------------------------------------------

_PY_OPS = {"==": operator.eq, "!=": operator.ne, "<": operator.lt, "<=": operator.le,
           ">": operator.gt, ">=": operator.ge}


def _oracle(node, row):
    """Row-by-row evaluation with the documented semantics (missing values compare False)."""
    tag = node[0]
    if tag == "and":
        return _oracle(node[1], row) and _oracle(node[2], row)
    if tag == "or":
        return _oracle(node[1], row) or _oracle(node[2], row)
    if tag == "not":
        return not _oracle(node[1], row)
    _, col, op, val = node
    x = row.get(col)
    if x is None or (isinstance(x, float) and math.isnan(x)):
        return False
    if op == "in":
        return x in val
    if op == "not in":
        return x not in val
    return _PY_OPS[op](x, val)


def _render(node):
    tag = node[0]
    if tag in ("and", "or"):
        return f"({_render(node[1])} {tag} {_render(node[2])})"
    if tag == "not":
        return f"not ({_render(node[1])})"
    _, col, op, val = node
    return f"{col} {op} {val!r}"


def _random_expr(rng, leaves, depth):
    if depth == 0 or rng.random() < 0.35:
        return leaves[int(rng.integers(len(leaves)))](rng)
    r = rng.random()
    if r < 0.15:
        return ("not", _random_expr(rng, leaves, depth - 1))
    return ("and" if r < 0.6 else "or", _random_expr(rng, leaves, depth - 1),
            _random_expr(rng, leaves, depth - 1))


def _num(v):
    try:
        return float(v)
    except (TypeError, ValueError):
        return None


def cat05_queries(ctx: Context) -> Result:
    res = Result()
    cat = ctx.new_catalog("cat05")
    cat.import_manifest(ctx.manifest)
    man = ctx.manifest
    donors = [{**d, "cov.egfr": _num(d["cov.egfr"])} for d in read_sheet(man, "donors")]
    specimens = {s["id"]: s for s in read_sheet(man, "specimens")}
    by_id = {d["id"]: d for d in donors}
    datasets = []
    for d in read_sheet(man, "datasets"):
        donor = by_id[specimens[d["specimen"]]["donor"]]
        datasets.append({"id": d["id"], "modality": d["modality"], "qc": d["qc"],
                         "voxel_z_um": _num(d["voxel_z_um"]),
                         **{f"donor.{k}": v for k, v in donor.items()}})

    sites = sorted({d["site"] for d in donors}) + ["SITE-Z"]
    bands = list(synth.AGE_BANDS)
    diags = sorted({d["diagnosis"] for d in donors})
    mods = list(synth.MODALITIES) + ["codex"]

    def donor_leaves(prefix=""):
        p = prefix
        return [
            lambda r: ("cmp", f"{p}site", ["==", "!="][int(r.integers(2))], sites[int(r.integers(len(sites)))]),
            lambda r: ("cmp", f"{p}sex", "==", ["female", "male", "other"][int(r.integers(3))]),
            lambda r: ("cmp", f"{p}age_band", ["in", "not in"][int(r.integers(2))],
                       [str(b) for b in r.choice(bands, size=int(r.integers(1, 4)), replace=False)]),
            lambda r: ("cmp", f"{p}diagnosis", ["in", "not in"][int(r.integers(2))],
                       [str(b) for b in r.choice(diags, size=int(r.integers(1, len(diags))), replace=False)]),
            lambda r: ("cmp", f"{p}cov.egfr", ["<", "<=", ">", ">=", "!="][int(r.integers(5))],
                       round(float(r.uniform(5, 140)), 1)),
        ]
    ds_leaves = donor_leaves("donor.") + [
        lambda r: ("cmp", "modality", ["==", "!="][int(r.integers(2))], mods[int(r.integers(len(mods)))]),
        lambda r: ("cmp", "qc", "==", ["passed", "failed"][int(r.integers(2))]),
        lambda r: ("cmp", "voxel_z_um", [">=", "<", "=="][int(r.integers(3))], [0.5, 1.0, 2.0][int(r.integers(3))]),
    ]

    rng = np.random.default_rng(ctx.spec.seed + 5)
    rows = []
    n = int(ctx.limits["cat05_queries"])
    for i in range(n):
        on_datasets = i % 2 == 1
        node = _random_expr(rng, ds_leaves if on_datasets else donor_leaves(), 3)
        expr = _render(node)
        source = datasets if on_datasets else donors
        want = sorted(r["id"] for r in source if _oracle(node, r))
        found = cat.datasets(expr) if on_datasets else cat.query("donor", expr)
        got = sorted(found["id"]) if len(found) else []
        rows.append({"target": "datasets" if on_datasets else "donors", "query": expr,
                     "expected": len(want), "returned": len(got), "match": got == want})
    table = pd.DataFrame(rows)
    res.tables["cat05_queries"] = table
    res.add("every query returns the same IDs as the independent evaluation", table.match.all(),
            f"{int(table.match.sum())} of {n}", "100%")

    expected = {c["id"]: set() for c in read_sheet(man, "cohorts")}
    for d in donors:
        for c in [x for x in d["cohorts"].split(";") if x]:
            expected[c].add(d["id"])
        if d["cov.egfr"] is not None and d["cov.egfr"] < 45:
            expected["LOW-EGFR"].add(d["id"])
    crow = [{"cohort": c, "expected": len(v), "returned": len(cat.cohort_donors(c)),
             "match": set(cat.cohort_donors(c)) == v} for c, v in expected.items()]
    ct = pd.DataFrame(crow)
    res.tables["cat05_cohorts"] = ct
    res.add("every cohort's donors equal the independently computed members", ct.match.all(),
            f"{int(ct.match.sum())} of {len(ct)}", "100%")
    return res


# ---- VV-CAT-06 ------------------------------------------------------------------------


def _refused(fn):
    try:
        fn()
    except FrozenError:
        return True
    except Exception as e:  # database trigger
        return "immutable" in str(e) or "never" in str(e)
    return False


def cat06_releases(ctx: Context) -> Result:
    res = Result()
    man = ctx.copy_manifest("cat06")
    cat = ctx.new_catalog("cat06")
    cat.import_manifest(man)
    atlas = read_sheet(man, "atlas")[0]["id"]
    r1 = cat.freeze(atlas, "r1", "first")
    donors_r1 = cat.table("donor", release="r1").to_dict("records")

    def orm_release():
        with Session(cat.engine) as s:
            s.get(Release, "r1").note = "changed"
            s.commit()

    def orm_record():
        with Session(cat.engine) as s:
            rec = s.query(Record).first()
            rec.data = {**rec.data, "x": 1}
            s.commit()

    def sql(statement):
        def run():
            with cat.engine.begin() as c:
                c.execute(text(statement))
        return run

    attempts = {
        "ORM: edit a release": orm_release,
        "ORM: edit a record version": orm_record,
        "SQL: UPDATE releases": sql("UPDATE releases SET note = 'x'"),
        "SQL: DELETE release_members": sql("DELETE FROM release_members"),
        "SQL: UPDATE records data": sql("UPDATE records SET content_hash = 'x'"),
        "SQL: DELETE records": sql("DELETE FROM records"),
    }
    table = pd.DataFrame([{"attempt": k, "refused": _refused(f)} for k, f in attempts.items()])
    res.tables["cat06_writes"] = table
    res.add("ORM and SQL writes to releases and record versions are refused", table.refused.all(),
            f"{int(table.refused.sum())} of {len(table)} refused", "100%")

    # a later import: two donors change, one reagent is added
    donors = read_sheet(man, "donors")
    changed = [donors[0]["id"], donors[2]["id"]]
    for d in donors:
        if d["id"] in changed:
            d["site"] = d["site"] + "-moved"
    with open(man / "donors.csv", "w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, list(donors[0]), lineterminator="\n")
        w.writeheader()
        w.writerows(donors)
    with open(man / "reagents.csv", "a", newline="", encoding="utf-8") as f:
        f.write("Hoechst,stain,Hoechst 33342,,,\n")
    rep = cat.import_manifest(man)
    r2 = cat.freeze(atlas, "r2", "second")
    same = (cat.release("r1").catalogue_hash == r1.catalogue_hash
            and cat.table("donor", release="r1").to_dict("records") == donors_r1)
    res.add("release hash and content unchanged after a later import; verify passes",
            rep.ok and same and cat.verify_release("r1") and cat.verify_release("r2"),
            f"hash unchanged: {same}; verify r1/r2: {cat.verify_release('r1')}/{cat.verify_release('r2')}",
            "unchanged; True/True")
    d = cat.diff("r1", "r2")
    got = sorted(zip(d.kind, d.key, d.change, strict=True))
    want = sorted([("donor", k, "changed") for k in changed] + [("reagent", "Hoechst", "added")])
    res.tables["cat06_diff"] = d
    res.add("release diff lists exactly the changed entities", got == want and r2.catalogue_hash != r1.catalogue_hash,
            got, want)
    return res


# ---- VV-CAT-08 ------------------------------------------------------------------------


def cat08_channels(ctx: Context) -> Result:
    res = Result()
    cat = ctx.new_catalog("cat08")
    cat.import_manifest(ctx.manifest)
    hgnc = snapshot("HGNC")
    symbol_to_id = {r["label"]: i for i, r in hgnc.items() if r["obsolete"] == "0"}
    panel = {p[0]: p for p in synth.PANEL}
    rows = []
    for ch in cat.records("channel"):
        gene = panel[ch["reagent"]][3]
        want_id = symbol_to_id.get(gene) if gene else None
        rows.append({"channel": ch["_key"], "reagent": ch["reagent"], "gene": gene,
                     "target_hgnc": ch.get("target_hgnc"), "expected_hgnc": want_id,
                     "marker": ch.get("marker"), "target_ok": ch.get("target_hgnc") == want_id,
                     "marker_ok": ch.get("marker") == (hgnc[want_id]["label"] if want_id else None)})
    t = pd.DataFrame(rows)
    res.tables["cat08_channels"] = t
    res.add("every channel's reagent and HGNC target equal the panel", t.target_ok.all(),
            f"{int(t.target_ok.sum())} of {len(t)}", "100%")
    res.add("marker equals the approved HGNC symbol of the target", t.marker_ok.all(),
            f"{int(t.marker_ok.sum())} of {len(t)}", "100%")
    reag = {r["id"]: r for r in cat.records("reagent")}
    a, b = reag.get("aCD3-UCHT1"), reag.get("aCD3-SP7")
    targets = {r: set(t.loc[t.reagent == r, "target_hgnc"]) for r in ("aCD3-UCHT1", "aCD3-SP7")}
    ok = (a and b and a["clone"] != b["clone"] and a["rrid"] != b["rrid"]
          and targets["aCD3-UCHT1"] == targets["aCD3-SP7"] and len(targets["aCD3-SP7"]) == 1)
    res.add("the two anti-CD3 clones are distinct reagents with the same target", bool(ok),
            f"clones {a and a['clone']} / {b and b['clone']}; targets {targets}", "distinct; same target")
    return res


CHECKS = {f.__name__: f for f in (h01_generator, cat01_import, cat02_rejects, cat03_versions,
                                  cat04_checksums, cat05_queries, cat06_releases, cat07_terms,
                                  cat08_channels, sec01_identifiers)}
