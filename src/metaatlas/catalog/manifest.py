"""Read and validate a manifest: the spreadsheet a curator fills in to describe an atlas.

A manifest is a folder of CSV files or one Excel workbook, with one sheet per entity kind:

    atlas  cohorts  donors  specimens  regions  datasets  files  reagents  channels

(`atlas` holds exactly one row: one manifest describes one atlas.) The first row of each sheet
names the columns; see `docs/catalog.md` for every column. Empty cells mean "not given".
List columns (`cohorts.donors`, `donors.cohorts`) separate items with `;`. Columns starting
with `cov.` (donors) or `batch.` (datasets) fill the covariates and batch keys.

Validation never stops at the first problem: it returns every issue with the sheet, the
spreadsheet row (the header is row 1) and the column, so a curator can fix them all at once.
"""
from __future__ import annotations

import hashlib
import os
from collections import Counter, defaultdict
from concurrent.futures import ThreadPoolExecutor
from dataclasses import asdict, dataclass, field
from pathlib import Path

import pandas as pd
from pydantic import ValidationError

from ..ontology import Ontologies, RRIDCache
from . import phi
from .models import DICT_PREFIX, LIST_FIELDS, MODELS, ORDER, TERM_FIELDS, Entity
from .query import QueryError
from .query import columns as query_columns

SHEETS = {"atlas": "atlas", "cohorts": "cohort", "donors": "donor", "specimens": "specimen",
          "regions": "region", "datasets": "dataset", "files": "file", "reagents": "reagent",
          "channels": "channel", "panels": "panel"}
SHEET_OF = {v: k for k, v in SHEETS.items()}


@dataclass
class Issue:
    sheet: str
    row: int | None      # spreadsheet row (header = 1); None for sheet-level issues
    column: str | None
    code: str
    message: str
    severity: str = "error"  # "error" stops the import; "warning" does not

    def __str__(self):
        where = self.sheet + (f" row {self.row}" if self.row else "") + (f", {self.column}" if self.column else "")
        return f"{self.severity.upper()} [{self.code}] {where}: {self.message}"


@dataclass
class Item:
    entity: Entity
    sheet: str
    row: int
    data: dict = field(default_factory=dict)  # what is stored: model data + computed values


@dataclass
class Manifest:
    source: Path
    sha256: str
    sheets: dict[str, pd.DataFrame]
    items: list[Item] = field(default_factory=list)
    issues: list[Issue] = field(default_factory=list)

    @property
    def errors(self):
        return [i for i in self.issues if i.severity == "error"]

    @property
    def warnings(self):
        return [i for i in self.issues if i.severity == "warning"]

    @property
    def atlas(self):
        a = [it for it in self.items if it.entity.kind == "atlas"]
        return a[0].entity.id if a else None

    def issues_table(self):
        return pd.DataFrame([asdict(i) for i in self.issues],
                            columns=["sheet", "row", "column", "code", "message", "severity"])


# ---- reading ----------------------------------------------------------------------------


def _sha256_of_path(path: Path):
    h = hashlib.sha256()
    files = sorted(p for p in path.rglob("*.csv")) if path.is_dir() else [path]
    for f in files:
        h.update(f.name.encode())
        h.update(f.read_bytes())
    return h.hexdigest()


def read(path) -> tuple[dict[str, pd.DataFrame], list[Issue]]:
    """Sheets of a manifest folder (CSV) or workbook (.xlsx), as text."""
    path = Path(path)
    issues, sheets = [], {}
    if path.is_dir():
        raw = {f.stem.lower(): pd.read_csv(f, dtype=str, keep_default_na=False, encoding="utf-8-sig")
               for f in sorted(path.glob("*.csv"))}
    elif path.suffix.lower() in (".xlsx", ".xlsm"):
        raw = {k.lower(): v for k, v in
               pd.read_excel(path, sheet_name=None, dtype=str, keep_default_na=False).items()}
    else:
        raise ValueError(f"{path}: a manifest is a folder of CSV files or an .xlsx workbook")
    for name, df in raw.items():
        if name not in SHEETS:
            issues.append(Issue(name, None, None, "unknown_sheet",
                                f"unknown sheet; expected one of {', '.join(SHEETS)}"))
            continue
        df.columns = [str(c).strip() for c in df.columns]
        sheets[name] = df.map(lambda v: v.strip() if isinstance(v, str) else v)
    return sheets, issues


def _cell(value):
    return None if value is None or (isinstance(value, str) and value == "") else value


def _parse_scalar(v):
    low = v.lower()
    if low in ("true", "false"):
        return low == "true"
    for cast in (int, float):
        try:
            return cast(v)
        except ValueError:
            pass
    return v


def _row_to_fields(kind, row: dict):
    """Manifest row -> model fields, and a map field -> column (for error messages)."""
    fields, where = {}, {}
    prefix, target = DICT_PREFIX.get(kind, (None, None))
    for col, val in row.items():
        val = _cell(val)
        if prefix and col.startswith(prefix):
            if val is not None:
                fields.setdefault(target, {})[col[len(prefix):]] = _parse_scalar(val)
                where[target] = col
            continue
        if val is None:
            continue
        if col in LIST_FIELDS.get(kind, ()):
            val = [v.strip() for v in val.split(";") if v.strip()]
        fields[col] = val
        where[col] = col
    return fields, where


# ---- validation -------------------------------------------------------------------------


def _pydantic_issues(sheet, rowno, err: ValidationError, where):
    out = []
    for e in err.errors():
        loc = e["loc"]
        column = where.get(loc[0], loc[0]) if loc else None
        msg = e["msg"].removeprefix("Value error, ")
        code = e["type"]
        if loc and loc[0] == "age" and code == "less_than_equal":
            msg, code = "ages over 89 must be given as age_band '90+'", "possible_identifier"
        if code == "extra_forbidden":
            msg, code = "unknown column", "unknown_column"
        if code == "literal_error" and "expected" in e.get("ctx", {}):
            msg = f"must be one of {e['ctx']['expected']}"
        out.append(Issue(sheet, rowno, str(column) if column is not None else None, code, msg))
    return out


def load(path, existing=None, ontologies=None, rrids=None, hash_files=True, workers=8) -> Manifest:
    """Read and fully validate a manifest.

    `existing` maps (kind, key) -> data for the current records of the same atlas already in
    the catalogue, so a manifest may refer to entities imported earlier.
    """
    path = Path(path)
    existing = existing or {}
    ontologies = ontologies or Ontologies()
    rrids = rrids or RRIDCache()
    sheets, issues = read(path)
    m = Manifest(path, _sha256_of_path(path), sheets, issues=issues)

    # 1. rows -> models; identifier checks on columns and values
    seen: dict[tuple[str, str], int] = {}
    failed: set[tuple[str, str]] = set()  # rows already reported: no knock-on reference errors
    for kind in ORDER:
        sheet = SHEET_OF[kind]
        df = sheets.get(sheet)
        if df is None:
            continue
        for col in df.columns:
            if (reason := phi.identifier_column(kind, col)):
                m.issues.append(Issue(sheet, None, col, "possible_identifier", reason))
        for i, row in enumerate(df.to_dict("records")):
            rowno = i + 2
            if all(_cell(v) is None for v in row.values()):
                continue
            bad = False
            for col, val in row.items():
                if (reason := phi.identifier_value(kind, val)):
                    m.issues.append(Issue(sheet, rowno, col, "possible_identifier", reason))
                    bad = True
            fields, where = _row_to_fields(kind, row)
            try:
                ent = MODELS[kind](**fields)
            except ValidationError as e:
                m.issues.extend(_pydantic_issues(sheet, rowno, e, where))
                failed.add((kind, _raw_key(kind, fields)))
                continue
            if bad:
                failed.add((kind, ent.key()))
                continue
            k = (kind, ent.key())
            if k in seen:
                m.issues.append(Issue(sheet, rowno, "id", "duplicate_id",
                                      f"{ent.key()} is already defined in row {seen[k]}"))
                continue
            seen[k] = rowno
            m.items.append(Item(ent, sheet, rowno, ent.data()))

    atlases = [it for it in m.items if it.entity.kind == "atlas"]
    if len(atlases) != 1 and not any(i.sheet == "atlas" for i in m.errors):
        m.issues.append(Issue("atlas", None, None, "atlas_count",
                              f"the atlas sheet must have exactly one row (found {len(atlases)})"))

    # 2. references (within the manifest, or to records already in the catalogue)
    known = {(it.entity.kind, it.entity.key()): it.data for it in m.items}
    known_all = {**existing, **known}

    def exists(kind, key):
        return (kind, key) in known_all or (kind, key) in failed

    for it in m.items:
        e, sheet, rowno = it.entity, it.sheet, it.row
        if (p := e.parent()) and not exists(*p):
            m.issues.append(Issue(sheet, rowno, p[0], "unknown_reference", f"no {p[0]} '{p[1]}'"))
        if e.kind == "donor":
            for c in e.cohorts:
                if not exists("cohort", c):
                    m.issues.append(Issue(sheet, rowno, "cohorts", "unknown_reference", f"no cohort '{c}'"))
        if e.kind == "cohort":
            for d in e.donors:
                if not exists("donor", d):
                    m.issues.append(Issue(sheet, rowno, "donors", "unknown_reference", f"no donor '{d}'"))
        if e.kind == "dataset" and e.region:
            reg = known_all.get(("region", e.region))
            if reg is None:
                m.issues.append(Issue(sheet, rowno, "region", "unknown_reference", f"no region '{e.region}'"))
            elif reg["specimen"] != e.specimen:
                m.issues.append(Issue(sheet, rowno, "region", "inconsistent_reference",
                                      f"region '{e.region}' belongs to specimen '{reg['specimen']}', "
                                      f"not '{e.specimen}'"))
        if e.kind == "dataset" and e.adjacent:
            adj = known_all.get(("dataset", e.adjacent))
            if adj is None and not exists("dataset", e.adjacent):
                m.issues.append(Issue(sheet, rowno, "adjacent", "unknown_reference", f"no dataset '{e.adjacent}'"))
            elif adj is not None and adj.get("specimen") != e.specimen:
                m.issues.append(Issue(sheet, rowno, "adjacent", "inconsistent_reference",
                                      f"dataset '{e.adjacent}' belongs to specimen '{adj.get('specimen')}', "
                                      f"not '{e.specimen}': adjacent sections are of one specimen"))
        if e.kind == "dataset" and e.panel and not exists("panel", e.panel):
            m.issues.append(Issue(sheet, rowno, "panel", "unknown_reference", f"no panel '{e.panel}'"))
        if e.kind == "channel" and e.reagent and not exists("reagent", e.reagent):
            m.issues.append(Issue(sheet, rowno, "reagent", "unknown_reference", f"no reagent '{e.reagent}'"))

    # 3. query-defined cohorts: the query must parse and use donor columns only
    donor_cols = set(MODELS["donor"].model_fields) - {"kind", "covariates"}
    for (kind, _), data in known_all.items():
        if kind == "donor":
            donor_cols |= {f"cov.{c}" for c in data.get("covariates", {})}
    for it in m.items:
        if it.entity.kind == "cohort" and it.entity.query:
            try:
                unknown = query_columns(it.entity.query) - donor_cols
            except QueryError as e:
                m.issues.append(Issue(it.sheet, it.row, "query", "invalid_query", str(e)))
                continue
            if unknown:
                m.issues.append(Issue(it.sheet, it.row, "query", "invalid_query",
                                      f"unknown donor column(s): {', '.join(sorted(unknown))}"))

    # 4. ontology terms and reagent identifiers (decision D3)
    for it in m.items:
        for fname, kinds in TERM_FIELDS.get(it.entity.kind, {}).items():
            value = getattr(it.entity, fname)
            if value is None:
                continue
            m.issues.extend(_check_term(it, fname, value, kinds, ontologies, rrids))
        if it.entity.kind == "channel" and it.entity.target_hgnc and not it.entity.marker:
            it.data["marker"] = ontologies.label("HGNC", it.entity.target_hgnc) or None

    base = path if path.is_dir() else path.parent
    # 5. gene panels: read the gene lists, check the symbols against HGNC (E1)
    for it in (x for x in m.items if x.entity.kind == "panel"):
        m.issues.extend(_read_panel(it, base, ontologies))

    # 5b. adjacent-section transforms (E3.11): read into the record, so they are versioned with it
    for it in (x for x in m.items if x.entity.kind == "dataset" and x.entity.adjacent_transform):
        m.issues.extend(_read_affine(it, base))

    # 6. files: resolve, measure and check against an expected checksum
    files = [it for it in m.items if it.entity.kind == "file"]
    if hash_files and files:
        with ThreadPoolExecutor(max_workers=workers) as pool:
            # a file that holds many donors is listed for each of their datasets: measure it once
            paths = list(dict.fromkeys(it.entity.path for it in files))
            measured = dict(zip(paths, pool.map(lambda p: _measure(base, p), paths), strict=True))
            results = [measured[it.entity.path] for it in files]
        for it, (uri, size, digest, problem) in zip(files, results, strict=True):
            it.data.update(uri=uri, size=size, sha256=digest)
            if problem:
                m.issues.append(Issue(it.sheet, it.row, "path", "file_not_found", problem))
            elif it.entity.sha256 and it.entity.sha256 != digest:
                m.issues.append(Issue(it.sheet, it.row, "sha256", "checksum_mismatch",
                                      f"file has SHA-256 {digest[:12]}…, manifest says {it.entity.sha256[:12]}…"))
            if not problem and it.entity.format == "xenium":
                # what a data release changed is compared on these (E1.11)
                from ..io import AdapterError
                from ..io.xenium import summary
                try:
                    it.data["xenium"] = summary(uri_to_path(uri))
                except (AdapterError, OSError, ValueError) as e:
                    m.issues.append(Issue(it.sheet, it.row, "path", "invalid_bundle", f"not a readable Xenium "
                                          f"bundle: {e}", "warning"))
    return m


def read_affine(path) -> list[list[float]]:
    """A 2-D affine from a JSON file: {"matrix": 2 × 3 or 3 × 3} (or the bare matrix), mapping
    µm of the dataset to µm of its adjacent section. IBIF napari's registration writes this."""
    import json

    import numpy as np
    raw = json.loads(Path(path).read_text(encoding="utf-8"))
    m = np.asarray(raw.get("matrix") if isinstance(raw, dict) else raw, float)
    if m.shape == (3, 3):
        if not np.allclose(m[2], [0, 0, 1]):
            raise ValueError("a 3 × 3 affine's last row must be 0 0 1")
        m = m[:2]
    if m.shape != (2, 3) or not np.isfinite(m).all():
        raise ValueError(f"an affine is 2 × 3 or 3 × 3, not {m.shape}")
    if abs(np.linalg.det(m[:, :2])) < 1e-9:
        raise ValueError("the affine is singular")
    return m.tolist()


def _read_affine(it, base):
    rel = it.entity.adjacent_transform
    p = base / rel
    if not p.exists():
        return [Issue(it.sheet, it.row, "adjacent_transform", "file_not_found", f"{rel} does not exist")]
    try:
        it.data["adjacent_affine"] = read_affine(p)
    except (ValueError, TypeError, KeyError) as e:
        return [Issue(it.sheet, it.row, "adjacent_transform", "invalid_value", f"{rel}: {e}")]
    return []


def _read_panel(it, base, ontologies):
    """Read a panel's gene list into its record: genes, HGNC ids, add-ons, checksum."""
    from ..io.xenium import read_gene_list
    issues = []
    e = it.entity
    genes, addons = [], []
    for fname, target in (("genes_file", genes), ("addons_file", addons)):
        rel = getattr(e, fname)
        if not rel:
            continue
        p = (base / rel)
        if not p.exists():
            issues.append(Issue(it.sheet, it.row, fname, "file_not_found", f"{rel} does not exist"))
            continue
        try:
            target.extend(read_gene_list(p))
        except ValueError as err:
            issues.append(Issue(it.sheet, it.row, fname, "invalid_panel", str(err)))
            continue
        it.data[fname.replace("_file", "_sha256")] = hashlib.sha256(p.read_bytes()).hexdigest()
    if not genes and not issues:
        issues.append(Issue(it.sheet, it.row, "genes_file", "invalid_panel", "the panel lists no genes"))
    dup = sorted(g for g, n in Counter(genes).items() if n > 1)
    if dup:
        issues.append(Issue(it.sheet, it.row, "genes_file", "duplicate_gene",
                            f"genes listed twice: {', '.join(dup[:10])}"))
    allg = list(dict.fromkeys(genes + addons))
    hgnc = {g: ontologies.gene_symbol(g) for g in allg}
    unknown = [g for g, h in hgnc.items() if h is None]
    if unknown:
        issues.append(Issue(it.sheet, it.row, "genes_file", "unknown_gene_symbol",
                            f"{len(unknown)} of {len(allg)} genes are not approved HGNC symbols "
                            f"(e.g. {', '.join(unknown[:8])}); they are kept as given", "warning"))
    it.data.update(genes=allg, addons=addons, n_genes=len(allg), hgnc=hgnc)
    return issues


def _raw_key(kind, fields):
    if kind == "file":
        return f"{fields.get('dataset')}:{fields.get('path')}"
    if kind == "channel":
        return f"{fields.get('dataset')}:{fields.get('index')}"
    return str(fields.get("id"))


def _check_term(it, fname, value, kinds, ontologies, rrids):
    if kinds == ("RRID",):
        c = rrids.check(value, ontologies)
        results = [("RRID", c)]
    else:
        results = [(k, ontologies.check(k, value)) for k in kinds]
    fmt_ok = [(k, c) for k, c in results if c.ok or c.verified]
    good = [(k, c) for k, c in results if c.ok]
    if good:
        k, c = good[0]
        if not c.verified:
            return [Issue(it.sheet, it.row, fname, "unverified_term", c.message, "warning")]
        return []
    if fmt_ok:  # right format, but not in the snapshot / obsolete
        return [Issue(it.sheet, it.row, fname, "unknown_term", fmt_ok[0][1].message)]
    hint = ""
    if "HGNC" in kinds and (hid := ontologies.gene_symbol(value)):
        hint = f" (for the gene {value}, use {hid})"
    return [Issue(it.sheet, it.row, fname, "invalid_term", results[0][1].message + hint)]


def _measure(base: Path, rel: str):
    p = Path(rel)
    p = p if p.is_absolute() else (base / p)
    p = Path(os.path.abspath(p))
    if not p.exists():
        return p.as_uri(), None, None, f"file not found: {p}"
    size, digest = measure_path(p)
    return p.as_uri(), size, digest, None


def measure_path(path: Path):
    """(size in bytes, SHA-256) of a file, or of a folder's whole tree (see `sha256_tree`)."""
    if path.is_dir():
        files = [f for f in sorted(path.rglob("*")) if f.is_file()]
        return sum(f.stat().st_size for f in files), sha256_tree(path)
    return path.stat().st_size, sha256_file(path)


def sha256_tree(folder: Path):
    """SHA-256 over every file in a folder: relative path (with /), a NUL, and the file's own
    SHA-256, in sorted order. Renaming, adding, removing or changing any file changes it."""
    h = hashlib.sha256()
    for f in sorted(x for x in folder.rglob("*") if x.is_file()):
        h.update(f.relative_to(folder).as_posix().encode())
        h.update(b"\0")
        h.update(sha256_file(f).encode())
    return h.hexdigest()


def uri_to_path(uri: str) -> Path:
    """The local path of a file:// URI (also on Windows, where it starts with a drive letter)."""
    from urllib.parse import urlparse
    from urllib.request import url2pathname
    return Path(url2pathname(urlparse(uri).path))


def sha256_file(path, chunk=1 << 22):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for block in iter(lambda: f.read(chunk), b""):
            h.update(block)
    return h.hexdigest()


def group_by_kind(items):
    out = defaultdict(list)
    for it in items:
        out[it.entity.kind].append(it)
    return out
