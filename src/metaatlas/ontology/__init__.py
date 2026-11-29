"""Ontology terms and reagent identifiers (decision D3).

Two kinds of check:

- **Snapshot checks.** CL, UBERON and HGNC are bundled as pinned snapshots
  (`ontology/data/*.tsv.gz`, built by `scripts/build_ontology_snapshots.py`). A term must exist
  and must not be obsolete. Other snapshots (ChEBI, FBbi, OBI, EFO, PR, UniProt) can be loaded
  from a TSV with `Ontologies.load`.
- **Format checks.** Every identifier kind has a pattern, so a typo such as `UBERON:00012250`
  or `RRID: AB_1234` is caught even where no snapshot is loaded. Such an identifier is reported
  as *unverified*, never silently accepted as verified.

Antibody RRIDs cannot be resolved offline. A resolved-RRID cache (`RRIDCache`, a TSV of
`rrid, name`) is used when present; otherwise RRIDs are format-checked only.
"""
from __future__ import annotations

import csv
import gzip
import io
import json
import re
from dataclasses import dataclass
from functools import cache
from importlib import resources
from pathlib import Path

# Identifier patterns: kind -> (regex, example)
PATTERNS = {
    "CL": (r"CL:\d{7}", "CL:0000235"),
    "UBERON": (r"UBERON:\d{7}", "UBERON:0001225"),
    "HGNC": (r"HGNC:\d{1,6}", "HGNC:1693"),
    "CHEBI": (r"CHEBI:\d{1,7}", "CHEBI:51231"),
    "FBbi": (r"FBbi:\d{8}", "FBbi:00000251"),
    "OBI": (r"OBI:\d{7}", "OBI:0000070"),
    "EFO": (r"EFO:\d{7}", "EFO:0009922"),
    "PR": (r"PR:(\d{9}|[A-Z0-9]{6,10}(-\d+)?)", "PR:000001004"),
    "UniProt": (r"([OPQ][0-9][A-Z0-9]{3}[0-9]|[A-NR-Z][0-9]([A-Z][A-Z0-9]{2}[0-9]){1,2})(-\d+)?", "P34810"),
    "RRID": (r"RRID:(AB|SCR|CVCL|Addgene)_[A-Za-z0-9_]+", "RRID:AB_2314167"),
    "FPbase": (r"FPbase:[A-Za-z0-9]{4,6}", "FPbase:KR5RP"),
}
_COMPILED = {k: re.compile(rf"^{p}$") for k, (p, _) in PATTERNS.items()}


@dataclass(frozen=True)
class Check:
    """Result of checking one identifier."""

    ok: bool          # format valid and (if a snapshot exists) present and not obsolete
    verified: bool    # checked against a snapshot or cache, not only by format
    message: str = ""
    label: str = ""


@dataclass(frozen=True)
class Term:
    id: str
    label: str
    obsolete: bool
    replaced_by: str = ""
    parents: tuple[str, ...] = ()      # is_a
    part_of: tuple[str, ...] = ()


def _read_tsv(text):
    return list(csv.DictReader(io.StringIO(text), delimiter="\t"))


@cache
def _bundled_index():
    return json.loads(resources.files(__package__).joinpath("data/snapshots.json").read_text(encoding="utf-8"))


@cache
def _bundled(kind):
    entry = _bundled_index().get(kind)
    if entry is None:
        return None
    raw = resources.files(__package__).joinpath("data", entry["file"]).read_bytes()
    return _terms(_read_tsv(gzip.decompress(raw).decode("utf-8")))


def _terms(rows):
    out = {}
    for r in rows:
        parents = tuple(p for p in (r.get("parents") or "").split("|") if p)
        part_of = tuple(p for p in (r.get("part_of") or "").split("|") if p)
        out[r["id"]] = Term(r["id"], r.get("label", ""), r.get("obsolete", "0") == "1",
                            r.get("replaced_by", "") or "", parents, part_of)
    return out


class Ontologies:
    """The term snapshots used for validation: the bundled ones plus any loaded."""

    def __init__(self, bundled=True):
        self._extra: dict[str, dict[str, Term]] = {}
        self._use_bundled = bundled

    def load(self, kind, path):
        """Load a snapshot TSV (columns: id, label[, obsolete, replaced_by, parents])."""
        p = Path(path)
        data = gzip.decompress(p.read_bytes()).decode() if p.suffix == ".gz" else p.read_text(encoding="utf-8")
        self._extra[kind] = _terms(_read_tsv(data))
        return self

    def terms(self, kind):
        if kind in self._extra:
            return self._extra[kind]
        return _bundled(kind) if self._use_bundled else None

    def snapshot_info(self):
        """Which snapshots are in use, for provenance and reports."""
        info = {k: dict(v) for k, v in _bundled_index().items()} if self._use_bundled else {}
        for k in self._extra:
            info[k] = {"source": "loaded", "terms": len(self._extra[k])}
        return info

    def check(self, kind, value):
        value = (value or "").strip()
        rx = _COMPILED.get(kind)
        if rx is None:
            raise KeyError(f"unknown identifier kind {kind!r}")
        if not rx.match(value):
            return Check(False, False, f"{value!r} is not a valid {kind} identifier (e.g. {PATTERNS[kind][1]})")
        terms = self.terms(kind)
        if terms is None:
            return Check(True, False, f"{kind} not checked: no snapshot loaded")
        term = terms.get(value)
        if term is None:
            return Check(False, True, f"{value} is not in the {kind} snapshot")
        if term.obsolete:
            hint = f"; replaced by {term.replaced_by}" if term.replaced_by else ""
            return Check(False, True, f"{value} ({term.label}) is obsolete{hint}", term.label)
        return Check(True, True, "", term.label)

    def label(self, kind, value):
        t = (self.terms(kind) or {}).get(value)
        return t.label if t else ""

    def ancestors(self, kind, value, relations=("is_a",)):
        """All ancestors of a term within its own ontology, following `relations` (is_a, part_of)."""
        terms = self.terms(kind) or {}

        def up(t):
            term = terms.get(t)
            if term is None:
                return ()
            return (term.parents if "is_a" in relations else ()) + (term.part_of if "part_of" in relations else ())
        seen, stack = set(), list(up(value))
        while stack:
            t = stack.pop()
            if t not in seen:
                seen.add(t)
                stack.extend(up(t))
        return seen

    def within(self, kind, value, ancestor):
        """Whether `value` is `ancestor` or under it (is_a or part_of): the glomerulus is within the
        kidney, a podocyte within epithelial cell."""
        return value == ancestor or ancestor in self.ancestors(kind, value, ("is_a", "part_of"))

    def gene_symbol(self, symbol):
        """HGNC ID for an approved gene symbol (case-sensitive), or None."""
        terms = self.terms("HGNC") or {}
        approved = {t.label: t.id for t in terms.values() if not t.obsolete}
        return approved.get(symbol)


class RRIDCache:
    """Antibody RRIDs that have been resolved (online, by a curator), stored as a TSV."""

    def __init__(self, path=None):
        self.path = Path(path) if path else None
        self.entries: dict[str, str] = {}
        self.loaded = bool(self.path and self.path.exists())  # no file = RRIDs not checked
        if self.loaded:
            for r in _read_tsv(self.path.read_text(encoding="utf-8")):
                self.entries[r["rrid"]] = r.get("name", "")

    def check(self, rrid, ontologies=None):
        fmt = (ontologies or Ontologies(bundled=False)).check("RRID", rrid)
        if not fmt.ok:
            return fmt
        if not self.loaded:
            return Check(True, False, "RRID not checked: no RRID cache")
        if rrid in self.entries:
            return Check(True, True, "", self.entries[rrid])
        return Check(False, True, f"{rrid} is not in the RRID cache")
