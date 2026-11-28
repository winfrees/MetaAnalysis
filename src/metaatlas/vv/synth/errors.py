"""Manifests with planted errors (VV-CAT-02, VV-CAT-07, VV-SEC-01).

Each variant copies the valid synthetic manifest and plants exactly one problem. Its expected
issue (sheet, row, column, code) is known, so a check can require that validation reports
that issue and no other error: the planted error is found and nothing valid is rejected.
"""
from __future__ import annotations

import csv
import shutil
from dataclasses import dataclass
from pathlib import Path

from ...ontology import Ontologies


@dataclass(frozen=True)
class Planted:
    name: str
    sheet: str
    row: int | None
    column: str | None
    code: str
    area: str  # "integrity" | "ontology" | "identifier"
    description: str


def _read(path):
    with open(path, newline="", encoding="utf-8") as f:
        rows = list(csv.reader(f))
    return rows[0], rows[1:]


def _write(path, header, rows):
    with open(path, "w", newline="", encoding="utf-8") as f:
        w = csv.writer(f, lineterminator="\n")
        w.writerow(header)
        w.writerows(rows)


def _set(man, sheet, row, column, value):
    """Set one cell (row = spreadsheet row, header = 1); adds the column if needed."""
    header, rows = _read(man / f"{sheet}.csv")
    if column not in header:
        header.append(column)
        for r in rows:
            r.append("")
    rows[row - 2][header.index(column)] = value
    _write(man / f"{sheet}.csv", header, rows)


def _cell(man, sheet, row, column):
    header, rows = _read(man / f"{sheet}.csv")
    return rows[row - 2][header.index(column)]


def _first_obsolete(kind):
    terms = Ontologies().terms(kind)
    return next(t.id for t in sorted(terms.values(), key=lambda t: t.id) if t.obsolete)


def variants(valid_manifest: Path):
    """(Planted, function that plants it into a copy of the manifest)."""
    obsolete_uberon = _first_obsolete("UBERON")

    def dup_donor(m):
        header, rows = _read(m / "donors.csv")
        dup = list(rows[3])
        dup[header.index("id")] = rows[0][header.index("id")]
        rows.insert(4, dup)  # becomes spreadsheet row 6
        _write(m / "donors.csv", header, rows)

    def flip_file(m):
        p = m / _cell(m, "files", 3, "path")
        data = bytearray(p.read_bytes())
        real = __import__("hashlib").sha256(bytes(data)).hexdigest()
        _set(m, "files", 3, "sha256", real)
        data[0] ^= 0xFF
        p.write_bytes(bytes(data))

    def wrong_region(m):
        # dataset row 2 names a region of another specimen
        regs = _read(m / "regions.csv")[1]
        ds_spec = _cell(m, "datasets", 2, "specimen")
        other = next(r[0] for r in regs if r[1] != ds_spec)
        _set(m, "datasets", 2, "region", other)

    def remove_antibody_rrid(m):
        header, rows = _read(m / "reagents.csv")
        row = next(i for i, r in enumerate(rows) if r[header.index("type")] == "antibody") + 2
        _set(m, "reagents", row, "rrid", "")
        return row

    plan = [
        (Planted("unknown-donor", "specimens", 3, "donor", "unknown_reference", "integrity",
                 "a specimen names a donor that does not exist"),
         lambda m: _set(m, "specimens", 3, "donor", "D9999")),
        (Planted("duplicate-donor", "donors", 6, "id", "duplicate_id", "integrity",
                 "the same donor ID twice"), dup_donor),
        (Planted("negative-voxel", "datasets", 4, "voxel_z_um", "greater_than", "integrity",
                 "a voxel size of -1 µm"), lambda m: _set(m, "datasets", 4, "voxel_z_um", "-1")),
        (Planted("unknown-modality", "datasets", 5, "modality", "literal_error", "integrity",
                 "a modality that does not exist"), lambda m: _set(m, "datasets", 5, "modality", "rna-seq")),
        (Planted("unknown-column", "donors", 2, "colour", "unknown_column", "integrity",
                 "a column the schema does not have"), lambda m: _set(m, "donors", 2, "colour", "blue")),
        (Planted("checksum-mismatch", "files", 3, "sha256", "checksum_mismatch", "integrity",
                 "a file whose content no longer matches the manifest's checksum"), flip_file),
        (Planted("missing-file", "files", 4, "path", "file_not_found", "integrity",
                 "a file that does not exist"), lambda m: _set(m, "files", 4, "path", "data/missing.bin")),
        (Planted("inconsistent-region", "datasets", 2, "region", "inconsistent_reference", "integrity",
                 "a dataset's region belongs to another specimen"), wrong_region),
        (Planted("bad-query", "cohorts", 2, "query", "invalid_query", "integrity",
                 "a cohort query that does not parse"), lambda m: _set(m, "cohorts", 2, "query", "age_band ==")),
        (Planted("unknown-uberon", "regions", 3, "uberon", "unknown_term", "ontology",
                 "a well-formed UBERON ID that does not exist"),
         lambda m: _set(m, "regions", 3, "uberon", "UBERON:9999999")),
        (Planted("malformed-uberon", "regions", 4, "uberon", "invalid_term", "ontology",
                 "a malformed UBERON ID"), lambda m: _set(m, "regions", 4, "uberon", "UBERON:12")),
        (Planted("obsolete-uberon", "regions", 5, "uberon", "unknown_term", "ontology",
                 f"an obsolete UBERON term ({obsolete_uberon})"),
         lambda m: _set(m, "regions", 5, "uberon", obsolete_uberon)),
        (Planted("gene-symbol-not-id", "channels", 3, "target_hgnc", "invalid_term", "ontology",
                 "a gene symbol where an HGNC ID is needed"),
         lambda m: _set(m, "channels", 3, "target_hgnc", "CD68")),
        (Planted("unknown-rrid", "reagents", 3, "rrid", "unknown_term", "ontology",
                 "an antibody RRID that is not in the resolved-RRID cache"),
         lambda m: _set(m, "reagents", 3, "rrid", "RRID:AB_99999999")),
        (Planted("malformed-chebi", "reagents", 2, "chebi", "invalid_term", "ontology",
                 "a malformed ChEBI ID"), lambda m: _set(m, "reagents", 2, "chebi", "CHEBI-51231")),
        (Planted("antibody-without-rrid", "reagents", 3, None, "value_error", "ontology",
                 "an antibody with no RRID"), remove_antibody_rrid),
        (Planted("name-column", "donors", None, "patient_name", "possible_identifier", "identifier",
                 "a column of patient names"), lambda m: _set(m, "donors", 2, "patient_name", "")),
        (Planted("dob-column", "donors", None, "cov.date_of_birth", "possible_identifier", "identifier",
                 "a date-of-birth covariate column"), lambda m: _set(m, "donors", 2, "cov.date_of_birth", "")),
        (Planted("email-value", "donors", 4, "diagnosis", "possible_identifier", "identifier",
                 "an e-mail address in a value"),
         lambda m: _set(m, "donors", 4, "diagnosis", "AKI, contact j.doe@example.org")),
        (Planted("phone-value", "donors", 5, "site", "possible_identifier", "identifier",
                 "a phone number in a value"), lambda m: _set(m, "donors", 5, "site", "317-555-0101")),
        (Planted("ssn-value", "donors", 7, "cov.egfr", "possible_identifier", "identifier",
                 "a social security number"), lambda m: _set(m, "donors", 7, "cov.egfr", "123-45-6789")),
        (Planted("full-date", "specimens", 2, "notes", "possible_identifier", "identifier",
                 "an exact collection date"), lambda m: _set(m, "specimens", 2, "notes", "collected 2024-03-17")),
        (Planted("age-over-89", "donors", 3, "age", "possible_identifier", "identifier",
                 "an age over 89"), lambda m: _set(m, "donors", 3, "age", "92")),
    ]
    return plan


def plant(valid_manifest: Path, out_root: Path):
    """Write every variant to out_root/<name>/ (a full copy of the manifest)."""
    out = []
    for planted, fn in variants(valid_manifest):
        target = out_root / planted.name
        if target.exists():
            shutil.rmtree(target)
        shutil.copytree(valid_manifest, target)
        fn(target)
        out.append((planted, target))
    return out
