import csv
import shutil

import pytest
from sqlalchemy import text
from sqlalchemy.orm import Session

from metaatlas.catalog import CatalogError, FrozenError
from metaatlas.catalog.store import Record, Release


def _copy(atlas, tmp_path):
    man = tmp_path / "manifest"
    shutil.copytree(atlas / "manifest", man)
    return man


def _edit(path, fn):
    with open(path, newline="", encoding="utf-8") as f:
        rows = list(csv.DictReader(f))
    header = list(rows[0])
    fn(rows)
    with open(path, "w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, header, lineterminator="\n")
        w.writeheader()
        w.writerows(rows)


@pytest.mark.req("VV-CAT-01")
def test_import_and_reimport(atlas, new_catalog, tmp_path):
    cat = new_catalog(atlas / "rrid_cache.tsv")
    man = _copy(atlas, tmp_path)
    r = cat.import_manifest(man)
    assert r.ok and r.written, [str(i) for i in r.errors]
    # with the RRID cache every RRID is verified; only ChEBI (no bundled snapshot) is format-only
    assert [(i.column, i.code) for i in r.issues] == [("chebi", "unverified_term")]
    counts = cat.counts()
    assert counts["donor"] == 20 and counts["cohort"] == 4
    again = cat.import_manifest(man)
    assert not again.written and not again.created and not again.updated
    assert "no changes" in again.summary()


def test_dry_run_writes_nothing(atlas, new_catalog, tmp_path):
    cat = new_catalog(atlas / "rrid_cache.tsv")
    r = cat.import_manifest(_copy(atlas, tmp_path), dry_run=True)
    assert r.ok and not r.written and cat.atlases() == []


def test_unverified_rrids_are_warnings(atlas, new_catalog, tmp_path):
    cat = new_catalog()  # no RRID cache
    r = cat.import_manifest(_copy(atlas, tmp_path))
    assert r.ok and r.written
    assert {i.code for i in r.issues} == {"unverified_term"}


@pytest.mark.req("VV-CAT-03")
def test_versioning_and_history(atlas, new_catalog, tmp_path):
    cat = new_catalog(atlas / "rrid_cache.tsv")
    man = _copy(atlas, tmp_path)
    cat.import_manifest(man)
    _edit(man / "donors.csv", lambda rows: rows[0].update(site="SITE-X"))
    r = cat.import_manifest(man)
    assert r.updated == {"donor": 1}
    h = cat.history("donor", "D0001")
    assert [v["version"] for v in h] == [1, 2] and h[1]["data"]["site"] == "SITE-X"
    assert [v["is_current"] for v in h] == [False, True]


@pytest.mark.req("VV-CAT-05")
def test_queries_cohorts_coverage(atlas, new_catalog, tmp_path):
    cat = new_catalog(atlas / "rrid_cache.tsv")
    cat.import_manifest(_copy(atlas, tmp_path))
    ref = cat.cohort_donors("REF")
    assert len(ref) == 8
    low = set(cat.cohort_donors("LOW-EGFR"))
    donors = cat.table("donor")
    assert low == set(donors.loc[donors["cov.egfr"] < 45, "id"])
    ds = cat.datasets("donor.diagnosis == 'AKI' and qc == 'passed'")
    assert len(ds) and set(ds["donor.diagnosis"]) == {"AKI"} and set(ds["qc"]) == {"passed"}
    assert all("AKI" in c for c in ds["cohorts"])
    by_cohort = cat.datasets(cohorts=["CKD"])
    assert set(by_cohort["donor.diagnosis"]) == {"CKD"}
    grid = cat.coverage()
    assert grid.values.sum() == cat.counts()["dataset"]
    with pytest.raises(CatalogError):
        cat.cohort_donors("NOPE")


@pytest.mark.req("VV-CAT-06")
def test_releases_are_immutable(atlas, new_catalog, tmp_path):
    cat = new_catalog(atlas / "rrid_cache.tsv")
    man = _copy(atlas, tmp_path)
    cat.import_manifest(man)
    rel = cat.freeze("synthetic-kidney", "r1")
    assert cat.verify_release("r1")
    with pytest.raises(CatalogError):
        cat.freeze("synthetic-kidney", "r1")
    with Session(cat.engine) as s, pytest.raises(FrozenError):
        s.get(Release, "r1").note = "x"
        s.commit()
    with Session(cat.engine) as s, pytest.raises(FrozenError):
        rec = s.query(Record).first()
        rec.data = {}
        s.commit()
    for stmt in ("UPDATE releases SET note='x'", "DELETE FROM release_members",
                 "UPDATE records SET data='{}'", "DELETE FROM records"):
        with pytest.raises(Exception, match="immutable|never"):
            with cat.engine.begin() as c:
                c.execute(text(stmt))
    _edit(man / "donors.csv", lambda rows: rows[1].update(site="SITE-Y"))
    cat.import_manifest(man)
    cat.freeze("synthetic-kidney", "r2")
    assert cat.release("r1").catalogue_hash == rel.catalogue_hash and cat.verify_release("r1")
    assert cat.table("donor", release="r1").loc[1, "site"] != "SITE-Y"
    d = cat.diff("r1", "r2")
    assert list(zip(d.kind, d.key, d.change, strict=True)) == [("donor", "D0002", "changed")]


@pytest.mark.req("VV-CAT-04")
def test_verify_files(atlas, new_catalog, tmp_path):
    cat = new_catalog(atlas / "rrid_cache.tsv")
    man = _copy(atlas, tmp_path)
    cat.import_manifest(man)
    assert all(c.status == "ok" for c in cat.verify_files())
    f = sorted((man / "data").iterdir())[0]
    data = f.read_bytes()
    f.write_bytes(data[:-1] + bytes([data[-1] ^ 1]))
    bad = [c for c in cat.verify_files() if c.status != "ok"]
    assert [c.status for c in bad] == ["checksum_changed"] and bad[0].key.endswith(f.name)
    f.write_bytes(data + b"x")
    assert [c.status for c in cat.verify_files() if c.status != "ok"] == ["size_changed"]


def test_excel_workbook_manifest(atlas, new_catalog, tmp_path):
    """The same manifest as one .xlsx workbook imports to the same records."""
    import pandas as pd
    man = _copy(atlas, tmp_path)
    book = man / "manifest.xlsx"
    with pd.ExcelWriter(book) as xw:
        for f in sorted(man.glob("*.csv")):
            pd.read_csv(f, dtype=str, keep_default_na=False).to_excel(xw, sheet_name=f.stem, index=False)
    from_csv = new_catalog(atlas / "rrid_cache.tsv")
    from_xlsx = new_catalog(atlas / "rrid_cache.tsv")
    assert from_csv.import_manifest(man).ok
    r = from_xlsx.import_manifest(book)
    assert r.ok, [str(i) for i in r.errors]
    for kind in ("donor", "dataset", "file", "channel", "reagent"):
        a = [{k: v for k, v in x.items() if k != "_version"} for x in from_csv.records(kind)]
        b = [{k: v for k, v in x.items() if k != "_version"} for x in from_xlsx.records(kind)]
        assert a == b, kind
