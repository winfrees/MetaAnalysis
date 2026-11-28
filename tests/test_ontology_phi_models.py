import pytest
from pydantic import ValidationError

from metaatlas.catalog import phi
from metaatlas.catalog.models import Donor, Reagent
from metaatlas.ontology import Ontologies, RRIDCache


@pytest.fixture(scope="module")
def onto():
    return Ontologies()


def test_bundled_terms(onto):
    c = onto.check("UBERON", "UBERON:0001225")
    assert c.ok and c.verified and c.label == "cortex of kidney"
    assert onto.check("CL", "CL:0000235").label == "macrophage"
    assert onto.gene_symbol("CD68") == "HGNC:1693"
    assert "CL:0000113" in onto.ancestors("CL", "CL:0000235")  # mononuclear phagocyte


def test_unknown_obsolete_and_malformed(onto):
    assert not onto.check("UBERON", "UBERON:9999999").ok
    obsolete = next(t for t in onto.terms("CL").values() if t.obsolete)
    c = onto.check("CL", obsolete.id)
    assert not c.ok and "obsolete" in c.message
    c = onto.check("UBERON", "UBERON:12")
    assert not c.ok and not c.verified


def test_format_only_kinds_are_unverified(onto):
    c = onto.check("CHEBI", "CHEBI:51231")
    assert c.ok and not c.verified


def test_loaded_snapshot(tmp_path, onto):
    p = tmp_path / "chebi.tsv"
    p.write_text("id\tlabel\tobsolete\nCHEBI:51231\tDAPI\t0\n", encoding="utf-8")
    o = Ontologies().load("CHEBI", p)
    assert o.check("CHEBI", "CHEBI:51231").verified
    assert not o.check("CHEBI", "CHEBI:1").ok


def test_rrid_cache(tmp_path, onto):
    assert not RRIDCache(tmp_path / "missing.tsv").check("RRID:AB_1").verified
    p = tmp_path / "c.tsv"
    p.write_text("rrid\tname\nRRID:AB_1\tanti-x\n", encoding="utf-8")
    cache = RRIDCache(p)
    assert cache.check("RRID:AB_1").ok and cache.check("RRID:AB_1").verified
    assert not cache.check("RRID:AB_2").ok
    assert not cache.check("AB_1").ok  # missing the RRID: prefix


@pytest.mark.req("VV-SEC-01")
@pytest.mark.parametrize("kind,col", [("donor", "Patient Name"), ("donor", "DOB"),
                                      ("donor", "cov.date_of_birth"), ("specimen", "MRN"),
                                      ("donor", "name"), ("donor", "email")])
def test_identifier_columns(kind, col):
    assert phi.identifier_column(kind, col)


@pytest.mark.parametrize("kind,col", [("reagent", "name"), ("atlas", "name"), ("donor", "site"),
                                      ("donor", "cov.egfr"), ("dataset", "batch.run")])
def test_normal_columns(kind, col):
    assert phi.identifier_column(kind, col) is None


@pytest.mark.req("VV-SEC-01")
@pytest.mark.parametrize("kind,value", [("donor", "j.doe@example.org"), ("donor", "(317) 555-0101"),
                                        ("donor", "123-45-6789"), ("specimen", "2024-03-17"),
                                        ("donor", "3/17/2024")])
def test_identifier_values(kind, value):
    assert phi.identifier_value(kind, value)


def test_dataset_dates_allowed_and_ids_not_flagged():
    assert phi.identifier_value("dataset", "acquired 2024-03-17") is None
    assert phi.identifier_value("donor", "D0001-S1-cortex") is None


def test_donor_model():
    assert Donor(id="D1", age_band="90+").age_band == "90+"
    for bad in ("49-40", "40s", "100+"):
        with pytest.raises(ValidationError):
            Donor(id="D1", age_band=bad)
    with pytest.raises(ValidationError):
        Donor(id="D1", age=92)
    with pytest.raises(ValidationError):
        Donor(id="bad id")


def test_antibody_needs_rrid():
    with pytest.raises(ValidationError, match="RRID"):
        Reagent(id="a", type="antibody", name="anti-x")
    assert Reagent(id="s", type="stain", name="DAPI", chebi="CHEBI:51231")
