"""Pseudobulk models for counts (E1.6): agreement with limma / edgeR fixtures, missing genes,
infinite fold changes, the table-level fit, and expression outcomes in experiments."""
import shutil
from importlib import resources
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

from metaatlas.experiments.run import Experiments
from metaatlas.experiments.spec import ExperimentSpec
from metaatlas.objects import ObjectStore
from metaatlas.stats import pseudobulk as pbm
from metaatlas.stats import simulate
from metaatlas.stats.design import build

FIX = Path(str(resources.files("metaatlas.vv") / "fixtures" / "stats" / "pseudobulk"))


def _case(case):
    Y = pd.read_csv(FIX / f"{case}_counts.csv", index_col=0)
    lib = pd.read_csv(FIX / f"{case}_lib.csv")["lib"].to_numpy()
    X = pd.read_csv(FIX / f"{case}_design.csv").to_numpy(float)
    c = pd.read_csv(FIX / f"{case}_contrast.csv")["c"].to_numpy()
    units = pd.read_csv(FIX / f"{case}_units.csv").set_index("unit")
    return Y, lib, X, c, units, pd.read_csv(FIX / f"{case}_r.csv")


@pytest.mark.parametrize("case", ["two_group", "three_group", "sparse"])
def test_agrees_with_limma_and_edger(case):
    Y, lib, X, c, units, R = _case(case)
    nf = pbm.tmm(Y.to_numpy(float), lib)
    assert np.allclose(nf, pd.read_csv(FIX / f"{case}_tmm_r.csv")["norm_factor"], rtol=1e-10)
    L = lib * nf
    v = pbm.voom_limma(Y.to_numpy(float), L, X, c)
    assert np.allclose(v["estimate"] / np.log(2), R.voom_log2fc, rtol=1e-6)
    assert np.allclose(v["p"], R.voom_p, rtol=1e-6)
    q = pbm.nb_ql(Y.to_numpy(float), L, X, c, dispersion=float(R.dispersion[0]))
    assert np.allclose(q["p"], R.nbql_p, rtol=1e-4)
    assert q["poisson_bound"] == int(R.below_poisson_bound.sum())
    own = pbm.nb_ql(Y.to_numpy(float), L, X, c)
    assert abs(own["dispersion"] / R.dispersion[0] - 1) < 1e-3


def test_missing_gene_is_fitted_on_its_units():
    """With a fixed dispersion, a gene's NB fit uses only the units that measure it."""
    s = simulate.pseudobulk(np.random.default_rng(2), 6, genes=60)
    d = build(s.design, ["REF", "AKI"], reference="REF")
    Y = s.counts[d.units].to_numpy(float, copy=True)
    X, c = d.X.to_numpy(float), d.contrast("AKI", "REF")
    Ymiss = Y.copy()
    Ymiss[0, [0, 7]] = np.nan                     # gene 0 not measured in two units
    full = pbm.nb_ql(Ymiss, s.lib, X, c, dispersion=0.1)
    keep = np.ones(X.shape[0], bool)
    keep[[0, 7]] = False
    sub = pbm.nb_ql(Y[:1, keep], s.lib[keep], X[keep], c, dispersion=0.1)
    assert full["estimate"][0] == pytest.approx(sub["estimate"][0], abs=1e-8)
    assert full["s2"][0] == pytest.approx(sub["s2"][0], rel=1e-8)
    assert full["df"][0] < full["df"][1]          # fewer residual df than a fully measured gene
    v = pbm.voom_limma(Ymiss, s.lib, X, c)
    assert np.isfinite(v["p"][0]) and np.isfinite(v["p"][1:]).all()


def test_infinite_fold_change_is_flagged():
    s = simulate.pseudobulk(np.random.default_rng(3), 5, genes=80, base_mean=4)
    d = build(s.design, ["REF", "AKI"], reference="REF")
    Y = s.counts[d.units].to_numpy(float, copy=True)
    ref = (d.groups.to_numpy() == "REF")
    Y[0, ref] = 0
    sides = np.where(ref, -1, 1)
    q = pbm.nb_ql(Y, s.lib, d.X.to_numpy(float), d.contrast("AKI", "REF"), sides=sides)
    assert q["infinite"][0] and np.isposinf(q["estimate"][0]) and q["p"][0] < 0.05
    assert not q["infinite"][1:].any()


def _pb_table(s, cell_type="PT", genes_missing=()):
    rows = []
    for u in s.counts.columns:
        lib = s.counts[u].sum()
        for g in s.counts.index:
            val = np.nan if (u, g) in genes_missing else s.counts.loc[g, u]
            rows.append({"unit": u, "cell_type": cell_type, "gene": g, "counts": val, "n_cells": 50,
                         "library_size": lib, "datasets": 1})
    return pd.DataFrame(rows)


@pytest.mark.parametrize("method", ["voom", "nb-ql"])
def test_fit_table(method):
    s = simulate.pseudobulk(np.random.default_rng(4), 6, genes=150, n_de=10, effect=1.5)
    d = build(s.design, ["REF", "AKI"], reference="REF")
    u0 = s.design["unit"].iloc[0]
    pb = _pb_table(s, genes_missing={(u0, "g0149")})
    pb.loc[pb["unit"] == s.design["unit"].iloc[1], "n_cells"] = 3          # too few cells: left out
    r = pbm.fit(pb, d, "AKI", "REF", method=method)
    assert set(r["model"]) == {f"pseudobulk-{method}"}
    tested = r[r["p"].notna()]
    assert (tested["n_units"] == len(d.units) - 1).all()
    assert r["warnings"].str.contains("fewer than 10 PT cells").all()
    miss = r.set_index("feature").loc["g0149"]
    if pd.notna(miss["p"]):
        assert miss["n_measured"] == len(d.units) - 2
        assert "not measured in 1 unit" in miss["warnings"]
    de = tested[tested["feature"].isin([f"g{i:04d}" for i in range(10)])]
    assert (de["estimate"] > 0).mean() >= 0.9 and (de["p"] < 0.05).mean() >= 0.8
    only = pbm.fit(pb, d, "AKI", "REF", method=method, genes=["g0001", "NOPE"])
    assert list(only["feature"]) == ["g0001", "NOPE"]
    assert "not measured in any unit" in only.set_index("feature").loc["NOPE", "warnings"]
    with pytest.raises(ValueError):
        pbm.fit(pb, d, "AKI", "REF", method="deseq")


def test_shared_library_with_mixed_panels():
    s = simulate.pseudobulk(np.random.default_rng(5), 4, genes=40)
    u0 = s.design["unit"].iloc[0]
    pb = _pb_table(s, genes_missing={(u0, g) for g in ("g0038", "g0039")})
    lib, shared = pbm.shared_library(pb)
    assert shared
    assert lib[(u0, "PT")] == s.counts.loc[[f"g{i:04d}" for i in range(38)], u0].sum()


def test_tmm_removes_composition_bias():
    """A large increase in a few highly expressed genes must not push the null genes down."""
    rng = np.random.default_rng(6)
    s = simulate.pseudobulk(rng, 8, genes=300, n_de=0, donor_sd=0.1)
    d = build(s.design, ["REF", "AKI"], reference="REF")
    Y = s.counts[d.units].to_numpy(float, copy=True)
    top = np.argsort(-Y.mean(1))[:5]
    aki = d.groups.to_numpy() == "AKI"
    Y[np.ix_(top, aki)] *= 4
    X, c = d.X.to_numpy(float), d.contrast("AKI", "REF")
    null = np.setdiff1d(np.arange(len(Y)), top)
    plain = pbm.voom_limma(Y, Y.sum(0), X, c)["estimate"][null]
    tmm = pbm.voom_limma(Y, Y.sum(0) * pbm.tmm(Y, Y.sum(0)), X, c)["estimate"][null]
    assert np.median(plain) < -0.1 and abs(np.median(tmm)) < 0.03


# ---- experiments -------------------------------------------------------------------------


def test_expression_spec():
    base = {"name": "x", "release": "r1", "source": {"objects": "ingested"}, "select": {"cohorts": ["REF", "AKI"]},
            "design": {"outcomes": [{"expression": {"genes": ["HAVCR1"], "types": ["PT"]}}],
                       "contrasts": [["AKI", "REF"]], "models": {"pseudobulk": "nb-ql"}}}
    s = ExperimentSpec(**base)
    kind, o = s.design.parsed_outcomes()[0]
    assert kind == "expression" and o.normalize == "TMM" and o.min_cells == 10
    with pytest.raises(ValueError):
        ExperimentSpec(**{**base, "design": {**base["design"], "models": {"pseudobulk": "deseq2"}}})
    with pytest.raises(ValueError):
        ExperimentSpec(**{**base, "design": {**base["design"], "outcomes": [{"expression": {"normalize": "rle"}}]}})


@pytest.fixture(scope="module")
def s4_store(atlas, tmp_path_factory):
    pytest.importorskip("h5py")
    from metaatlas.catalog import Catalog
    from metaatlas.vv.synth import xenium as sx
    folder = tmp_path_factory.mktemp("s4pb")
    shutil.copytree(atlas, folder, dirs_exist_ok=True)
    info = sx.add(folder)
    store = folder / "store"
    store.mkdir()
    shutil.copy(folder / "rrid_cache.tsv", store)
    cat = Catalog.open(store)
    assert cat.import_manifest(folder / "manifest").ok
    cat.freeze("synthetic-kidney", "r1")
    xs = [d["id"] for d in cat.records("dataset") if d["modality"] == "xenium"]
    ObjectStore.of(cat).ingest(cat, xs, options={"cell_type": "truth_cell_types.csv"})
    yield folder, cat, info
    cat.close()


@pytest.mark.req("VV-XEN-05")
def test_expression_experiment_finds_planted_effect(s4_store):
    folder, cat, info = s4_store
    spec = {"name": "xen", "release": "r1", "source": {"objects": "ingested"},
            "select": {"cohorts": ["REF", "AKI"], "modality": ["xenium"]},
            "design": {"outcomes": [{"expression": {"genes": ["HAVCR1", "LRP2", "UMOD"], "types": ["PT", "Podocyte"]}}],
                       "contrasts": [["AKI", "REF"]]}}
    ex = Experiments(cat)
    run = ex.run(ex.plan(ExperimentSpec(**spec)))
    out = Path(run["folder"])
    assert (out / "base" / "pseudobulk.csv").exists()
    cov = pd.read_csv(out / "base" / "expression_coverage.csv")
    assert set(cov["gene"]) == {"HAVCR1", "LRP2", "UMOD"} and cov["measured"].all()   # markers are on both panels
    r = pd.read_csv(out / "stats" / "results.csv")
    assert set(r["cell_type"]) == {"PT", "Podocyte"} and len(r) == 6
    hit = r[(r.cell_type == "PT") & (r.feature == "HAVCR1")].iloc[0]
    assert hit["q"] < 0.05 and hit["ci_low"] < np.log(3) < hit["ci_high"]
    assert (r[(r.feature != "HAVCR1")]["q"].fillna(1) > 0.05).all()       # NaN: too few counts, untested
    assert "pseudobulk" in (out / "stats" / "report.md").read_text(encoding="utf-8")


@pytest.fixture
def atlas_cat(atlas, tmp_path, new_catalog):
    man = tmp_path / "manifest"
    shutil.copytree(atlas / "manifest", man)
    cat = new_catalog(atlas / "rrid_cache.tsv")
    cat.import_manifest(man)
    cat.freeze("synthetic-kidney", "r1")
    ObjectStore.of(cat).ingest(cat)
    return cat


def test_expression_experiment_without_counts(atlas_cat):
    """Imaging datasets have no counts: the run says so instead of failing."""
    spec = {"name": "nocounts", "release": "r1", "source": {"objects": "ingested"},
            "select": {"cohorts": ["REF", "AKI"], "modality": ["multiplex-if"]},
            "design": {"outcomes": [{"expression": {}}], "contrasts": [["AKI", "REF"]]}}
    ex = Experiments(atlas_cat)
    run = ex.run(ex.plan(ExperimentSpec(**spec)))
    assert any("no counts in the expression store" in n for n in run["variants"]["base"]["expression_notes"])
    assert run["statistics"]["tests"] == 0 and run["statistics"]["warnings"] == 1
