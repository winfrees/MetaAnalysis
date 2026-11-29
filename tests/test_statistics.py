"""Statistics: designs, the models against R's results, multiple testing, agreement, spatial,
power, and the analysis of an experiment run."""
import shutil
from importlib import resources
from pathlib import Path

import numpy as np
import pandas as pd
import pytest
import yaml

from metaatlas.cli import main
from metaatlas.experiments import Experiments, ExperimentSpec
from metaatlas.objects import ObjectStore
from metaatlas.stats import composition, features, multiple, simulate
from metaatlas.stats.agreement import agreement
from metaatlas.stats.design import build
from metaatlas.stats.power import analytic_t, power
from metaatlas.stats.spatial import enrichment

F = Path(str(resources.files("metaatlas.vv").joinpath("fixtures", "stats")))


def test_design():
    d = pd.DataFrame({"unit": list("abcdefgh"), "group": ["R"] * 4 + ["A"] * 4,
                      "egfr": [90, 80, -5.5, 70, 40, 30, 50, 20], "band": ["40-49", "50-59"] * 4,
                      "site": ["x", "y", "y", None, "x", "y", "x", "x"]})
    x = build(d, ["R", "A"], covariates=["egfr", "band"], batch=["site"], reference="R")
    assert list(x.X.columns) == ["Intercept", "group[A]", "egfr", "band[50-59]", "site[y]"]
    assert x.dropped == {"d": "missing site"} and x.units == ["a", "b", "c", "e", "f", "g", "h"]
    assert list(x.contrast("A", "R")) == [0, 1, 0, 0, 0]
    conf = d.assign(site=["x"] * 4 + ["y"] * 4)
    y = build(conf, ["R", "A"], batch=["site"], reference="R")
    assert "site[y]" not in y.X.columns and any("confounded" in n for n in y.notes)


@pytest.mark.req("VV-STAT-07")
def test_models_agree_with_r():
    units = pd.read_csv(F / "propeller_units.csv")
    d = build(units, ["REF", "AKI"], batch=["site"], reference="REF")
    r = composition.propeller(pd.read_csv(F / "propeller_counts.csv", index_col=0), d, "AKI", "REF", moderate=True)
    R = pd.read_csv(F / "propeller_r.csv")
    assert np.allclose(r.estimate, R.estimate, rtol=1e-10) and np.allclose(r.p, R.p, rtol=1e-8)
    m = pd.read_csv(F / "lmer_input.csv")
    d2 = build(pd.read_csv(F / "lmer_units.csv"), ["REF", "AKI"], batch=["site"], reference="REF")
    x = features.mixed(m[["dataset", "donor", "mean"]], d2, "AKI", "REF")
    L = pd.read_csv(F / "lmer_r.csv").set_index("term")
    assert x["estimate"] == pytest.approx(L.loc["groupAKI", "estimate"], rel=1e-5)
    assert x["se"] == pytest.approx(L.loc["groupAKI", "se"], rel=1e-3)
    dm = pd.read_csv(F / "dirmult_counts.csv", index_col=0)
    B, _, info = composition.dm_fit(dm.to_numpy(), np.ones((len(dm), 1)))
    assert np.allclose(np.exp(B[0]), pd.read_csv(F / "dirmult_r.csv").alpha, rtol=1e-4)


def test_multiple_testing_matches_statsmodels():
    from statsmodels.stats.multitest import multipletests
    p = np.random.default_rng(1).uniform(0, 0.2, 30)
    assert np.allclose(multiple.bh(p), multipletests(p, method="fdr_bh")[1])
    assert np.allclose(multiple.holm(p), multipletests(p, method="holm")[1])
    assert np.isnan(multiple.bh([0.01, np.nan])[1])


def test_dm_estimates_proportion_ratios():
    rng = np.random.default_rng(2)
    s = simulate.composition_logit(rng, 20, 0.6)
    r = composition.dirichlet_multinomial(s.counts, build(s.design, ["REF", "AKI"], reference="REF"), "AKI", "REF")
    row = r.set_index("cell_type").loc["Macrophage"]
    assert row["p"] < 0.01 and row["estimate"] == pytest.approx(np.log(row["proportion_ratio"]), abs=0.08)


def test_feature_model_choice_and_singular_warning():
    rng = np.random.default_rng(3)
    s = simulate.features(rng, 8, 0.0, donor_sd=0.0, datasets=(2, 3))
    assert features.choose(s.dataset_values) == "mixed"
    one = simulate.features(rng, 8, 0.0, datasets=(1, 1))
    assert features.choose(one.dataset_values) == "donor-mean"
    r = features.mixed(s.dataset_values, build(s.design, ["REF", "AKI"], reference="REF"), "AKI", "REF")
    assert "singular" in r["warnings"]


def test_agreement_flags():
    rows = pd.DataFrame([("A", "propeller", 0.5, 0.01, None), ("A", "dirichlet-multinomial", 0.4, 0.01, None),
                         ("B", "propeller", 0.5, 0.01, None), ("B", "dirichlet-multinomial", 0.1, 0.6, None)],
                        columns=["cell_type", "model", "estimate", "q", "credible"]).assign(outcome=0, contrast="x", kind="composition")
    a = agreement(rows).set_index("cell_type")
    assert not a.loc["A", "flagged"] and a.loc["B", "flagged"] and a.loc["B", "disagree_significance"]


def test_spatial_enrichment():
    rng = np.random.default_rng(4)
    pts, lab = simulate.spatial_null(rng, 800)
    z0 = enrichment(pts, lab, "Macrophage", "PT", 30, 100, rng)["z"]
    assert abs(z0) < 3.5
    # macrophages next to PT cells: strongly enriched
    pt = rng.uniform(0, 500, (200, 2))
    mac = pt[:60] + rng.normal(0, 3, (60, 2))
    other = rng.uniform(0, 500, (300, 2))
    pts2 = np.vstack([pt, mac, other])
    lab2 = np.array(["PT"] * 200 + ["Macrophage"] * 60 + ["Fibroblast"] * 300, dtype=object)
    assert enrichment(pts2, lab2, "Macrophage", "PT", 20, 100, rng)["z"] > 5


def test_power():
    t = power("feature", [10], effect=0.2, donor_sd=0.15, reps=200)
    assert abs(t.loc[0, "power"] - analytic_t(10, 0.2, 0.15)) < 0.12
    assert analytic_t(30, 0.2, 0.15) > analytic_t(10, 0.2, 0.15)


@pytest.fixture
def atlas_cat(atlas, tmp_path, new_catalog):
    man = tmp_path / "manifest"
    shutil.copytree(atlas / "manifest", man)
    cat = new_catalog(atlas / "rrid_cache.tsv")
    cat.import_manifest(man)
    cat.freeze("synthetic-kidney", "r1")
    ObjectStore.of(cat).ingest(cat)
    return cat


def _spec(models=("propeller", "dirichlet-multinomial")):
    return {"name": "stats", "release": "r1", "source": {"objects": "ingested"},
            "select": {"cohorts": ["REF", "AKI", "CKD"], "modality": ["3d-cytometry", "multiplex-if"]},
            "design": {"outcomes": [{"composition": {}}, {"feature": {"name": "objects: CD68 mean", "types": ["Macrophage"]}},
                                    {"spatial": {"from": "Macrophage", "to": "PT", "radius_um": 40, "permutations": 30}}],
                       "contrasts": [["AKI", "REF"]], "batch": ["site"],
                       "models": {"composition": list(models)}}}


@pytest.mark.req("VV-STAT-09")
def test_experiment_analysis(atlas_cat):
    ex = Experiments(atlas_cat)
    run = ex.run(ex.plan(ExperimentSpec(**_spec())))
    assert run["statistics"]["tests"] > 0
    stats = Path(run["folder"]) / "stats"
    r = pd.read_csv(stats / "results.csv")
    assert set(r["kind"]) == {"composition", "feature", "spatial"}
    assert set(r.loc[r.kind == "composition", "model"]) == {"propeller", "dirichlet-multinomial"}
    assert r.loc[r.kind == "composition", "q"].notna().all()
    assert (stats / "report.html").exists() and (stats / "agreement.csv").exists()
    infl = pd.read_csv(stats / "influence.csv")
    assert len(infl) == r[(r.kind == "composition") & (r.model == "propeller")].shape[0] * int(r["n_units"].iloc[0])


def test_bayesian_in_an_experiment(atlas_cat):
    pytest.importorskip("numpyro")
    spec = _spec(("propeller", "bayesian"))
    spec["design"]["outcomes"] = spec["design"]["outcomes"][:1]
    spec["design"]["models"]["bayesian"] = {"warmup": 100, "samples": 200, "chains": 1}
    run = Experiments(atlas_cat).run(Experiments(atlas_cat).plan(ExperimentSpec(**spec)))
    r = pd.read_csv(Path(run["folder"]) / "stats" / "results.csv")
    b = r[r.model == "bayesian"]
    assert b["inclusion_probability"].notna().sum() == len(b) - 1   # all but the reference type
    assert b["reference"].sum() == 1


def test_cli_analyse_and_power(atlas_cat, tmp_path, capsys):
    url, folder = atlas_cat.url, str(atlas_cat.store_dir)
    atlas_cat.close()
    spec = tmp_path / "e.yaml"
    spec.write_text(yaml.safe_dump(_spec()), encoding="utf-8")
    assert main(["experiment", "run", url, str(spec), "--store-dir", folder]) == 0
    assert main(["experiment", "analyse", url, "stats", "--models", "propeller", "--store-dir", folder]) == 0
    assert main(["power", "feature", "--n", "8", "15", "--effect", "0.2", "--sd", "0.15", "--reps", "50"]) == 0
    out = capsys.readouterr().out
    assert "report in" in out and "n_per_group" in out
