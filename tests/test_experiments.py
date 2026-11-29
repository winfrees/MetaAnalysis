"""Experiment specs, selection, aggregation, runs, diffs, the scheduler additions and the CLI."""
import json
import math
import shutil

import numpy as np
import pandas as pd
import pytest
import yaml

from metaatlas.catalog import CatalogError
from metaatlas.cli import main
from metaatlas.experiments import Experiments, ExperimentSpec
from metaatlas.experiments.select import cramers_v
from metaatlas.experiments.spec import parse_path, variants
from metaatlas.objects import ObjectStore
from metaatlas.pipelines.spec import PipelineSpec


def base(**kw):
    d = {"name": "t", "release": "r1", "source": {"objects": "ingested"},
         "select": {"cohorts": ["REF", "AKI", "CKD"], "modality": ["3d-cytometry", "multiplex-if"]},
         "design": {"outcomes": [{"composition": {}}, {"feature": {"name": "objects: CD68 mean"}}],
                    "contrasts": [["AKI", "REF"]], "batch": ["site"], "covariates": ["sex", "age_band"]}}
    d.update(kw)
    return d


@pytest.fixture
def atlas_cat(atlas, tmp_path, new_catalog):
    man = tmp_path / "manifest"
    shutil.copytree(atlas / "manifest", man)
    cat = new_catalog(atlas / "rrid_cache.tsv")
    assert cat.import_manifest(man).ok
    cat.freeze("synthetic-kidney", "r1")
    res = ObjectStore.of(cat).ingest(cat)
    assert not [r for r in res if r.status == "failed"]
    cat._manifest = man
    return cat


# ---- specs ----------------------------------------------------------------------------


def test_spec_validation():
    with pytest.raises(ValueError, match="contrast group"):
        ExperimentSpec(**base(design={"outcomes": [{"composition": {}}], "contrasts": [["AKI", "NOPE"]]}))
    with pytest.raises(ValueError, match="sweep varies a pipeline"):
        ExperimentSpec(**base(sweep={"steps[0].x": [1]}))
    with pytest.raises(ValueError):
        ExperimentSpec(**base(design={"outcomes": [{"spatial": {"to": "PT"}}]}))   # needs from
    ok = ExperimentSpec(**base(design={"outcomes": [{"spatial": {"from": "Macrophage", "to": "PT"}}]}))
    assert ok.design.parsed_outcomes()[0][1].from_ == "Macrophage"
    with pytest.raises(ValueError, match="exactly one"):
        ExperimentSpec(**base(source={}))
    with pytest.raises(ValueError):
        parse_path("steps[1]..x")
    assert parse_path("steps[1].settings.min_size") == ["steps", 1, "settings", "min_size"]
    s = ExperimentSpec(**base())
    assert ExperimentSpec(**{**base(), "name": "other", "executor": {"kind": "local"}}).hash() == s.hash()


def test_variants():
    p = PipelineSpec(name="p", version=1, adapter="ibif-napari",
                     steps=[{"step": "segment", "name": "n", "settings": {"min_size": 10}},
                            {"step": "secondary", "name": "c", "from": "n", "kind": "expand", "distance": 1.0}])
    s = ExperimentSpec(**base(source={"pipeline": "p@1"}, sweep={"steps[1].distance": [1.0, 2.0],
                                                               "steps[0].settings.min_size": [10, 20, 30]}))
    vs = variants(s, p)
    assert len(vs) == 6 and len({v[2].hash() for v in vs}) == 6
    assert {(v[1]["steps[1].distance"], v[1]["steps[0].settings.min_size"]) for v in vs} == \
        {(d, m) for d in (1.0, 2.0) for m in (10, 20, 30)}
    assert all(v[2].name.startswith("p--t-") for v in vs)
    assert p.steps[1]["distance"] == 1.0          # the registered pipeline is not changed


def test_cramers_v():
    assert cramers_v(["a", "a", "b", "b"], ["x", "x", "y", "y"]) == pytest.approx(1.0)
    assert cramers_v(["a", "b", "a", "b"], ["x", "x", "y", "y"]) == pytest.approx(0.0)
    assert cramers_v(["a", "a"], ["x", "y"]) == 0.0   # one group: nothing to confound


# ---- plan and run ---------------------------------------------------------------------


@pytest.mark.req("VV-EXP-01", "VV-AGG-01")
def test_plan_and_run(atlas_cat):
    ex = Experiments(atlas_cat)
    plan = ex.plan(ExperimentSpec(**base()))
    assert "donor(s)" in plan.summary()
    design = plan.selection.design
    assert set(design["group"]) == {"REF", "AKI", "CKD"} and {"sex", "age_band", "site"} <= set(design.columns)
    run = ex.run(plan)
    folder = run["folder"]
    comp = pd.read_csv(f"{folder}/base/composition.csv")
    assert np.allclose(comp.groupby("unit")["proportion"].sum(), 1.0)
    assert (comp["count"] >= 0).all() and set(comp["unit"]) == set(design["unit"])
    feats = pd.read_csv(f"{folder}/base/features.csv")
    assert {"n_cells", "mean", "median", "sd", "n_datasets"} <= set(feats.columns)
    dcomp = pd.read_csv(f"{folder}/base/dataset_composition.csv")
    assert dcomp["count"].sum() == comp["count"].sum()
    rec = json.loads(open(f"{folder}/run.json", encoding="utf-8").read())
    assert rec["release"] == "r1" and len(rec["catalogue_hash"]) == 64 and rec["spec_hash"] == plan.spec.hash()


def test_restricted_types_and_units(atlas_cat):
    ex = Experiments(atlas_cat)
    s = ExperimentSpec(**base(design={"unit": "region", "outcomes": [{"composition": {"types": ["Macrophage", "T cell"]}}]}))
    run = ex.run(ex.plan(s))
    comp = pd.read_csv(f"{run['folder']}/base/composition.csv")
    assert set(comp["cell_type"]) == {"Macrophage", "T cell"}
    assert np.allclose(comp.groupby("unit")["proportion"].sum(), 1.0)
    assert comp["unit"].str.contains("-S").all()  # region ids


def test_unknown_release_and_feature(atlas_cat):
    ex = Experiments(atlas_cat)
    with pytest.raises(CatalogError):
        ex.plan(ExperimentSpec(**base(release="nope")))
    s = ExperimentSpec(**base(design={"outcomes": [{"feature": {"name": "objects: NOPE mean"}}]}))
    with pytest.raises(ValueError, match="NOPE"):
        ex.run(ex.plan(s))


def test_stale_object_tables_are_left_out(atlas_cat):
    man = atlas_cat._manifest
    table = sorted((man / "data").glob("*.objects.csv"))[0]
    dataset = table.name.removesuffix(".objects.csv")
    table.write_text(table.read_text(encoding="utf-8") + "\n", encoding="utf-8")
    assert atlas_cat.import_manifest(man).ok
    atlas_cat.freeze("synthetic-kidney", "r2")
    plan = Experiments(atlas_cat).plan(ExperimentSpec(**base(release="r2", select={"cohorts": ["REF", "AKI", "CKD"]})))
    row = plan.selection.datasets.set_index("id").loc[dataset]
    if row["reasons"] and "QC" in row["reasons"]:
        pytest.skip("the changed dataset failed QC anyway")
    assert not row["selected"] and "differ from the release" in row["reasons"]


@pytest.mark.req("VV-AGG-03")
def test_truth_check_fails_on_wrong_attribution(atlas_cat, atlas):
    """The VV-AGG-03 criterion passes on the real aggregation and fails when donors are mixed up."""
    run = Experiments(atlas_cat).run(Experiments(atlas_cat).plan(ExperimentSpec(**base())))
    comp = pd.read_csv(f"{run['folder']}/base/composition.csv")
    truth = pd.read_csv(atlas / "truth" / "donors.csv").set_index("donor")

    def tail(c):
        z = 2.5758293035489
        out = sum(abs(r.proportion - truth.loc[r.unit, r.cell_type]) > z * math.sqrt(
            truth.loc[r.unit, r.cell_type] * (1 - truth.loc[r.unit, r.cell_type]) / r.total) for r in c.itertuples())
        n = len(c)
        return sum(math.comb(n, j) * 0.01 ** j * 0.99 ** (n - j) for j in range(out, n + 1))
    assert tail(comp) >= 0.001
    units = sorted(comp["unit"].unique())
    shuffled = dict(zip(units, units[1:] + units[:1], strict=True))
    assert tail(comp.assign(unit=comp["unit"].map(shuffled))) < 0.001


def test_diff_between_runs(atlas_cat):
    ex = Experiments(atlas_cat)
    a = ex.run(ex.plan(ExperimentSpec(**base())))
    b = ex.run(ex.plan(ExperimentSpec(**base(select={"cohorts": ["REF", "AKI", "CKD"], "modality": ["3d-cytometry"]}))))
    same = ex.diff(ex.folder("t", a["run_id"]), ex.folder("t", a["run_id"]))
    assert all(len(v) == 0 for v in same.values())
    d = ex.diff(ex.folder("t", a["run_id"]), ex.folder("t", b["run_id"]))
    assert len(d["composition"]) > 0
    assert [r["run_id"] for r in ex.runs("t")] == sorted([a["run_id"], b["run_id"]])


# ---- scheduler additions ---------------------------------------------------------------


def test_cancel_retries_and_estimate(tmp_path, new_catalog):
    pytest.importorskip("ibif_napari._classic")
    from metaatlas.engine import Engine
    from metaatlas.vv.checks.pipelines import base_spec, make_manifest
    man = tmp_path / "m3"
    make_manifest(man)
    cat = new_catalog()
    cat.import_manifest(man)
    cat.register_pipeline(base_spec())
    eng = Engine(cat)
    plan = eng.plan("nuclei-cells@1", datasets=["A", "B"])
    run_dir = eng.store / "runs" / plan.run_id
    run_dir.mkdir(parents=True)
    (run_dir / "CANCEL").write_text("now", encoding="utf-8")
    r = eng.run(plan)
    assert r["summary"]["cancelled"] == 2 and r["summary"]["ok"] == 0
    first = eng.run(eng.plan("nuclei-cells@1", datasets=["A"]))
    assert first["summary"]["ok"] == 1
    est = eng.estimate(eng.plan("nuclei-cells@1", datasets=["B", "C"]))
    assert est["steps_to_run"] == 6 and est["steps_without_history"] == 0 and est["seconds"] > 0
    bad = base_spec().model_dump(mode="json")
    bad.update(name="bad")
    bad["steps"][1]["kind"] = "nonsense"
    cat.register_pipeline(bad)
    r = eng.run(eng.plan("bad@1", datasets=["A"]), retries=2, backoff_seconds=0.01)
    assert r["results"][0]["attempts"] == 3 and r["summary"]["failed"] == 1
    pr = eng.run(eng.plan("nuclei-cells@1", datasets=["B", "C"]), priority={"C": 5})
    assert [x["dataset"] for x in pr["results"]] == ["C", "B"]


def test_cli_experiment(atlas_cat, tmp_path, capsys):
    url, folder = atlas_cat.url, str(atlas_cat.store_dir)
    atlas_cat.close()
    spec = tmp_path / "exp.yaml"
    spec.write_text(yaml.safe_dump(base()), encoding="utf-8")

    def cli(*args):
        return main(["experiment", args[0], url, *args[1:], "--store-dir", folder])
    assert cli("plan", str(spec), "--csv", str(tmp_path / "ds.csv")) == 0
    assert (tmp_path / "ds.csv").exists()
    assert cli("run", str(spec)) == 0
    assert cli("run", str(spec)) == 0
    capsys.readouterr()
    assert cli("status") == 0
    out = capsys.readouterr().out
    runs = [ln.split()[1] for ln in out.splitlines() if ln.startswith("t ")]
    assert len(runs) == 2
    assert cli("diff", "t", runs[0], runs[1]) == 0
    assert "0 change(s)" in capsys.readouterr().out
