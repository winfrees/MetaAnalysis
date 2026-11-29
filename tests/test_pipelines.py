"""Pipeline specs, the registry, the input contract, images, the engine and its CLI."""
import json
import sys
import textwrap

import numpy as np
import pytest

from metaatlas.catalog import CatalogError, FrozenError
from metaatlas.cli import main
from metaatlas.engine import Engine
from metaatlas.engine.cache import Cache
from metaatlas.io.images import ImageError, read_image, to_tczyx
from metaatlas.pipelines.spec import PipelineSpec, load
from metaatlas.vv.checks import Context
from metaatlas.vv.checks.pipelines import FITTING, base_spec, make_manifest
from metaatlas.vv.synth.atlas import quick_spec

ibif = pytest.importorskip("ibif_napari._classic", reason="needs IBIF napari's processing code")


@pytest.fixture(scope="module")
def manifest(tmp_path_factory):
    folder = tmp_path_factory.mktemp("m3") / "manifest"
    make_manifest(folder)
    return folder


@pytest.fixture
def m3(atlas, tmp_path, manifest, new_catalog):
    cat = new_catalog(atlas / "rrid_cache.tsv")
    assert cat.import_manifest(manifest).ok
    cat.register_pipeline(base_spec())
    return cat


# ---- specs and the registry ------------------------------------------------------------


@pytest.mark.req("VV-PIPE-05")
def test_hash_ignores_labels_and_number_format():
    a = base_spec()
    d = a.model_dump(mode="json")
    d["steps"][1]["distance"] = 2
    b = PipelineSpec(**{**d, "name": "other", "version": 9, "description": "x"})
    assert a.hash() == b.hash()
    d["steps"][1]["distance"] = 2.5
    assert PipelineSpec(**d).hash() != a.hash()


def test_spec_validation():
    with pytest.raises(ValueError, match="adapter"):
        PipelineSpec(name="x", version=1, adapter="nope", steps=[{}])
    with pytest.raises(ValueError):
        PipelineSpec(name="x", version=1, adapter="ibif-napari", steps=[])
    with pytest.raises(ValueError, match="min, max"):
        PipelineSpec(name="x", version=1, adapter="ibif-napari", steps=[{}], requires={"voxel_size_um": {"z": [2, 1]}})


def test_load_yaml_inlines_a_protocol_without_informational_fields(tmp_path):
    (tmp_path / "p.vtea.json").write_text(json.dumps({"vtea_protocol_version": 1, "created": "today",
                                                      "processing": [], "analysis": []}), encoding="utf-8")
    (tmp_path / "spec.yaml").write_text(textwrap.dedent("""
        name: v
        version: 1
        adapter: vtea-core
        steps:
          - protocol: p.vtea.json
        """), encoding="utf-8")
    spec = load(tmp_path / "spec.yaml")
    assert spec.steps[0]["protocol"]["vtea_protocol_version"] == 1
    assert "created" not in spec.steps[0]["protocol"] and spec.steps[0]["protocol_file"] == "p.vtea.json"


def test_registry_is_versioned_and_immutable(m3):
    _, new = m3.register_pipeline(base_spec())
    assert not new
    changed = base_spec().model_dump(mode="json")
    changed["steps"][1]["distance"] = 3.0
    with pytest.raises(CatalogError, match="version 2"):
        m3.register_pipeline(changed)
    m3.register_pipeline({**changed, "version": 2})
    assert m3.pipeline("nuclei-cells").version == 2           # the latest
    assert m3.pipeline("nuclei-cells@1").steps[1]["distance"] == 2.0
    diff = m3.pipeline_diff("nuclei-cells@1", "nuclei-cells@2")
    assert list(diff["path"]) == ["steps[1].distance"]
    from sqlalchemy import text
    with pytest.raises(Exception, match="immutable"), m3.engine.begin() as c:
        c.execute(text("UPDATE pipelines SET note = 'x'"))
    from sqlalchemy.orm import Session

    from metaatlas.catalog.store import PipelineRecord
    with Session(m3.engine) as s, pytest.raises(FrozenError):
        s.get(PipelineRecord, ("nuclei-cells", 1)).note = "x"
        s.commit()


# ---- images --------------------------------------------------------------------------


def test_images(tmp_path):
    a = np.arange(2 * 3 * 4, dtype=np.uint16).reshape(2, 3, 4)
    assert to_tczyx(a, "CYX").shape == (1, 2, 1, 3, 4)
    assert to_tczyx(a, "ZYX").shape == (1, 1, 2, 3, 4)
    np.save(tmp_path / "x.npy", a)
    img, axes = read_image(tmp_path / "x.npy", "CYX")
    assert img.shape == (1, 2, 1, 3, 4) and np.array_equal(img[0, 1, 0], a[1])
    with pytest.raises(ImageError):
        to_tczyx(a, "CCX")
    with pytest.raises(ImageError, match="OME-TIFF"):
        read_image(tmp_path / "x.nd2")


# ---- the engine ----------------------------------------------------------------------


@pytest.mark.req("VV-PIPE-04", "VV-EXEC-01")
def test_plan_run_and_cache(m3):
    eng = Engine(m3)
    plan = eng.plan("nuclei-cells@1")
    assert sorted(t.dataset["id"] for t in plan.tasks) == sorted(FITTING)
    assert len(plan.excluded) == 5
    run = eng.run(plan)
    assert run["summary"]["ok"] == 6 and run["summary"]["failed"] == 0
    again = eng.plan("nuclei-cells@1")
    assert again.to_run() == [] and "18 cached, 0 to run" in again.summary()
    second = eng.run(again)
    assert all(s["status"] == "cached" for r in second["results"] for s in r["steps"])
    objs = eng.objects("nuclei-cells@1").read("A")
    assert len(objs) == 18 and "cells: CD68 mean" in objs.columns
    assert all(eng.cache.verify(k) for k in eng.cache.keys())


def test_selection_by_query(m3):
    eng = Engine(m3)
    plan = eng.plan("nuclei-cells@1", where="id in ['A', 'B', 'F-qc']")
    assert sorted(t.dataset["id"] for t in plan.tasks) == ["A", "B"]
    assert [f.dataset for f in plan.excluded] == ["F-qc"]


def test_a_failing_step_fails_its_dataset_only(m3):
    bad = base_spec().model_dump(mode="json")
    bad.update(name="bad", version=1)
    bad["steps"][1]["kind"] = "nonsense"
    m3.register_pipeline(bad)
    eng = Engine(m3)
    run = eng.run(eng.plan("bad@1", datasets=["A", "B"]))
    assert run["summary"]["ok"] == 0 and run["summary"]["failed"] == 2
    assert all("nonsense" in r["error"] for r in run["results"])
    # the segmentation step before it is cached and reused
    assert all(s.cached for t in eng.plan("bad@1", datasets=["A", "B"]).tasks for s in t.steps[:1])
    assert not list((eng.cache.root / ".tmp").glob("*"))


def test_labels_file_and_external_command(m3, manifest, tmp_path):
    """An existing segmentation (role labels) and an external program on the file contract."""
    script = tmp_path / "count.py"
    script.write_text(textwrap.dedent("""
        import json, sys, numpy as np, pandas as pd
        from scipy import ndimage as ndi
        src, out = sys.argv[1], sys.argv[2]
        image = np.load(f"{src}/image.npy")                 # T, C, Z, Y, X
        meta = json.load(open(f"{src}/dataset.json"))
        c = meta["roles"]["nuclei"]
        lab, n = ndi.label(image[0, c] > image[0, c].mean() * 2)
        ids = np.arange(1, n + 1)
        com = np.array(ndi.center_of_mass(np.ones_like(lab), lab, ids))
        pd.DataFrame({"id": ids, "z": com[:, 0], "y": com[:, 1], "x": com[:, 2]}).to_csv(f"{out}/objects.csv", index=False)
        """), encoding="utf-8")
    spec = {"name": "external", "version": 1, "adapter": "external-command",
            "requires": {"channels": {"nuclei": "DAPI"}, "modality": ["3d-cytometry"]},
            "steps": [{"command": [sys.executable, str(script), "{input}", "{output}"], "output_format": "table",
                       "objects": "nuclei", "ndim": 3,
                       "columns": {"id": {"role": "object_id"}, "z": {"role": "centroid", "axis": "z", "unit": "px"},
                                   "y": {"role": "centroid", "axis": "y", "unit": "px"},
                                   "x": {"role": "centroid", "axis": "x", "unit": "px"}}}]}
    m3.register_pipeline(spec)
    eng = Engine(m3)
    run = eng.run(eng.plan("external@1", datasets=["A"]))
    assert run["summary"]["ok"] == 1, run["results"]
    o = eng.objects("external@1").read("A")
    assert len(o) == 9 and o["centroid_x_um"].between(0, 48 * 0.5).all()


def test_slurm_script():
    from pathlib import Path

    from metaatlas.engine.executors import SlurmConfig, SlurmExecutor
    s = SlurmExecutor(SlurmConfig(partition="gpu", gpus=1, max_parallel=4, setup=["module load cuda"],
                                  extra=["--qos=short"], python="/env/bin/python")).script(Path("/runs/r1"), 10)
    assert "#SBATCH --array=0-9%4" in s and "#SBATCH --gres=gpu:1" in s and "#SBATCH --partition=gpu" in s
    assert "module load cuda" in s and "-m metaatlas.engine.worker /runs/r1 $SLURM_ARRAY_TASK_ID" in s


@pytest.mark.req("VV-EXEC-05")
def test_reproduce_and_gc(m3):
    from metaatlas.engine.worker import reproduce
    eng = Engine(m3)
    plan = eng.plan("nuclei-cells@1", datasets=["A"])
    eng.run(plan)
    for s in plan.tasks[0].steps:
        assert reproduce(eng.cache.root, s.key)["match"]
    # tamper with an output: verify notices
    key = plan.tasks[0].steps[-1].key
    p = eng.cache.path(key) / "table.parquet"
    p.write_bytes(p.read_bytes() + b"\0")
    assert not eng.cache.verify(key)
    assert Cache(eng.cache.root).gc(set()) == 3


def test_cli_pipeline(m3, manifest, tmp_path, capsys):
    url, folder = m3.url, str(m3.store_dir)
    m3.close()

    def cli(cmd, sub, *rest):  # STORE is the database URL, with the store folder beside it
        return main([cmd, sub, url, *rest, "--store-dir", folder])
    spec = tmp_path / "spec.json"
    d = base_spec().model_dump(mode="json")
    d.update(name="cli", version=1)
    spec.write_text(json.dumps(d), encoding="utf-8")
    assert cli("pipeline", "register", str(spec)) == 0
    assert cli("pipeline", "list") == 0
    assert cli("pipeline", "show", "cli") == 0
    assert cli("pipeline", "check", "cli", "A", "F-qc") == 1     # F-qc does not fit
    assert cli("pipeline", "run", "cli", "A", "--plan-only") == 0
    assert cli("pipeline", "try", "cli", "A") == 0
    assert cli("pipeline", "run", "cli", "--where", "id == 'B'", "--executor", "local", "--workers", "1") == 0
    assert cli("pipeline", "runs") == 0
    assert cli("cache", "verify") == 0
    out = capsys.readouterr().out
    assert "registered cli@1" in out and "3 ran" in out and "QC is failed" in out
    key = [ln for ln in out.splitlines() if ln.startswith("A ") or " A " in ln]
    assert key  # the plan table lists dataset A
    assert cli("pipeline", "show", "nope") == 1


def test_context_needs_a_store_dir(atlas, tmp_path):
    ctx = Context(truth=atlas, work=tmp_path, limits={}, spec=quick_spec())
    cat = ctx.new_catalog("x")
    from metaatlas.catalog import Catalog
    with pytest.raises(ValueError, match="store folder"):
        Engine(Catalog(cat.url))
    ctx.close()
