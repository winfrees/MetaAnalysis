"""Extension E2: deconvolution references (E2.10) and deconvolution as a pipeline step (E2.5):
the reference builder and its CLI, the `deconvolution` adapter (validation, the contract, the
built-in nnls, an external command), and dry runs of the shipped RCTD, ENIGMA and
cell2location wrappers."""
import shutil
import subprocess
import sys

import numpy as np
import pandas as pd
import pytest

from metaatlas.cli import main
from metaatlas.deconvolution import DeconvolutionStore
from metaatlas.engine import Engine
from metaatlas.objects import ObjectStore
from metaatlas.pipelines.adapters import StepError, adapter
from metaatlas.pipelines.deconvolve import SCRIPTS, nnls
from metaatlas.pipelines.spec import PipelineSpec
from metaatlas.references import ReferenceError, ReferenceRegistry, ReferenceSpec

pytest.importorskip("h5py")
pytest.importorskip("anndata")

from metaatlas.vv.synth import omics  # noqa: E402
from metaatlas.vv.synth import visium as sv  # noqa: E402


@pytest.fixture(scope="module")
def s3b(atlas, tmp_path_factory):
    folder = tmp_path_factory.mktemp("s3b-ref")
    shutil.copytree(atlas, folder, dirs_exist_ok=True)
    sv.add(folder)
    return folder


@pytest.fixture
def ref_cat(s3b, new_catalog):
    cat = new_catalog(s3b / "rrid_cache.tsv")
    assert cat.import_manifest(s3b / "manifest").ok
    cat.freeze("synthetic-kidney", "r1")
    vs = sorted(d["id"] for d in cat.records("dataset") if d["modality"] == "visium")
    sc = sorted(d["id"] for d in cat.records("dataset") if d["modality"] == "scrnaseq")
    res = ObjectStore.of(cat).ingest(cat, vs + sc)
    assert all(r.status == "written" for r in res), [r.message for r in res if r.status != "written"]
    return cat, vs, sc


def _spec(**kw):
    return ReferenceSpec(name=kw.pop("name", "t-sc"), release="r1", select=kw.pop("select", {"modality": ["scrnaseq"]}),
                         hierarchy={"nodes": omics.HIERARCHY, "mappings": list(omics.MAPPINGS)}, **kw)


def _pipe(cat, name, step, version=1):
    spec = PipelineSpec.model_validate({"metaatlas_pipeline_version": 1, "name": name, "version": version,
                                        "adapter": "deconvolution", "requires": {"modality": ["visium"]},
                                        "steps": [step]})
    cat.register_pipeline(spec)
    return f"{name}@{version}"


def test_reference_build_versions_and_cli(ref_cat, tmp_path, capsys):
    cat, vs, sc = ref_cat
    reg = ReferenceRegistry.of(cat)
    rec = reg.build(cat, _spec())
    assert rec["ref"] == "t-sc@1" and not rec["reused"]
    assert sorted(rec["types"]) == sorted(omics.TYPES) and len(rec["datasets"]) == len(sc)
    assert rec["unresolved_cells"] > 0 and not rec["missing_leaves"]
    sig = reg.signatures("t-sc")
    assert list(sig.columns) == sorted(omics.TYPES) and (sig.to_numpy() >= 0).all()
    assert reg.build(cat, _spec())["reused"]
    t_cells = rec["types"]["T cell"]["cells"]
    rec2 = reg.build(cat, _spec(min_cells=t_cells + 1))
    assert rec2["ref"] == "t-sc@2" and "Immune" in rec2["types"] and "T cell" not in rec2["types"]
    assert rec2["unresolved_cells"] == 0            # the Immune-labelled cells now have a type
    assert rec2["types"]["Immune"]["cells"] == (rec["types"]["T cell"]["cells"] + rec["types"]["Macrophage"]["cells"]
                                                + rec["unresolved_cells"])
    with pytest.raises(ReferenceError):
        reg.build(cat, _spec(name="none", select={"modality": ["xenium"]}))
    with pytest.raises(ReferenceError):
        reg.resolve("t-sc@9")
    # the command line, on a store folder
    if str(cat.url).startswith("sqlite"):
        import yaml
        f = tmp_path / "ref.yaml"
        f.write_text(yaml.safe_dump(_spec().model_dump(mode="json")))
        assert main(["reference", "build", str(cat.store_dir), str(f)]) == 0
        assert "t-sc@1: unchanged" in capsys.readouterr().out
        assert main(["reference", "list", str(cat.store_dir)]) == 0
        assert "t-sc@2" in capsys.readouterr().out
        assert main(["reference", "show", str(cat.store_dir), "t-sc@2"]) == 0
        assert "coarsened T cell -> Immune" in capsys.readouterr().out


def test_adapter_validation_and_contract(ref_cat):
    cat, vs, sc = ref_cat
    a = adapter("deconvolution")
    for bad, msg in (({"method": "magic", "reference": "x@1"}, "method must be"),
                     ({"method": "nnls", "reference": "x"}, "name@version"),
                     ({"method": "rctd", "reference": "x@1"}, "give the command"),
                     ({"method": "nnls", "reference": "x@1", "result": "a/b"}, "result")):
        spec = PipelineSpec.model_validate({"metaatlas_pipeline_version": 1, "name": "v", "version": 1,
                                            "adapter": "deconvolution", "steps": [bad]})
        with pytest.raises(StepError, match=msg):
            a.steps(spec)
    plan = Engine(cat).plan(_pipe(cat, "t-contract", {"method": "nnls", "reference": "x@1"}))
    assert sorted(t.dataset["id"] for t in plan.tasks) == vs
    why = {f.dataset: f.reasons for f in plan.excluded}
    assert any("no Visium output" in r for r in why[sc[0]])


def test_nnls_pipeline_and_external_command(ref_cat, tmp_path):
    cat, vs, sc = ref_cat
    rec = ReferenceRegistry.of(cat).build(cat, _spec())
    eng, st = Engine(cat), DeconvolutionStore.of(cat)
    run = eng.run(eng.plan(_pipe(cat, "t-nnls", {"method": "nnls", "reference": rec["ref"]}), datasets=vs[:2]))
    assert run["summary"]["ok"] == 2 and all(r["stored"] == f"nnls@{rec['ref']}" for r in run["results"])
    p = st.proportions(vs[0], f"nnls@{rec['ref']}").set_index("barcode")
    assert np.allclose(p.sum(1)[p.sum(1) > 0], 1)
    run2 = eng.run(eng.plan("t-nnls@1", datasets=vs[:2]))
    assert all(s["status"] == "cached" for r in run2["results"] for s in r["steps"])
    # an external command: a program that writes equal proportions (any program on the contract)
    prog = tmp_path / "equal.py"
    prog.write_text("import sys, pandas as pd\n"
                    "from pathlib import Path\n"
                    "i, o = Path(sys.argv[1]), Path(sys.argv[2])\n"
                    "b = (i / 'spots' / 'barcodes.tsv').read_text().split()\n"
                    "pd.DataFrame({'barcode': b, 'A': 0.5, 'B': 0.5}).to_csv(o / 'proportions.csv', index=False)\n")
    ref = _pipe(cat, "t-ext", {"method": "enigma", "result": "equal", "reference": rec["ref"],
                               "command": [sys.executable, str(prog), "{input}", "{output}"]})
    run = eng.run(eng.plan(ref, datasets=vs[:1]))
    assert run["summary"]["ok"] == 1, run["results"]
    m = st.meta(vs[0], f"equal@{rec['ref']}")
    assert m["algorithm"] == "enigma" and m["pipeline"] == ref and m["types"] == ["A", "B"]


def test_nnls_solves_an_exact_mixture():
    rng = np.random.default_rng(0)
    sig = pd.DataFrame(rng.gamma(2, 5, (60, 4)), columns=list("abcd"))
    w = rng.dirichlet(np.ones(4), 30) * 10
    counts = w @ sig.to_numpy().T
    got = nnls(counts, sig)
    assert np.allclose(got.to_numpy(), w / w.sum(1, keepdims=True), atol=1e-8)
    assert (nnls(np.zeros((1, 60)), sig).to_numpy() == 0).all()


def _r_ready():
    if shutil.which("Rscript") is None:
        return False
    r = subprocess.run(["Rscript", "-e", "quit(status = !all(sapply(c('Matrix','jsonlite'), requireNamespace)))"],
                       capture_output=True)
    return r.returncode == 0


@pytest.mark.parametrize("wrapper", ["rctd.R", "enigma.R", "run_cell2location.py"])
def test_wrapper_dry_runs(ref_cat, wrapper):
    """The shipped wrappers read the contract's inputs and write a table the store takes (dry_run:
    the methods themselves are not installed here; see docs/deconvolution.md)."""
    if wrapper.endswith(".R") and not _r_ready():
        pytest.skip("Rscript with Matrix and jsonlite is not available")
    cat, vs, sc = ref_cat
    rec = ReferenceRegistry.of(cat).build(cat, _spec())
    run = [sys.executable] if wrapper.endswith(".py") else ["Rscript"]
    method = {"rctd.R": "rctd", "enigma.R": "enigma", "run_cell2location.py": "cell2location"}[wrapper]
    ref = _pipe(cat, f"t-dry-{method}", {"method": method, "reference": rec["ref"], "settings": {"dry_run": True},
                                         "command": [*run, f"{{scripts}}/{wrapper}", "{input}", "{output}",
                                                     "{reference}"]})
    eng = Engine(cat)
    r = eng.run(eng.plan(ref, datasets=vs[:1]))
    assert r["summary"]["ok"] == 1, r["results"]
    p = DeconvolutionStore.of(cat).proportions(vs[0], f"{method}@{rec['ref']}").set_index("barcode")
    assert sorted(p.columns) == sorted(omics.TYPES) and np.allclose(p.to_numpy(), 1 / len(omics.TYPES))
    assert (SCRIPTS / wrapper).exists()


def _fake_trajectory(cat, sc, name="t-traj", seed=0):
    """An analysis run with a two-lineage PT trajectory over the reference's PT cells (pseudotime
    and lineage weights drawn at random): what `states` reads."""
    import json
    from pathlib import Path
    rng = np.random.default_rng(seed)
    objects = ObjectStore.of(cat)
    rows = []
    for d in sc:
        t = objects.read(d)
        for i in np.flatnonzero(t["cell_type"].astype(str).str.startswith("PT").to_numpy()):
            rows.append({"dataset": d, "row": int(i)})
    tp = pd.DataFrame(rows)
    tp["pseudotime"] = rng.random(len(tp)) ** 3           # skewed early: late states are small
    w = rng.random(len(tp))
    tp["lineage"] = np.where(w > 0.5, 1, 2)
    tp["weight_1"], tp["weight_2"] = w, 1 - w
    folder = Path(cat.store_dir) / "analyses" / name / "runs" / "r1"
    folder.mkdir(parents=True)
    tp.to_parquet(folder / "trajectory_pt.parquet", index=False)
    (folder / "trajectory_pt.json").write_text(json.dumps({"lineage_of_end": {"early": 1, "late": 2}}))
    (folder / "run.json").write_text(json.dumps({"analysis": name, "version": 1, "run_id": "r1", "release": "r1",
                                                 "cells": len(tp), "finished": "now"}))
    return tp


def test_reference_states_split_a_type_and_spots_read_them(ref_cat):
    from metaatlas.deconvolution import spot_states
    cat, vs, sc = ref_cat
    reg = ReferenceRegistry.of(cat)
    small = {"min_cells": 1, "min_donors": 1}             # S3b's few donors: keep PT a type
    with pytest.raises(ReferenceError, match="no run"):
        reg.build(cat, _spec(name="t-st", **small, states={"analysis": "none", "trajectory": "pt", "type": "PT"}))
    tp = _fake_trajectory(cat, sc)
    with pytest.raises(ReferenceError, match="not a type"):
        reg.build(cat, _spec(name="t-st", **small, states={"analysis": "t-traj", "trajectory": "pt", "type": "Nope"}))
    with pytest.raises(ReferenceError, match="no trajectory"):
        reg.build(cat, _spec(name="t-st", **small, states={"analysis": "t-traj", "trajectory": "ec", "type": "PT"}))
    plain = reg.build(cat, _spec(name="t-plain", **small))
    rec = reg.build(cat, _spec(name="t-st", **small,
                               states={"analysis": "t-traj", "trajectory": "pt", "type": "PT", "bins": 2,
                                       "branch": 0.5}))
    cols = rec["states"]["columns"]
    assert set(cols) == {"PT pt 1/2", "PT pt 2/2 (early)", "PT pt 2/2 (late)"}
    assert "PT" not in rec["types"] and rec["states"]["outside"] == 0 and rec["missing_leaves"] == plain["missing_leaves"]
    assert sum(v["cells"] for v in cols.values()) == plain["types"]["PT"]["cells"] == len(tp)
    assert cols["PT pt 1/2"]["pseudotime"] < 0.5 < cols["PT pt 2/2 (late)"]["pseudotime"]
    late = tp[(tp["pseudotime"] > 0.5) & (tp["weight_2"] > tp["weight_1"])]
    assert cols["PT pt 2/2 (late)"]["cells"] == len(late)
    # the same content is the same version; weak states merge into the previous bin of their lineage
    assert reg.build(cat, _spec(name="t-st", **small, states={
        "analysis": "t-traj", "trajectory": "pt", "type": "PT", "bins": 2, "branch": 0.5}))["reused"]
    four = {"analysis": "t-traj", "trajectory": "pt", "type": "PT", "bins": 4, "branch": 0.5}
    fine = reg.build(cat, _spec(name="t-st2", **small, states=four))["states"]["columns"]
    floor = min(v["cells"] for v in fine.values()) + 1           # the smallest state is now too small
    assert floor <= min(v["cells"] for v in plain["types"].values())
    big = reg.build(cat, _spec(name="t-st2", min_cells=floor, min_donors=1, states=four))
    assert big["states"]["merges"] and len(big["states"]["columns"]) < len(fine)
    assert sum(v["cells"] for v in big["states"]["columns"].values()) == len(tp)
    # deconvolved: every state maps to PT; the type's share is its states'; pseudotime in range
    eng, st = Engine(cat), DeconvolutionStore.of(cat)
    run = eng.run(eng.plan(_pipe(cat, "t-st-nnls", {"method": "nnls", "reference": rec["ref"]}), datasets=vs[:1]))
    assert run["summary"]["ok"] == 1
    k = f"nnls@{rec['ref']}"
    assert st.meta(vs[0], k)["mapping"] == {c: "PT" for c in cols}
    s = spot_states(st, vs[0], k, rec)
    p = st.proportions(vs[0], k)
    assert np.allclose(s["PT"], p[list(cols)].sum(axis=1))
    shares = s[list(cols)].sum(axis=1)
    assert np.allclose(shares[s["PT"] > 0], 1)
    pt = s["pseudotime"].dropna()
    lo, hi = min(v["pseudotime"] for v in cols.values()), max(v["pseudotime"] for v in cols.values())
    assert len(pt) and pt.between(lo - 1e-9, hi + 1e-9).all()
    with pytest.raises(Exception, match="no states"):
        spot_states(st, vs[0], k, plain)
