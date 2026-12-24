"""The `cell-typing` pipeline adapter: with a stand-in for celltype-runner that gives each cell the
type whose own marker is highest (marker tables), or the reference type with the nearest mean profile."""
import json
import shutil
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

import metaatlas.pipelines.typing as T
from metaatlas.engine import Engine
from metaatlas.experiments import Experiments, ExperimentSpec
from metaatlas.expression import ExpressionStore
from metaatlas.integrate import Integrations, IntegrationSpec
from metaatlas.objects import ObjectStore
from metaatlas.pipelines import spec as pspec
from metaatlas.pipelines.adapters import StepError, adapter
from metaatlas.pipelines.spec import PipelineSpec
from metaatlas.references import ReferenceRegistry, ReferenceSpec
from metaatlas.unsupervised.annotations import AnnotationStore, cell_labels
from metaatlas.vv.synth import omics

pytest.importorskip("anndata")
pytest.importorskip("zarr")

STAND_IN = '''
import json, sys
from pathlib import Path
import numpy as np, pandas as pd, scipy.io
a = sys.argv[1:]
opt = dict(zip(a[2::2], a[3::2]))
inp, out = Path(opt["--input"]), Path(opt["--output"])
out.mkdir()
say = json.loads((inp / "job.json").read_text())["settings"].get("say", "")
if say == "fail": sys.exit("something broke")
if (inp / "proteins").exists():
    x = pd.read_csv(inp / "proteins" / "intensities.csv", index_col="cell")
    if "--labelled" in opt:                 # a type's own marker is the one its labelled cells have most of
        m = pd.read_csv(opt["--labelled"]).drop(columns=["cell", "sample"]).groupby("type").mean().drop("unassigned")
        m = m.eq(m.max(axis=1), axis=0).astype(int)
        m.insert(0, "parent", "")
    else:
        m = pd.read_csv(opt["--markers"], index_col="type")
    own = {t: m.columns[1:][m.loc[t].iloc[1:] == 1][0] for t in m.index}
    z = x / x.quantile(0.99)
    s = z[[own[t] for t in m.index]].set_axis(list(m.index), axis=1)
    lab, score = s.idxmax(axis=1), s.max(axis=1)
    lab[score < 0.3] = "unassigned"
    t = pd.DataFrame({"cell": x.index, "label": lab.to_numpy(), "score": score.to_numpy(), "class": "a"})
else:
    ref = Path(opt["--reference"]) / "cells"
    R, X = (scipy.io.mmread(p / "matrix.mtx.gz").toarray().T for p in (ref, inp / "cells"))
    g = {n: i for i, n in enumerate((ref / "genes.tsv").read_text().split())}
    R = R[:, [g[n] for n in (inp / "cells" / "genes.tsv").read_text().split()]]
    typ = pd.read_csv(ref / "obs.csv")["type"].to_numpy()
    f = lambda A: np.log1p(A / A.sum(1, keepdims=True) * 1e4)
    names = sorted(set(typ))
    C = np.array([f(R)[typ == t].mean(0) for t in names])
    d = ((f(X)[:, None] - C[None]) ** 2).sum(2)
    t = pd.DataFrame({"cell": (inp / "cells" / "barcodes.tsv").read_text().split(), "label": [names[i] for i in d.argmin(1)]})
if say == "short": t = t.iloc[1:]
if say == "stranger": t.loc[0, "label"] = "Neuron"
t.iloc[::-1].to_csv(out / "labels.csv", index=False)
(out / "run.json").write_text(json.dumps({"versions": {"stand-in": "1"}}))
'''
MARKERS = """type,parent,LRP2,NPHS1,CD68,CD3E
PT,,1,0,0,0
Podocyte,,0,1,0,0
Macrophage,,0,0,1,0
T cell,,0,0,0,1
"""


@pytest.fixture(scope="module")
def s3(atlas, tmp_path_factory):
    folder = tmp_path_factory.mktemp("s3-typing")
    shutil.copytree(atlas, folder, dirs_exist_ok=True)
    omics.add(folder)
    return folder


@pytest.fixture
def cat(s3, tmp_path, new_catalog):
    folder = s3
    c = new_catalog(folder / "rrid_cache.tsv")
    assert c.import_manifest(folder / "manifest").ok
    c.freeze("synthetic-kidney", "r1")
    (tmp_path / "runner.py").write_text(STAND_IN)
    (tmp_path / "markers.csv").write_text(MARKERS)
    return c


def _pipe(cat, tmp_path, name="typed", version=1, modality=("3d-cytometry", "multiplex-if"), **step):
    d = {"metaatlas_pipeline_version": 1, "name": name, "version": version, "adapter": "cell-typing",
         "requires": {"modality": list(modality)},
         "steps": [{"method": "stand-in", "runner": [sys.executable, str(tmp_path / "runner.py")], **step}]}
    (tmp_path / "p.json").write_text(json.dumps(d))
    s = pspec.load(tmp_path / "p.json")
    cat.register_pipeline(s)
    return s


def _imaging(cat, n=None):
    """Imaging datasets whose panel has every marker of the table."""
    has = {}
    for c in cat.records("channel"):
        has.setdefault(c["dataset"], set()).add(c.get("marker") or c["name"])
    return sorted(d["id"] for d in cat.records("dataset") if d["modality"] in ("3d-cytometry", "multiplex-if")
                  and d["qc"] == "passed" and {"LRP2", "NPHS1", "CD68", "CD3E"} <= has.get(d["id"], set()))[:n]


def _ingest(cat, datasets):
    assert {r.status for r in ObjectStore.of(cat).ingest(cat, datasets)} <= {"written", "unchanged"}
    return datasets


def _run(cat, s, datasets):
    e = Engine(cat)
    return e.run(e.plan(s.ref, datasets))


def test_step_is_checked():
    a = adapter("cell-typing")
    ok = {"method": "tacit", "markers": [{"type": "PT", "parent": "", "LRP2": 1}]}

    def steps(**kw):
        return a.steps(PipelineSpec(name="x", version=1, adapter="cell-typing", steps=[{**ok, **kw}]))
    assert steps() == ["type"]
    for kw, why in (({"reference": "r@1"}, "one of"), ({"markers": None}, "one of"), ({"method": "a b"}, "method"),
                    ({"markers": None, "reference": "r"}, "name@version"), ({"seetings": {}}, "unknown key"),
                    ({"markers": [{"type": "PT", "LRP2": 2}]}, "1 \\(expected\\)"),
                    ({"markers": [{"type": "PT"}, {"type": "PT"}]}, "own name"),
                    ({"markers": None, "labelled": "../x.csv"}, "beside the pipeline"),
                    ({"markers": None, "labelled": "x.csv"}, "SHA-256"),
                    ({"cl": {"TAL": "CL:0000000"}}, "not in the marker table"), ({"cl": {"PT": "PT"}}, "Cell Ontology")):
        with pytest.raises(StepError, match=why):
            steps(**kw)


def test_marker_table_types_cells(cat, tmp_path):
    ds = _ingest(cat, _imaging(cat, 2))
    s = _pipe(cat, tmp_path, markers="markers.csv", cl={"PT": "CL:0002306"})
    assert s.steps[0]["markers"][0] == {"type": "PT", "parent": "", "LRP2": 1, "NPHS1": 0, "CD68": 0, "CD3E": 0}
    r = _run(cat, s, ds)
    assert r["summary"]["ok"] == 2, [x["error"] for x in r["results"]]
    raw, typed = ObjectStore.of(cat), Engine(cat).objects(s.ref)
    a, b = raw.read(ds[0]), typed.read(ds[0])
    # rows, positions and measurements are the ingested ones; only the types are new
    same = [c for c in a.columns if not c.startswith("cell_type") and c != "confidence"]
    pd.testing.assert_frame_equal(a[same], b[same])
    assert set(b["cell_type"]) <= {"PT", "Podocyte", "Macrophage", "T cell", "unassigned"}
    assert set(b["cell_type_source"]) == {"typing:typed@1"} and b["confidence"].isna().all()
    assert (b.loc[b.cell_type == "PT", "cell_type_cl"] == "CL:0002306").all()
    known = a["cell_type"].isin(["PT", "Podocyte", "Macrophage"])
    assert (a["cell_type"] == b["cell_type"])[known].mean() > 0.9      # the planted types
    assert b["typing: score"].dtype == float and set(b["typing: class"]) == {"a"}
    kinds = typed.read(ds[0], dictionary=True).set_index("column")["kind"]
    assert kinds["typing: score"] == "qc" and kinds["typing: class"] == "class"
    # the label source holds both datasets, in the object tables' row order
    src = AnnotationStore.of(cat).read("typing:typed@1")
    assert sorted(src["dataset"].unique()) == ds
    assert list(src[src.dataset == ds[0]].sort_values("row")["label"]) == list(b["cell_type"])
    info = json.loads((next((Path(cat.store_dir) / "cache").rglob("typing.json"))).read_text())
    assert info["versions"] == {"stand-in": "1"} and info["positions"] and info["not_given"] == 0


def test_cache_follows_the_table_and_the_markers(cat, tmp_path):
    ds = _ingest(cat, _imaging(cat, 1))
    s = _pipe(cat, tmp_path, markers="markers.csv")
    _run(cat, s, ds)
    assert not Engine(cat).plan(s.ref, ds).to_run()
    (tmp_path / "markers.csv").write_text(MARKERS.replace("T cell,,0,0,0,1", "T cell,,0,0,,1"))
    s2 = _pipe(cat, tmp_path, version=2, markers="markers.csv")
    assert s2.hash() != s.hash() and Engine(cat).plan(s2.ref, ds).to_run()
    # another ingest of the same data: the table is new, so the step runs again and the old labels are refused
    f = ObjectStore.of(cat).folder(ds[0]) / "meta.json"
    f.write_text(f.read_text().replace(json.loads(f.read_text())["ingest_key"], "changed"))
    assert Engine(cat).plan(s.ref, ds).to_run()
    with pytest.raises(ValueError, match="run the pipeline again"):
        cell_labels(cat, ["typing:typed@1"], pd.DataFrame({"dataset": ds, "row": [0]}))


@pytest.mark.parametrize("say,why", [("fail", "something broke"), ("short", "one label for each cell"),
                                     ("stranger", "Neuron")])
def test_bad_results_are_refused(cat, tmp_path, say, why):
    ds = _ingest(cat, _imaging(cat, 1))
    r = _run(cat, _pipe(cat, tmp_path, markers="markers.csv", settings={"say": say}), ds)
    assert r["results"][0]["status"] == "failed" and why in r["results"][0]["error"]
    assert AnnotationStore.of(cat).sources() == []


def test_missing_markers_and_values(cat, tmp_path):
    ds = _ingest(cat, _imaging(cat, 1))
    (tmp_path / "markers.csv").write_text(MARKERS.replace("CD3E", "CD3"))
    r = _run(cat, _pipe(cat, tmp_path, markers="markers.csv"), ds)
    assert "no mean intensity for CD3." in r["results"][0]["error"]
    # a cell without a value for a marker is not given to the method, and stays unassigned
    p = ObjectStore.of(cat).folder(ds[0]) / "objects.parquet"
    t = pd.read_parquet(p)
    t.loc[3, "objects: LRP2 mean"] = np.nan
    t.to_parquet(p, index=False)
    (tmp_path / "markers.csv").write_text(MARKERS)
    s = _pipe(cat, tmp_path, version=2, markers="markers.csv")
    assert _run(cat, s, ds)["summary"]["ok"] == 1
    b = Engine(cat).objects(s.ref).read(ds[0])
    assert b["cell_type"][3] == "unassigned" and np.isnan(b["typing: score"][3]) and (b["cell_type"] == "PT").any()


def test_labelled_cells_type_cells(cat, tmp_path):
    ds = _ingest(cat, _imaging(cat, 1))
    f = tmp_path / "known.csv"
    f.write_text("cell,type,sample,LRP2,NPHS1,CD68,CD3E\n1,PT,a,9,0,0,0\n2,Podocyte,a,0,9,0,0\n3,Macrophage,a,0,0,9,0\n"
                 "4,T cell,a,0,0,0,9\n5,unassigned,a,0,0,0,0\n")
    s = _pipe(cat, tmp_path, labelled="known.csv")
    # the table is not part of the pipeline, but its digest is
    assert s.steps[0]["labelled_sha256"] == T.file_digest(f)
    r = _run(cat, s, ds)
    assert "copy the table" in r["results"][0]["error"]
    T.keep_labelled(s, tmp_path, cat.store_dir)
    T.keep_labelled(s, tmp_path, cat.store_dir)                       # again: nothing to do
    assert _run(cat, s, ds)["summary"]["ok"] == 1
    a, b = ObjectStore.of(cat).read(ds[0]), Engine(cat).objects(s.ref).read(ds[0])
    known = a["cell_type"].isin(["PT", "Podocyte", "Macrophage"])
    assert (a["cell_type"] == b["cell_type"])[known].mean() > 0.9 and "unassigned" in set(b["cell_type"])
    # a changed table is another pipeline version, and cannot replace the first one in the store
    f.write_text(f.read_text().replace("9", "8"))
    s2 = _pipe(cat, tmp_path, version=2, labelled="known.csv")
    assert s2.hash() != s.hash()
    with pytest.raises(ValueError, match="its own name"):
        T.keep_labelled(s2, tmp_path, cat.store_dir)
    assert "not the file" in _run(cat, s2, ds)["results"][0]["error"]


def test_datasets_that_do_not_fit(cat, tmp_path):
    ds = _imaging(cat, 1)
    vis = next(d["id"] for d in cat.records("dataset") if d["modality"] == "visium" and d["qc"] == "passed")
    s = _pipe(cat, tmp_path, modality=("3d-cytometry", "multiplex-if", "visium"), markers="markers.csv")
    p = Engine(cat).plan(s.ref, [ds[0], vis])
    assert {f.dataset: f.reasons for f in p.excluded}[ds[0]] == ["no object table to type (metaatlas objects ingest)"]


def test_reference_types_cells_and_counts_are_found(cat, tmp_path):
    sn = sorted(d["id"] for d in cat.records("dataset") if d["modality"] == "snrnaseq" and d["qc"] == "passed")
    held, rest = sn[0], sn[1:7]
    _ingest(cat, sn[:7])
    ReferenceRegistry.of(cat).build(cat, ReferenceSpec(
        name="sn", release="r1", select={"modality": ["snrnaseq"], "datasets": rest},
        hierarchy={"nodes": omics.HIERARCHY, "mappings": list(omics.MAPPINGS)}))
    T_MIN, T.MIN_GENES = T.MIN_GENES, 3                     # this atlas has ten genes
    try:
        s = _pipe(cat, tmp_path, modality=("snrnaseq",), reference="sn@1")
        r = _run(cat, s, [held, rest[0]])
    finally:
        T.MIN_GENES = T_MIN
    by = {x["dataset"]: x for x in r["results"]}
    assert "its own labels" not in (by[held]["error"] or "") and by[held]["status"] == "ok", by[held]
    assert by[rest[0]]["status"] == "failed" and "part of the reference" in by[rest[0]]["error"]
    a, b = ObjectStore.of(cat).read(held), Engine(cat).objects(s.ref).read(held)
    pt = a["cell_type"].isin(["PT-S1", "PT-S3"])
    assert (b["cell_type"][pt] == "PT").mean() > 0.8
    # the typed table has the ingested table's counts, without a copy, and never removes them
    main, own = ExpressionStore.of(cat), ExpressionStore(Engine(cat).objects(s.ref).root.parent / "expression")
    assert own.has(held) and own.digest(held) == main.digest(held) and not (own.root / held).exists()
    own.remove(held)
    assert main.has(held)
    f = ObjectStore.of(cat).folder(held) / "meta.json"
    f.write_text(f.read_text().replace(json.loads(f.read_text())["ingest_key"], "changed"))
    with pytest.raises(ValueError, match="run the pipeline again"):
        own.folder(held)


def test_experiment_and_integration_use_the_types(cat, tmp_path):
    s = _pipe(cat, tmp_path, markers="markers.csv")
    _ingest(cat, sorted(d["id"] for d in cat.records("dataset") if d["modality"] in ("3d-cytometry", "multiplex-if")))
    base = {"name": "i", "release": "r1", "select": {"cohorts": ["REF", "AKI", "CKD"]},
            "modalities": {"imaging": ["3d-cytometry", "multiplex-if"]},
            "hierarchy": {"nodes": omics.HIERARCHY, "mappings": [
                *omics.MAPPINGS, *({"source": "typing:typed@1", "label": t, "to": t}
                                   for t in ("PT", "Podocyte", "Macrophage", "T cell"))]}}
    spec = IntegrationSpec(**base, typing={"imaging": "typed@1"})
    assert IntegrationSpec(**base).hash() != spec.hash() and "typing" not in IntegrationSpec(**base, typing={}).hash()
    assert set(Integrations(cat).tables(spec)["datasets"]["reasons"]) >= {"not typed by typed@1 (metaatlas pipeline run)"}
    assert _run(cat, s, _imaging(cat))["summary"]["failed"] == 0
    t = Integrations(cat).tables(spec)
    used = t["datasets"].set_index("id")["selected"]
    assert set(used[used].index) == set(_imaging(cat))          # the others' panels lack a marker: not typed, so not used
    lab = t["labels"]
    assert set(lab["source"]) == {"typing:typed@1"}
    assert set(lab.loc[lab["atlas_type"] == "(unmapped)", "label"]) == {"unassigned"}
    assert "Fibroblast" in set(Integrations(cat).tables(IntegrationSpec(**base))["labels"]["label"])   # the ingested ones
    ex = ExperimentSpec(name="e", release="r1", source={"pipeline": "typed@1"}, select={"cohorts": ["REF", "AKI", "CKD"]},
                        design={"outcomes": [{"composition": {}}], "contrasts": [["AKI", "REF"]]})
    e = Experiments(cat)
    r = e.run(e.plan(ex))
    folder = Path(r["folder"])
    text = "".join(p.read_text(encoding="utf-8") for p in folder.rglob("*.csv"))
    assert "unassigned" in text and "Fibroblast" not in text
