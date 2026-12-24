"""E4.15–E4.16 (and E4.5): proposals and reviews, the versioned hierarchy, node states,
cluster labels as an annotation source, IBIF napari cluster import."""
import json
from types import SimpleNamespace

import numpy as np
import pandas as pd
import pytest

from metaatlas.curation import ProposalRegistry, ReviewError
from metaatlas.integrate.hierarchy import (
    ATLAS_TERM,
    HierarchyRegistry,
    descendants,
    node_members,
    resolve,
)
from metaatlas.unsupervised.states import CellState, members

NODES = [{"name": "Cell", "cl": "CL:0000000"},
         {"name": "Epithelial", "cl": "CL:0000066", "parent": "Cell"},
         {"name": "PT", "cl": "CL:0002306", "parent": "Epithelial"},
         {"name": "Fibroblast", "cl": "CL:0000057", "parent": "Cell"}]
MAPS = [{"source": "anndata:cell_type", "label": "PT", "to": "PT"},
        {"source": "anndata:cell_type", "label": "Fibroblast", "to": "Fibroblast"},
        {"source": "anndata:cell_type", "label": "junk", "to": None, "reason": "debris"}]


def test_proposals_need_a_different_reviewer_and_stay_decided(tmp_path):
    reg = ProposalRegistry(tmp_path)
    p = reg.propose("node", {"name": "Myofibroblast"}, {"cells": 10}, author="Ana")
    assert reg.propose("node", {"name": "Myofibroblast"}, {}, author="Ana").id == p.id     # open: the same one
    with pytest.raises(ReviewError, match="different person"):
        reg.decide(p.id, "accepted", reviewer="ana ")
    with pytest.raises(ReviewError):
        reg.decide(p.id, "maybe", reviewer="Ben")
    d = reg.decide(p.id, "accepted", reviewer="Ben", note="ok", outcome={"x": 1})
    assert d.status == "accepted" and d.decision["reviewer"] == "Ben" and d.outcome == {"x": 1}
    with pytest.raises(ReviewError, match="already accepted"):
        reg.decide(p.id, "rejected", reviewer="Cy")
    again = reg.propose("node", {"name": "Myofibroblast"}, {}, author="Ana")
    assert again.id != p.id and again.status == "proposed"
    assert [x.id for x in reg.list("node", "accepted")] == [p.id]
    with pytest.raises(ReviewError):
        reg.propose("node", {"name": "X"}, {}, author=" ")


def test_hierarchy_registry_versions_and_adds_nodes(tmp_path):
    reg = HierarchyRegistry(tmp_path)
    r1 = reg.register("kidney", NODES, MAPS)
    assert r1.ref == "kidney@1" and reg.register("kidney", NODES, MAPS).ref == "kidney@1"
    r2 = reg.add_node("kidney@1", {"name": "Myofibroblast", "cl": ATLAS_TERM, "parent": "Fibroblast"},
                      [{"source": "cluster:a/r@0.1", "label": "6", "to": "Myofibroblast"}], change={"proposal": "p1"})
    assert r2.ref == "kidney@2" and r2.parent == "kidney@1" and r2.change["added"] == "Myofibroblast"
    h = r2.hierarchy()
    assert "Myofibroblast" in h.nodes and any("atlas term" in i for i in h.issues)
    assert descendants(h, "Cell") >= {"PT", "Myofibroblast"}
    with pytest.raises(ValueError, match="already has"):
        reg.add_node("kidney@2", {"name": "Myofibroblast", "cl": ATLAS_TERM, "parent": "Fibroblast"})
    with pytest.raises(ValueError):
        reg.register("bad", NODES, [{"source": "s", "label": "x", "to": "Nope"}])
    cat = SimpleNamespace(store_dir=tmp_path.parent / tmp_path.name)
    (tmp_path / "hierarchies").mkdir()
    HierarchyRegistry.of(cat).register("k", NODES, MAPS)
    h, maps, ref = resolve("k@1", cat)
    assert ref == "k@1" and len(maps) == 3
    with pytest.raises(ValueError, match="version"):
        resolve("k", cat)
    h, maps, ref = resolve({"nodes": NODES, "mappings": MAPS})
    assert ref is None and "PT" in h.nodes


def test_node_members_and_node_states():
    from metaatlas.integrate.hierarchy import build_mappings, build_nodes
    nodes = NODES + [{"name": "Myofibroblast", "cl": ATLAS_TERM, "parent": "Fibroblast"}]
    maps = MAPS + [{"source": "cluster:a/r@0.1", "label": "6", "to": "Myofibroblast"}]
    h = build_nodes(nodes)
    m = build_mappings(maps, h)
    labels = np.array(["PT", "Fibroblast", "Fibroblast", "junk", None], dtype=object)
    sources = np.array(["anndata:cell_type"] * 4 + [None], dtype=object)
    assert node_members(h, m, labels, sources, "Epithelial").tolist() == [True, False, False, False, False]
    clusters = (np.array(["cluster:a/r@0.1"] * 5, dtype=object), np.array(["0", "6", "2", "6", "6"], dtype=object))
    myo = node_members(h, m, labels, sources, "Myofibroblast", [clusters])
    assert myo.tolist() == [False, True, False, True, True]
    fib = node_members(h, m, labels, sources, "Fibroblast", [clusters])
    assert fib.tolist() == [False, True, True, True, True]
    with pytest.raises(ValueError):
        node_members(h, m, labels, sources, "Nope")
    s = CellState("myo", {"node": "Myofibroblast"})
    assert s.kind == "node"
    got = members(s, labels, nodes=lambda n: node_members(h, m, labels, sources, n, [clusters]))
    assert got.tolist() == myo.tolist()
    inner = CellState("fib-not-myo", {"node": "Fibroblast", "within": "myo"})
    assert members(inner, labels, others={"myo": s},
                   nodes=lambda n: node_members(h, m, labels, sources, n, [clusters])).tolist() == myo.tolist()
    with pytest.raises(ValueError, match="hierarchy"):
        members(s, labels)


def test_spec_needs_a_hierarchy_for_node_states():
    from metaatlas.unsupervised.spec import AnalysisSpec
    base = {"name": "a", "release": "r1", "select": {"cohorts": ["REF"]}, "states": {"f": {"node": "Fibroblast"}}}
    with pytest.raises(ValueError, match="hierarchy"):
        AnalysisSpec.model_validate(base)
    with pytest.raises(ValueError, match="version"):
        AnalysisSpec.model_validate({**base, "hierarchy": "kidney"})
    s = AnalysisSpec.model_validate({**base, "hierarchy": "kidney@2", "annotations": ["cluster:a/r@0.1"]})
    plain = AnalysisSpec.model_validate({"name": "a", "release": "r1", "select": {"cohorts": ["REF"]}})
    assert plain.hierarchy is None
    assert s.hash() != plain.hash()


def test_cluster_source_and_napari_import(tmp_path, monkeypatch):
    from metaatlas.unsupervised import annotations as A
    run = tmp_path / "analyses" / "a" / "runs" / "r1"
    run.mkdir(parents=True)
    (run / "run.json").write_text(json.dumps({"analysis": "a", "run_id": "r1", "ref": "a@1",
                                              "chosen_resolution": 0.2}))
    pd.DataFrame({"dataset": ["d1"] * 4, "row": range(4), "cluster@0.2": [0, 1, 1, 0]}).to_parquet(run / "cells.parquet")
    cat = SimpleNamespace(store_dir=tmp_path)
    src = A.from_run(cat, run)
    assert src == "cluster:a/r1@0.2" and A.cluster_source(run) == src
    st = A.AnnotationStore.of(cat)
    assert st.sources() == [src] and st.labels(src) == ["0", "1"]
    cells = pd.DataFrame({"dataset": ["d1", "d1", "d2"], "row": [1, 3, 0]})
    (s, lab), = A.cell_labels(cat, [src], cells)
    assert lab.tolist() == ["1", "0", None] and s.tolist() == [src, src, None]
    with pytest.raises(ValueError, match="resolution"):
        A.from_run(cat, run, 0.5)
    # napari: derived.csv keyed by T, P, label; objects keyed by t, position, object_id
    objects = pd.DataFrame({"object_id": [5, 6, 7, 8], "t": [None] * 4, "position": [None] * 4,
                            "cell_type": ["PT", "PT", "EC", "EC"]})

    class FakeStore:
        def read(self, d):
            return objects

    import metaatlas.objects as O
    monkeypatch.setattr(O.ObjectStore, "of", classmethod(lambda cls, c: FakeStore()))
    cat.datasets = lambda: pd.DataFrame({"id": ["img1"], "donor": ["D1"]})
    derived = pd.DataFrame({"T": 0, "P": 0, "label": [8, 6, 5, 9], "k cluster": [1, 2, 0, 1],
                            "k umap 1": [0.1, 0.2, 0.3, 0.4], "pt pseudotime": [0.1, 0.5, 0.9, 0.2]})
    out = A.import_napari(cat, "img1", derived, {"analyses": {"k": {"settings": {"k": 2}}}}, as_run="napari-img")
    assert out["sources"] == ["napari:img1/k"] and out["unmatched"] == 1
    t = st.read("napari:img1/k")
    assert t["row"].tolist() == [3, 1] and t["label"].tolist() == ["1", "2"]
    assert st.meta("napari:img1/k")["settings"] == {"k": 2}
    f = __import__("pathlib").Path(out["run"]["folder"])
    c = pd.read_parquet(f / "cells.parquet")
    assert c["row"].tolist() == [3, 1, 0] and c["cluster@0"].tolist() == [0, 1, -1]
    tr = pd.read_parquet(f / "trajectory_pt.parquet")
    assert tr["pseudotime"].tolist() == [0.1, 0.5, 0.9]
    with pytest.raises(ValueError, match="label"):
        A.import_napari(cat, "img1", derived.drop(columns="label"))
