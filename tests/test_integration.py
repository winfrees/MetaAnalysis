"""Multimodal integration: the hierarchy and mappings, tier S3, the donor table, concordance,
hierarchical testing, plug-ins and the command line."""
import shutil
from pathlib import Path

import numpy as np
import pandas as pd
import pytest
import yaml

from metaatlas.cli import main
from metaatlas.integrate import Hierarchy, Integrations, IntegrationSpec, apply, build_mappings
from metaatlas.integrate.concordance import bland_altman, lin_ccc
from metaatlas.integrate.plugins import get
from metaatlas.objects import ObjectStore
from metaatlas.stats.multiple import bh, hierarchical
from metaatlas.vv.synth import omics

pytest.importorskip("anndata")


def test_hierarchy_rules():
    h = Hierarchy.build(omics.HIERARCHY)
    assert h.root == "Cell" and h.path("Macrophage") == ["Cell", "Immune", "Macrophage"]
    assert h.at_depth("Macrophage", 1) == "Immune" and h.at_depth("Endothelial", 2) == "Endothelial"
    assert set(h.leaves()) == {"PT", "Podocyte", "Endothelial", "Macrophage", "T cell", "Fibroblast"}
    with pytest.raises(ValueError, match="one root"):
        Hierarchy.build(omics.HIERARCHY + [{"name": "Other", "cl": "CL:0000000"}])
    with pytest.raises(ValueError, match="unknown parent"):
        Hierarchy.build(omics.HIERARCHY + [{"name": "X", "cl": "CL:0000235", "parent": "Nope"}])
    # a CL term that is not under its parent's term is reported, not refused
    odd = Hierarchy.build(omics.HIERARCHY + [{"name": "Odd", "cl": "CL:0000235", "parent": "Epithelial"}])
    assert any("Odd" in i for i in odd.issues)
    with pytest.raises(ValueError, match="twice"):
        build_mappings([{"source": "s", "label": "a", "to": "PT"}, {"source": "s", "label": "a", "to": "PT"}], h)
    with pytest.raises(ValueError, match="not in the hierarchy"):
        build_mappings([{"source": "s", "label": "a", "to": "Neuron"}], h)


def test_apply_reports_labels():
    h = Hierarchy.build(omics.HIERARCHY)
    m = build_mappings(omics.MAPPINGS, h)
    f = pd.DataFrame({"cell_type": ["PT-S1", "PT-S3", "Doublet", "Unknown", None, "MAC"],
                      "cell_type_source": [omics.SOURCE] * 6})
    out, rep = apply(f, m, h)
    assert list(out["atlas_type"]) == ["PT", "PT", "(unmapped)", "(unmapped)", "(unmapped)", "Macrophage"]
    assert out["atlas_cl"].iloc[0] == "CL:0002306" and pd.isna(out["atlas_cl"].iloc[2])
    r = rep.set_index("label")
    assert r.loc["Doublet", "reason"] == "technical artefact (two nuclei)" and r.loc["Unknown", "reason"] == "no mapping"


def test_concordance_statistics():
    rng = np.random.default_rng(0)
    x = rng.normal(0.3, 0.05, 40)
    assert lin_ccc(x, x)["ccc"] == pytest.approx(1.0)
    y = x + 0.02
    c = lin_ccc(x, y)
    # CCC = 2 s_xy / (s_x² + s_y² + d²) with population moments
    sx2 = x.var()
    assert c["ccc"] == pytest.approx(2 * sx2 / (2 * sx2 + 0.02 ** 2))
    b = bland_altman(x, y)
    assert b["bias"] == pytest.approx(0.02) and b["sd"] == pytest.approx(0.0, abs=1e-12)
    noisy = bland_altman(x, x + rng.normal(0.01, 0.02, 40))
    assert noisy["bias_low"] < noisy["bias"] < noisy["bias_high"] and noisy["loa_low"] < noisy["loa_high"]


def test_hierarchical_testing():
    nodes = ["A", "B", "A1", "A2", "B1"]
    parent = {"A1": "A", "A2": "A", "B1": "B"}
    p = np.array([0.001, 0.4, 0.01, 0.6, 0.0001])
    q, tested, rej = hierarchical(p, nodes, parent)
    assert list(tested) == [True, True, True, True, False]       # B not rejected: B1 is not tested
    assert list(rej) == [True, False, True, False, False]
    assert q[2:4] == pytest.approx(bh([0.01, 0.6]))
    assert np.isnan(q[4])


@pytest.fixture
def s3_cat(atlas, tmp_path, new_catalog):
    folder = tmp_path / "s3"
    shutil.copytree(atlas, folder)
    omics.add(folder)
    cat = new_catalog(folder / "rrid_cache.tsv")
    assert cat.import_manifest(folder / "manifest").ok
    cat.freeze("synthetic-kidney", "r1")
    ObjectStore.of(cat).ingest(cat)
    return folder, cat


def _spec(**kw):
    d = {"name": "j6", "release": "r1", "select": {"cohorts": ["REF", "AKI", "CKD"]},
         "modalities": {"imaging": ["3d-cytometry", "multiplex-if"], "snrna": ["snrnaseq"]},
         "hierarchy": {"nodes": omics.HIERARCHY, "mappings": omics.MAPPINGS},
         "features": [{"name": "objects: CD68 mean", "modality": "imaging", "types": ["Macrophage"]}],
         "concordance": {"pairs": [["imaging", "snrna"]], "known_biases": ["podocytes are lost in dissociation"]},
         "plugins": [{"name": "pca"}]}
    d.update(kw)
    return d


def test_spec_validation():
    with pytest.raises(ValueError, match="both"):
        IntegrationSpec(**_spec(modalities={"a": ["snrnaseq"], "b": ["snrnaseq"]}))
    with pytest.raises(ValueError, match="unknown modality"):
        IntegrationSpec(**_spec(concordance={"pairs": [["imaging", "visium"]]}))


@pytest.mark.req("VV-INT-02")
def test_integration_run(s3_cat):
    folder, cat = s3_cat
    run = Integrations(cat).run(IntegrationSpec(**_spec()))
    out = Path(run["folder"])
    for name in ("hierarchy.csv", "labels.csv", "proportions.csv", "missingness.csv", "donor_table.csv",
                 "concordance.csv", "report.md", "plugins/pca/scores.csv"):
        assert (out / name).exists(), name
    t = pd.read_csv(out / "donor_table.csv")
    miss = pd.read_csv(out / "missingness.csv")
    absent = miss[(miss.modality == "snrna") & (miss.status != "present")]["donor"]
    assert len(absent) and t.set_index("donor").loc[absent, "snrna:PT:proportion"].isna().all()
    present = t[t["snrna:status"] == "present"]
    assert (present["snrna:Immune:count"] > 0).all() and (t.loc[t["imaging:status"] == "present", "imaging:Immune:count"] == 0).all()
    c = pd.read_csv(out / "concordance.csv").set_index(["depth", "node"])
    assert c.loc[(2, "Podocyte"), "bias"] < -0.02           # the planted dissociation loss
    assert run["plugins"]["pca"]["components"] >= 1
    assert "podocytes are lost" in (out / "report.md").read_text(encoding="utf-8")


def test_plugin_failure_is_reported(s3_cat, monkeypatch):
    _, cat = s3_cat

    class Broken:
        name, version = "broken", "0"

        def run(self, context, options):
            raise RuntimeError("no")
    from metaatlas.integrate import plugins
    monkeypatch.setitem(plugins.BUILTIN, "broken", Broken)
    run = Integrations(cat).run(IntegrationSpec(**_spec(plugins=[{"name": "broken"}])))
    assert run["plugins"]["broken"]["error"] == "RuntimeError: no"
    with pytest.raises(ValueError, match="no integration plug-in"):
        get("missing")


def test_cli(s3_cat, tmp_path, capsys):
    folder, cat = s3_cat
    url, store = cat.url, str(cat.store_dir)
    cat.close()
    spec = tmp_path / "j6.yaml"
    h = tmp_path / "kidney.yaml"
    h.write_text(yaml.safe_dump({"nodes": omics.HIERARCHY, "mappings": omics.MAPPINGS}), encoding="utf-8")
    spec.write_text(yaml.safe_dump(_spec(hierarchy="kidney.yaml")), encoding="utf-8")
    assert main(["integrate", "check", str(h)]) == 0
    assert main(["integrate", "check", str(spec)]) == 0
    assert main(["integrate", "plugins"]) == 0
    assert main(["integrate", "plan", url, str(spec), "--store-dir", store]) == 0
    assert main(["integrate", "run", url, str(spec), "--store-dir", store]) == 0
    assert main(["integrate", "runs", url, "--store-dir", store]) == 0
    out = capsys.readouterr().out
    assert "9 nodes" in out and "results in" in out and "pca" in out
