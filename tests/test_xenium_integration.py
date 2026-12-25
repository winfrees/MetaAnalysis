"""Xenium in integration (E1.7): the panel join and batch key, RNA against protein at donor
level, the spec's hash and checks, and the known-bias notes."""
import json
import shutil

import numpy as np
import pandas as pd
import pytest

from metaatlas.experiments.run import Experiments
from metaatlas.experiments.spec import ExperimentSpec
from metaatlas.integrate import Integrations
from metaatlas.integrate.spec import IntegrationSpec
from metaatlas.objects import ObjectStore

pytest.importorskip("anndata")

from metaatlas.vv.synth import omics  # noqa: E402
from metaatlas.vv.synth import xenium as sx  # noqa: E402


@pytest.fixture(scope="module")
def s34(atlas, tmp_path_factory):
    from metaatlas.catalog import Catalog
    folder = tmp_path_factory.mktemp("s34")
    shutil.copytree(atlas, folder, dirs_exist_ok=True)
    omics.add(folder)
    info = sx.add(folder)
    store = folder / "store"
    store.mkdir()
    shutil.copy(folder / "rrid_cache.tsv", store)
    cat = Catalog.open(store)
    assert cat.import_manifest(folder / "manifest").ok
    cat.freeze("synthetic-kidney", "r1")
    ObjectStore.of(cat).ingest(cat)
    yield folder, cat, info
    cat.close()


def _spec(info, **kw):
    xmap = [{"source": "xenium:graphclust", "label": k, "to": v} for k, v in info["cluster_labels"].items()]
    d = {"name": "t-int", "release": "r1", "select": {"cohorts": ["REF", "AKI", "CKD"]},
         "modalities": {"imaging": ["3d-cytometry", "multiplex-if"], "snrna": ["snrnaseq"], "xenium": ["xenium"]},
         "hierarchy": {"nodes": omics.HIERARCHY, "mappings": omics.MAPPINGS + xmap},
         "concordance": {"pairs": [["xenium", "snrna"]]}}
    d.update(kw)
    return IntegrationSpec(**d)


def test_panel_join_and_batch_key(s34):
    folder, cat, _ = s34
    v = cat.datasets()
    x = v[v["modality"] == "xenium"]
    assert x["panel.family"].notna().all() and set(x["panel.family"]) == {"xenium-v1", "xenium-prime-5k"}
    assert v[v["modality"] != "xenium"]["panel.family"].isna().all()
    spec = {"name": "t-batch", "release": "r1", "source": {"objects": "ingested"},
            "select": {"cohorts": ["REF", "AKI"], "modality": ["xenium"]},
            "design": {"outcomes": [{"composition": {}}], "batch": ["panel.family"]}}
    plan = Experiments(cat).plan(ExperimentSpec(**spec))
    assert set(plan.selection.design["panel.family"]) == {"xenium-v1", "xenium-prime-5k"}
    assert "panel.family" in set(plan.selection.confounding["batch"])


def test_spec_checks_and_hash(s34):
    _, _, info = s34
    plain = _spec(info)
    with_rp = _spec(info, rna_protein=[{"rna": "xenium", "protein": "imaging"}])
    assert plain.hash() != with_rp.hash()
    d = plain.model_dump(mode="json")
    d.pop("rna_protein")
    assert IntegrationSpec(**d).hash() == plain.hash()      # older specs keep their hash
    with pytest.raises(ValueError):
        _spec(info, rna_protein=[{"rna": "xenium", "protein": "nope"}])


def test_rna_protein_and_notes(s34):
    folder, cat, info = s34
    run = Integrations(cat).run(_spec(info, rna_protein=[{"rna": "xenium", "protein": "imaging",
                                                          "genes": ["LRP2", "PECAM1", "HAVCR1"]}]))
    out = run["folder"]
    from pathlib import Path
    out = Path(out)
    long = pd.read_csv(out / "rna_protein.csv")
    summ = pd.read_csv(out / "rna_protein_summary.csv")
    assert set(long["gene"]) <= {"LRP2", "PECAM1", "HAVCR1"}
    assert long[long["gene"] == "HAVCR1"]["protein_mean"].isna().all()      # no HAVCR1 channel
    hit = summ[(summ["gene"] == "LRP2") & (summ["node"] == "PT")].iloc[0]
    assert hit["donors"] >= 8 and hit["pearson_low"] > 0
    # RNA CPM uses the shared-gene library, so v1 and 5K donors sit on one scale
    t = pd.read_csv(folder / "truth" / "xenium.csv").set_index("donor")
    lp = long[(long["gene"] == "LRP2") & (long["node"] == "PT")].dropna(subset=["rna_cpm"])
    by_panel = lp.assign(panel=lp["donor"].map(t["panel"])).groupby("panel")["rna_cpm"].median()
    assert len(by_panel) == 2 and by_panel.max() / by_panel.min() < 1.5
    notes = run["modality_notes"]
    assert len(notes) == 4 and any("panel families" in n for n in notes)
    rep = (out / "report.md").read_text(encoding="utf-8")
    assert "RNA against protein" in rep and "Known biases" in rep
    assert json.loads((out / "run.json").read_text())["rna_protein"] == len(summ)


def test_no_notes_without_xenium(s34):
    _, cat, info = s34
    spec = _spec(info, modalities={"imaging": ["3d-cytometry", "multiplex-if"], "snrna": ["snrnaseq"]},
                 concordance={"pairs": [["imaging", "snrna"]]})
    assert Integrations(cat).run(spec)["modality_notes"] == []


def test_imaging_donor_effects_shared(s34):
    folder, _, info = s34
    eff = sx._imaging_donor_effects(folder / "truth", json.loads((folder / "truth" / "atlas.json").read_text()))
    assert set(eff) == {"LRP2", "NPHS1", "CD68", "CD3E", "PECAM1"}
    assert set(info["shared_donor_effect_genes"]) == set(eff)
    v = np.log(list(eff["LRP2"].values()))
    assert 0.03 < v.std() < 0.3 and abs(v.mean()) < 0.15


def test_adjusted_slope_is_unbiased_where_the_plain_one_is_not():
    """Simulated donors whose RNA rises exactly with their protein: a gene that is a tenth of its
    library, a cohort shift in the protein alone, and noisy protein means."""
    from metaatlas.integrate.rna_protein import adjusted_slope
    rng = np.random.default_rng(5)
    plain, adj, cover = [], [], []
    for _ in range(300):
        n = 40
        group = np.repeat(["REF", "AKI"], n // 2)
        level = np.exp(rng.normal(0, 0.25, n))
        shown = level * np.where(group == "AKI", 1.3, 1.0)
        var = (0.12 * shown) ** 2
        protein = shown + rng.normal(0, np.sqrt(var))
        ratio = 0.12 * level * np.exp(rng.normal(0, 0.1, n))
        r = adjusted_slope(protein, var, ratio, group)
        plain.append(np.polyfit(np.log(protein), np.log(ratio / (1 + ratio)), 1)[0])
        adj.append(r["adjusted_slope"])
        cover.append(r["adjusted_low"] <= 1 <= r["adjusted_high"])
    assert np.mean(plain) < 0.75 and abs(np.mean(adj) - 1) < 0.05
    assert 0.90 <= np.mean(cover) <= 0.99
    # donors that differ by no more than the noise: no slope
    r = adjusted_slope(1 + rng.normal(0, 0.1, 30), np.full(30, 0.01), np.exp(rng.normal(0, 0.1, 30)), ["a"] * 30)
    assert r["reliability"] < 0.5 and "adjusted_slope" not in r
