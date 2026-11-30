"""Extension E1 (Xenium): panels in the catalogue, the Xenium adapter (both layouts), the
expression store, the missing-is-NA rule for mixed panels, QC and the command line."""
import json
import shutil

import numpy as np
import pandas as pd
import pytest
import scipy.sparse as sp

from metaatlas.catalog.models import Dataset
from metaatlas.cli import main
from metaatlas.expression import ExpressionStore
from metaatlas.io import AdapterError, read_dataset
from metaatlas.io.xenium import qc, read_gene_list
from metaatlas.objects import ObjectStore

pytest.importorskip("h5py")

from metaatlas.vv.checks.xenium import independent_read  # noqa: E402
from metaatlas.vv.synth import xenium as sx  # noqa: E402


@pytest.fixture(scope="module")
def s4(atlas, tmp_path_factory):
    folder = tmp_path_factory.mktemp("s4")
    shutil.copytree(atlas, folder, dirs_exist_ok=True)
    info = sx.add(folder)
    return folder, info


@pytest.fixture
def s4_cat(s4, new_catalog):
    folder, info = s4
    cat = new_catalog(folder / "rrid_cache.tsv")
    rep = cat.import_manifest(folder / "manifest")
    assert rep.ok, rep.errors
    xs = [d["id"] for d in cat.records("dataset") if d["modality"] == "xenium"]
    res = ObjectStore.of(cat).ingest(cat, xs)
    assert all(r.status == "written" for r in res), [r.message for r in res if r.status != "written"]
    return folder, cat, info


def _truth(folder):
    return pd.read_csv(folder / "truth" / "xenium.csv")


def _bundle(folder, ds):
    return folder / "manifest" / "data" / "xenium" / ds


# ---- panels and the catalogue -------------------------------------------------------------


def test_gene_list_formats(tmp_path):
    (tmp_path / "p.json").write_text(json.dumps({"payload": {"targets": [
        {"type": {"data": {"id": "ENSG00000081479", "name": "LRP2"}}},
        {"type": {"data": {"id": "ENSG00000169344", "name": "UMOD"}}}]}}))
    (tmp_path / "p.csv").write_text("symbol,note\nLRP2,a\nUMOD,b\n")
    (tmp_path / "p.tsv").write_text("gene\nLRP2\nUMOD\n")
    (tmp_path / "p.txt").write_text("# kidney\nLRP2\n\nUMOD\n")
    for ext in ("json", "csv", "tsv", "txt"):
        assert read_gene_list(tmp_path / f"p.{ext}") == ["LRP2", "UMOD"], ext
    (tmp_path / "bad.csv").write_text("x\nLRP2\n")
    with pytest.raises(ValueError):
        read_gene_list(tmp_path / "bad.csv")


def test_dataset_hash_unchanged_without_panel():
    """Datasets without a panel or release keep the record (and content hash) they had before E1."""
    d = Dataset(id="D1", specimen="S1", modality="multiplex-if").data()
    assert "panel" not in d and "source_release" not in d
    d = Dataset(id="D1", specimen="S1", modality="xenium", panel="P", source_release="v21").data()
    assert d["panel"] == "P" and d["source_release"] == "v21"


def test_panels_and_release_catalogued(s4_cat):
    folder, cat, info = s4_cat
    assert cat.counts()["panel"] == 2
    panels = {p["id"]: p for p in cat.records("panel")}
    assert {p["family"] for p in panels.values()} == {"xenium-v1", "xenium-prime-5k"}
    for pid, p in panels.items():
        assert p["n_genes"] == info["panels"][pid]["genes"] == len(p["genes"])
        assert len(p["genes_sha256"]) == 64
    recs = [d for d in cat.records("dataset") if d["modality"] == "xenium"]
    assert len(recs) == len(_truth(folder))
    assert all(d["panel"] in panels and d["source_release"] == sx.RELEASE for d in recs)


def _variant(folder, tmp_path, mutate):
    v = tmp_path / "variant"
    shutil.copytree(folder / "manifest", v)
    mutate(v)
    return v


def test_panel_errors(s4, tmp_path, new_catalog):
    folder, _ = s4

    def mutate(m):
        p = m / "data" / "panels" / "XEN-V1-KIDNEY.json"
        d = json.loads(p.read_text())
        d["payload"]["targets"].append({"type": {"data": {"id": "ENSG00000000001", "name": "NOTAGENE1"}}})
        d["payload"]["targets"].append(d["payload"]["targets"][0])       # a duplicate
        p.write_text(json.dumps(d))
        (m / "data" / "panels" / "XEN-PRIME-5K.json").unlink()
        df = pd.read_csv(m / "datasets.csv", dtype=str, keep_default_na=False)
        df.loc[df.index[df["panel"] == "XEN-V1-KIDNEY"][:1], "panel"] = "NO-SUCH-PANEL"
        df.to_csv(m / "datasets.csv", index=False)

    rep = new_catalog(folder / "rrid_cache.tsv").import_manifest(_variant(folder, tmp_path, mutate))
    codes = {(i.code, i.severity) for i in rep.issues}
    assert ("unknown_gene_symbol", "warning") in codes
    assert ("file_not_found", "error") in codes
    assert ("unknown_reference", "error") in codes
    assert not rep.ok


def test_duplicate_gene_is_an_error(s4, tmp_path, new_catalog):
    folder, _ = s4

    def mutate(m):
        p = m / "data" / "panels" / "XEN-V1-KIDNEY.json"
        d = json.loads(p.read_text())
        # a second entry for a gene, with another Ensembl id (identical entries are one gene)
        d["payload"]["targets"].append({"type": {"data": {"id": "ENSG00000000002", "name": "LRP2"}}})
        p.write_text(json.dumps(d))

    rep = new_catalog(folder / "rrid_cache.tsv").import_manifest(_variant(folder, tmp_path, mutate))
    assert any(i.code == "duplicate_gene" and i.severity == "error" for i in rep.issues), rep.issues_table()


# ---- the adapter --------------------------------------------------------------------------


@pytest.mark.parametrize("layout", ["xoa1", "xoa2"])
def test_adapter_reads_bundle_exactly(s4_cat, layout):
    folder, cat, _ = s4_cat
    t = _truth(folder)
    ds = t[(t.layout == layout) & ~t.poor.astype(bool)].dataset.iloc[0]
    cells, m, feats, barcodes = independent_read(_bundle(folder, ds))
    o = ObjectStore.of(cat).read(ds)
    assert list(o["cells: cell_id"].astype(str)) == list(cells["cell_id"])
    assert np.array_equal(o["centroid_x_um"], cells["x_centroid"].astype(float))
    assert np.array_equal(o["area_um2"], cells["cell_area"].astype(float))
    cl = pd.read_csv(_bundle(folder, ds) / "analysis/clustering/gene_expression_graphclust/clusters.csv", dtype=str)
    assert list(o["cell_type"].astype(str)) == list(cl.set_index("Barcode").loc[cells["cell_id"], "Cluster"])
    es = ExpressionStore.of(cat)
    pos = {b: i for i, b in enumerate(barcodes)}
    want = m.T.tocsr()[[pos[c] for c in cells["cell_id"]]]
    assert (es.matrix(ds).tocsr() != want).nnz == 0
    assert list(es.features(ds)["name"]) == list(feats["name"])
    meta = ObjectStore.of(cat).meta(ds)
    assert meta["expression"]["shape"] == [len(cells), len(feats)]
    assert es.meta(ds)["meta"]["layout"] == layout


def test_adapter_options(s4_cat):
    folder, cat, _ = s4_cat
    ds = _truth(folder).dataset.iloc[0]
    t = read_dataset(cat, ds, {"cell_type": "none"})
    assert t.frame["cell_type"].isna().all() if "cell_type" in t.frame else True
    t = read_dataset(cat, ds, {"cell_type": str(_bundle(folder, ds) / "truth_cell_types.csv")})
    truth = pd.read_csv(_bundle(folder, ds) / "truth_cell_types.csv", dtype=str).set_index("cell_id")["cell_type"]
    assert set(t.frame["cell_type"].dropna()) <= set(truth)


def test_wrong_panel_and_pixel_size_fail(s4, tmp_path, new_catalog):
    folder, _ = s4
    t = _truth(folder)
    a, b = t.dataset.iloc[0], t.dataset.iloc[2]

    def mutate(m):
        df = pd.read_csv(m / "datasets.csv", dtype=str, keep_default_na=False)
        df.loc[df["id"] == a, "panel"] = "XEN-PRIME-5K" if t.panel.iloc[0] == "XEN-V1-KIDNEY" else "XEN-V1-KIDNEY"
        df.loc[df["id"] == b, ["voxel_x_um", "voxel_y_um"]] = "0.5"
        df.to_csv(m / "datasets.csv", index=False)

    cat = new_catalog(folder / "rrid_cache.tsv")
    assert cat.import_manifest(_variant(folder, tmp_path, mutate)).ok
    with pytest.raises(AdapterError, match="not on panel"):
        read_dataset(cat, a)
    with pytest.raises(AdapterError, match="pixel size"):
        read_dataset(cat, b)


# ---- the expression store and the NA rule -------------------------------------------------


def test_expression_store_unit(tmp_path):
    es = ExpressionStore(tmp_path)
    m = sp.csc_matrix(np.array([[1, 0, 2], [0, 3, 0], [4, 0, 0]]))
    feats = pd.DataFrame({"id": ["g1", "g2", "c1"], "name": ["A", "B", "NegControlProbe_1"],
                          "type": ["Gene Expression", "Gene Expression", "Negative Control Probe"]})
    es.write("d1", m, feats, ["c1", "c2", "c3"], {"layout": "test"})
    m2 = sp.csc_matrix(np.array([[5], [6]]))
    es.write("d2", m2, pd.DataFrame({"id": ["g1"], "name": ["A"], "type": ["Gene Expression"]}), ["x", "y"])
    assert es.datasets() == ["d1", "d2"]
    g = es.genes("d2", ["A", "B"])
    assert list(g["A"]) == [5, 6] and g["B"].isna().all()
    assert es.measured("d1") == {"A", "B"}
    cells = pd.DataFrame({"dataset_id": ["d1", "d1", "d1", "d2", "d2"], "row": [0, 1, 2, 0, 1],
                          "unit": ["u", "u", "u", "u", "v"], "cell_type": ["T", "T", "T", "T", "T"]})
    pb = es.pseudobulk(cells, genes=["A", "B"]).set_index(["unit", "gene"])
    assert pb.loc[("u", "A"), "counts"] == 1 + 0 + 4 + 5 and pb.loc[("u", "A"), "n_cells"] == 4
    assert pb.loc[("u", "B"), "counts"] == 3 and pb.loc[("u", "B"), "n_cells"] == 3   # d2 does not measure B
    assert np.isnan(pb.loc[("v", "B"), "counts"])                                       # missing, not 0
    assert pb.loc[("u", "A"), "library_size"] == (1 + 4 + 3) + (5)                     # gene counts only
    es.remove("d2")
    assert es.datasets() == ["d1"]
    with pytest.raises(ValueError):
        es.write("bad", m, feats.iloc[:2], ["c1", "c2", "c3"])


def test_mixed_panels_na_not_zero(s4_cat):
    folder, cat, info = s4_cat
    es = ExpressionStore.of(cat)
    panels = {p["id"]: set(p["genes"]) for p in cat.records("panel")}
    assert panels["XEN-V1-KIDNEY"] & panels["XEN-PRIME-5K"] == set(info["shared_genes"])
    only5k = sorted(panels["XEN-PRIME-5K"] - panels["XEN-V1-KIDNEY"])[0]
    for r in _truth(folder).itertuples():
        col = es.genes(r.dataset, [only5k])[only5k]
        assert col.isna().all() == (r.panel == "XEN-V1-KIDNEY")


# ---- QC and the command line --------------------------------------------------------------


def test_qc_flags_the_poor_section(s4):
    folder, _ = s4
    t = _truth(folder)
    for r in t.itertuples():
        q = qc(_bundle(folder, r.dataset))
        assert q["qc"] == ("failed" if r.poor else "passed"), (r.dataset, q["reasons"])
    poor = t[t.poor.astype(bool)].dataset.iloc[0]
    assert qc(_bundle(folder, poor), {"max_negative_control_probe_rate": 1, "max_negative_control_codeword_rate": 1,
                                      "max_median_gene_fdr": 100, "min_high_quality_fraction": 0,
                                      "min_assigned_fraction": 0, "min_median_transcripts_per_cell": 0})["qc"] == "passed"


def test_cli_xenium_qc(s4_cat, capsys, tmp_path):
    folder, cat, _ = s4_cat
    t = _truth(folder)
    clean = t[~t.poor.astype(bool)].dataset.iloc[0]
    assert main(["xenium", "qc", str(_bundle(folder, clean))]) == 0
    assert "passed" in capsys.readouterr().out
    out = tmp_path / "qc.csv"
    store = cat.url if cat.url.startswith("postgresql") else str(cat.store_dir)
    args = ["xenium", "qc", "--store", store, "--csv", str(out)]
    if store.startswith("postgresql"):
        args += ["--store-dir", str(cat.store_dir)]
    assert main(args) == 2       # the poor section fails
    df = pd.read_csv(out)
    assert len(df) == len(t) and set(df.loc[df.qc == "failed", "dataset"]) == set(t[t.poor.astype(bool)].dataset)
    assert main(["xenium", "qc", "--store", store, "NOT-A-DATASET"] +
                (["--store-dir", str(cat.store_dir)] if store.startswith("postgresql") else [])) == 1
