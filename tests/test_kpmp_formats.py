"""The formats KPMP distributes: Xenium bundles with protein (XOA 4) and in a .zip, Cell Ranger
matrices, published label tables and h5Seurat files. All data here are synthetic, in the layouts
of the real files."""
import gzip
import json
import shutil
import zipfile

import numpy as np
import pandas as pd
import pytest
import scipy.sparse as sp
from scipy.io import mmwrite

from metaatlas.expression import ExpressionStore
from metaatlas.io import AdapterError, adapter_for
from metaatlas.io.normalize import normalize
from metaatlas.io.xenium import qc, summary
from metaatlas.objects import ObjectStore

h5py = pytest.importorskip("h5py")

BASES = "ACGT"


def barcode(i):
    return "".join(BASES[(i >> (2 * k)) & 3] for k in range(16))


def read(path, **options):
    a = adapter_for(path)
    raw = a.read(path, options)
    table = normalize(raw, {"id": "d"}, [], a.name)
    table.notes = raw.notes + table.notes            # as read_dataset does
    return table, raw


def types(table):
    """The cell types, with None for a missing one (pandas versions differ in how they hold it)."""
    return [None if pd.isna(v) else v for v in table.frame["cell_type"]]


def zipped(folder, target, top=""):
    with zipfile.ZipFile(target, "w") as z:
        for f in sorted(p for p in folder.rglob("*") if p.is_file()):
            z.write(f, top + f.relative_to(folder).as_posix())
    return target


# ---- Xenium with protein -------------------------------------------------------------------

GENES = ["LRP2", "CD3E", "UMOD"]
PROTEINS = ["CD3E", "PanCK"]          # CD3E is measured as RNA and as protein, as in the KPMP panel


@pytest.fixture
def bundle(tmp_path):
    root = tmp_path / "bundle"
    (root / "analysis" / "clustering" / "gene_expression_graphclust").mkdir(parents=True)
    (root / "analysis" / "clustering" / "protein_expression_kmeans_2_clusters").mkdir(parents=True)
    n, rng = 150, np.random.default_rng(3)
    ids = [f"cell{i:04d}-1" for i in range(n)]
    genes = rng.poisson(20, (3, n))
    probes = np.zeros((1, n), int)
    probes[0, :60] = 1
    protein = rng.integers(0, 5000, (2, n))
    m = sp.csc_matrix(np.vstack([genes, protein, probes]).astype(np.int32))
    names = GENES + PROTEINS + ["NegControlProbe_1"]
    types = ["Gene Expression"] * 3 + ["Protein Expression"] * 2 + ["Negative Control Probe"]
    with h5py.File(root / "cell_feature_matrix.h5", "w") as f:
        f.attrs["protein_scaling_factor"] = 10
        g = f.create_group("matrix")
        for k, v in (("data", m.data), ("indices", m.indices), ("indptr", m.indptr), ("shape", m.shape),
                     ("barcodes", np.array(ids, "S"))):
            g.create_dataset(k, data=v)
        for k, v in (("id", [f"id{i}" for i in range(6)]), ("name", names), ("feature_type", types)):
            g.create_dataset(f"features/{k}", data=np.array(v, "S"))
    pd.DataFrame({"cell_id": ids, "x_centroid": rng.uniform(0, 500, n), "y_centroid": rng.uniform(0, 500, n),
                  "cell_area": 50.0, "nucleus_count": 1, "segmentation_method": "Segmented by interior stain (18S)"}
                 ).to_parquet(root / "cells.parquet")
    (root / "experiment.xenium").write_text(json.dumps(
        {"analysis_sw_version": "xenium-4.0.1.0", "pixel_size": 0.2125, "num_cells": n, "num_protein_targets": 2}))
    pd.DataFrame({"Barcode": ids, "Cluster": 1}).to_csv(
        root / "analysis/clustering/gene_expression_graphclust/clusters.csv", index=False)
    pd.DataFrame({"Barcode": ids, "Cluster": [1, 2] * (n // 2)}).to_csv(
        root / "analysis/clustering/protein_expression_kmeans_2_clusters/clusters.csv", index=False)
    (root / "morphology.ome.tif").write_bytes(b"an image that is not unpacked")
    return root, genes, protein


def test_xenium_protein_is_an_intensity_not_a_count(bundle):
    root, genes, protein = bundle
    t, raw = read(root, genes="CD3E")
    assert np.allclose(t.frame["cells: CD3E mean"], protein[0] / 10)
    assert np.allclose(t.frame["cells: PanCK mean"], protein[1] / 10)
    assert np.array_equal(t.frame["rna: CD3E counts"], genes[1])          # the gene, not the protein of that name
    d = t.dictionary.set_index("column").loc["cells: CD3E mean"]
    assert (d["kind"], d["marker"], d["stat"]) == ("intensity", "CD3E", "mean")      # what the typing step looks for
    f = raw.expression["features"]
    assert list(f["name"]) == [*GENES, "NegControlProbe_1"] and "Protein Expression" not in set(f["type"])
    assert np.array_equal(raw.expression["matrix"].toarray()[:, :3], genes.T)
    assert set(t.frame["cells: segmentation method"]) == {"Segmented by interior stain (18S)"}


def test_xenium_protein_does_not_dilute_qc(bundle):
    root, genes, _ = bundle
    m = qc(root)["metrics"]
    assert m["negative_control_probe_rate"] == pytest.approx(60 / (genes.sum() + 60))
    assert m["proteins"] == 2 and m["genes"] == 3


def test_xenium_protein_clusters(bundle):
    t, _ = read(bundle[0], cell_type="protein_kmeans_2")
    assert t.frame["cell_type"].tolist() == ["1", "2"] * 75
    assert set(t.frame["cell_type_source"]) == {"xenium:protein_kmeans_2"}


@pytest.mark.parametrize("top", ["", "S-0001/outs/"])
def test_xenium_zip_equals_folder(bundle, tmp_path, top):
    root = bundle[0]
    z = zipped(root, tmp_path / "b.zip", top)
    a, ra = read(root)
    b, rb = read(z)
    pd.testing.assert_frame_equal(a.frame, b.frame)
    assert (ra.expression["matrix"] != rb.expression["matrix"]).nnz == 0
    assert qc(z)["metrics"] == qc(root)["metrics"] and summary(z) == summary(root)
    assert b.napari == str(z)


def test_a_damaged_zip_is_reported(bundle, tmp_path):
    z = zipped(bundle[0], tmp_path / "b.zip")
    z.write_bytes(z.read_bytes()[:-400])                 # an interrupted download
    from metaatlas.io import adapters
    for name in ("xenium", "10x-matrix"):
        with pytest.raises(AdapterError, match="damaged or incomplete"):
            adapters()[name].read(z, {})


# ---- Cell Ranger matrices ------------------------------------------------------------------


def write_mex(folder, counts, names, types=None, suffix="", barcodes=None, compress=True):
    """counts: cells × features."""
    folder.mkdir(parents=True, exist_ok=True)
    barcodes = barcodes or [f"{barcode(i)}-1" for i in range(len(counts))]
    op, gz = (gzip.open, ".gz") if compress else (open, "")
    with op(folder / f"matrix{suffix}.mtx{gz}", "wb") as f:
        mmwrite(f, sp.coo_matrix(counts.T), field="integer")
    with op(folder / f"features{suffix}.tsv{gz}", "wt") as f:
        f.writelines(f"ENSG{i}\t{n}\t{t}\n" for i, (n, t) in
                     enumerate(zip(names, types or ["Gene Expression"] * len(names), strict=True)))
    with op(folder / f"barcodes{suffix}.tsv{gz}", "wt") as f:
        f.writelines(f"{b}\n" for b in barcodes)
    return barcodes


@pytest.fixture
def counts():
    return np.random.default_rng(5).poisson(2, (40, 5)), ["LRP2", "TBCE", "NA", "MT-CO1", "TBCE"]


@pytest.mark.parametrize("suffix,compress", [("", True), ("-v2", True), ("", False)])
@pytest.mark.parametrize("packed", [True, False])
def test_10x_matrix(tmp_path, counts, suffix, compress, packed):
    x, names = counts
    bc = write_mex(tmp_path / "m", x, names, suffix=suffix, compress=compress)
    path = zipped(tmp_path / "m", tmp_path / "expression_matrix.zip") if packed else tmp_path / "m"
    assert adapter_for(path).name == "10x-matrix"
    t, raw = read(path, genes="LRP2;NOPE")
    assert t.frame["cells: barcode"].tolist() == bc
    assert np.array_equal(raw.expression["matrix"].toarray(), x)
    assert raw.expression["features"]["name"].tolist() == names          # the symbol NA is not a missing value
    assert np.array_equal(t.frame["cells: total_counts"], x.sum(1))
    assert np.array_equal(t.frame["cells: n_genes"], (x > 0).sum(1))
    assert np.allclose(t.frame["cells: pct_counts_mt"], 100 * x[:, 3] / x.sum(1))
    assert np.array_equal(t.frame["rna: LRP2 counts"], x[:, 0]) and "rna: NOPE counts" not in t.frame
    assert t.frame["cell_type"].isna().all() and any("no cell types" in n for n in t.notes)


def test_multiome_peaks_are_left_out(tmp_path, counts):
    x, names = counts
    write_mex(tmp_path / "m", x, names, ["Gene Expression", "Gene Expression", "Peaks", "Gene Expression", "Peaks"])
    t, raw = read(tmp_path / "m")
    assert np.array_equal(raw.expression["matrix"].toarray(), x[:, [0, 1, 3]])
    assert np.array_equal(t.frame["cells: total_counts"], x[:, [0, 1, 3]].sum(1))
    assert "left out: 2 Peaks" in t.notes


def test_old_genes_table_and_several_matrices(tmp_path, counts):
    x, names = counts
    write_mex(tmp_path / "m", x, names, compress=False)
    f = tmp_path / "m" / "features.tsv"
    (tmp_path / "m" / "genes.tsv").write_text("".join("\t".join(ln.split("\t")[:2]) + "\n" for ln in f.open()))
    f.unlink()
    assert read(tmp_path / "m")[1].expression["features"]["type"].eq("Gene Expression").all()
    write_mex(tmp_path / "m", x[:10], names, suffix="-v2")
    with pytest.raises(AdapterError, match="several matrices"):
        read(tmp_path / "m")
    assert len(read(tmp_path / "m", matrix="matrix-v2.mtx.gz")[0].frame) == 10


def test_10x_filters_damaged_cells_only_when_asked(tmp_path):
    x = np.array([[5, 5, 1], [5, 5, 90], [1, 0, 0], [0, 0, 0]])
    write_mex(tmp_path / "m", x, ["A", "B", "MT-CO1"])
    t, _ = read(tmp_path / "m")
    assert len(t.frame) == 4 and any("25% of barcodes" in n for n in t.notes)
    t, raw = read(tmp_path / "m", min_genes=2, max_pct_mt=50)
    assert t.frame["cells: total_counts"].tolist() == [11] and raw.expression["matrix"].toarray().tolist() == [[5, 5, 1]]
    assert raw.expression["cell_ids"] == t.frame["cells: barcode"].tolist()
    with pytest.raises(AdapterError, match="no barcode passes"):
        read(tmp_path / "m", min_genes=50)


def test_repeated_gene_symbols_are_told_apart_in_the_store(tmp_path, counts):
    x, names = counts
    names = [*names[:3], "TBCE.1", "TBCE"]              # TBCE.1 is already another gene
    es = ExpressionStore(tmp_path)
    es.write("d", sp.csr_matrix(x), pd.DataFrame({"id": list("abcde"), "name": names, "type": "Gene Expression"}),
             range(40))
    assert es.features("d")["name"].tolist() == ["LRP2", "TBCE", "NA", "TBCE.1", "TBCE.2"]
    pb = es.pseudobulk(pd.DataFrame({"dataset_id": "d", "row": range(40), "unit": "u", "cell_type": "T"}))
    assert pb.set_index("gene").loc["TBCE", ["counts", "n_cells"]].tolist() == [x[:, 1].sum(), 40]


# ---- published labels ----------------------------------------------------------------------


def test_published_labels(tmp_path, counts):
    x, names = counts
    write_mex(tmp_path / "m", x, names)
    # as R's write.table does it: the row names have no column name; two donors share barcodes
    rows = [(f"AKI1_{barcode(i)}-1", "p1", "PT" if i % 2 else "TAL") for i in range(30)]
    rows += [(f"CKD2_{barcode(i)}", "p2", "EC") for i in range(40)] + [(f"AKI1_{barcode(99)}-1", "p1", "PT")]
    f = tmp_path / "meta.txt.gz"
    with gzip.open(f, "wt") as fh:
        fh.write('"patient"\t"subclass.l1"\n' + "".join(f'"{a}"\t"{b}"\t"{c}"\n' for a, b, c in rows))
    t, _ = read(tmp_path / "m", labels={"file": str(f), "where": {"patient": "p1"}})
    assert types(t) == ["TAL", "PT"] * 15 + [None] * 10
    assert set(t.frame["cell_type_source"]) == {"10x-matrix:meta.txt.gz#subclass.l1"}
    assert any("30 of 40 cells have a type" in n and "1 of its 31" in n for n in t.notes)
    with pytest.raises(AdapterError, match="more than once"):
        read(tmp_path / "m", labels=str(f))
    with pytest.raises(AdapterError, match="no cell has patient = p3"):
        read(tmp_path / "m", labels={"file": str(f), "where": {"patient": "p3"}})
    with pytest.raises(AdapterError, match="no column 'x'"):
        read(tmp_path / "m", labels={"file": str(f), "column": "x"})


# ---- h5Seurat ------------------------------------------------------------------------------


@pytest.fixture
def seurat(tmp_path):
    n, genes = 30, ["LRP2", "UMOD", "CD3E"]
    x = np.random.default_rng(7).poisson(1.5, (n, 3))
    x[4] = 0                                            # a cell without counts
    m = sp.csr_matrix(x.astype(float))
    p = tmp_path / "atlas.h5Seurat"
    s = h5py.string_dtype()
    names = [f"L{i % 3}_{barcode(i)}-1" for i in range(n)]
    with h5py.File(p, "w") as f:
        f.attrs["active.assay"] = np.array(["RNA"], s)
        f.create_dataset("cell.names", data=np.array(names, object), dtype=s)
        a = f.create_group("assays/RNA")
        a.create_dataset("features", data=np.array(genes, object), dtype=s)
        for k in ("data", "indices", "indptr"):
            a.create_dataset(f"counts/{k}", data=getattr(m, k))
        a["counts"].attrs["dims"] = [3, n]
        md = f.create_group("meta.data")
        md.attrs["_index"] = np.array(["_index"], s)
        md.attrs["colnames"] = np.array(["patient", "subclass.l1", "nCount_RNA", "percent.mt", "score"], s)
        md.create_dataset("_index", data=np.array(names, object), dtype=s)
        md.create_dataset("patient", data=np.array([f"p{i % 3}" for i in range(n)], object), dtype=s)
        codes = np.arange(n) % 2 + 1
        codes[6] = -2147483648                          # R's NA
        md.create_dataset("subclass.l1/levels", data=np.array(["PT", "TAL"], object), dtype=s)
        md.create_dataset("subclass.l1/values", data=codes.astype("int32"))
        md.create_dataset("nCount_RNA", data=x.sum(1).astype(float))
        md.create_dataset("percent.mt", data=np.linspace(0, 5, n))
        md.create_dataset("score", data=np.arange(n, dtype="int32"))
        f.create_dataset("reductions/umap/cell.embeddings", data=np.vstack([np.arange(n), -np.arange(n)]).astype(float))
        f.create_dataset("reductions/sketch/cell.embeddings", data=np.zeros((2, 5)))      # of some cells only
    return p, x, names


@pytest.mark.parametrize("donors", [["p1"], ["p0", "p1"], None])
def test_h5seurat(seurat, donors):
    p, x, names = seurat
    rows = [i for i in range(30) if donors is None or f"p{i % 3}" in donors]
    t, raw = read(p, genes="UMOD", confidence="score", **({"where": {"patient": donors}} if donors else {}))
    assert t.frame["cells: barcode"].tolist() == [names[i] for i in rows]
    assert np.array_equal(raw.expression["matrix"].toarray(), x[rows])
    assert types(t) == [None if i == 6 else ["PT", "TAL"][i % 2] for i in rows]
    assert np.array_equal(t.frame["confidence"], rows)
    assert np.array_equal(t.frame["cells: total_counts"], x[rows].sum(1))
    assert np.array_equal(t.frame["rna: UMOD counts"], x[rows, 1])
    assert set(raw.expression["embeddings"]) == {"umap"}
    assert np.array_equal(raw.expression["embeddings"]["umap"], np.column_stack([rows, np.negative(rows)]))
    assert any("3 different values of patient" in n for n in t.notes) == (donors is None)


def test_h5seurat_ontology_terms_stay_with_their_annotation(seurat):
    p, *_ = seurat
    with h5py.File(p, "a") as f:
        md, s = f["meta.data"], h5py.string_dtype()
        for k, v in (("cell_type", "proximal tubule cell"), ("cell_type_ontology_term_id", "CL:0002306")):
            md.create_dataset(k, data=np.array([v] * 30, object), dtype=s)
        md.attrs["colnames"] = np.array([*md.attrs["colnames"], "cell_type", "cell_type_ontology_term_id"], s)
    assert set(read(p)[0].frame["cell_type_cl"]) == {"CL:0002306"}
    assert read(p, cell_type="subclass.l1")[0].frame["cell_type_cl"].isna().all()


def test_h5seurat_errors(seurat, tmp_path):
    p, *_ = seurat
    with pytest.raises(AdapterError, match="no column 'donor'.*patient"):
        read(p, where={"donor": "p1"})
    with pytest.raises(AdapterError, match="no cell has patient = p9"):
        read(p, where={"patient": "p9"})
    with pytest.raises(AdapterError, match="no assay 'SCT'"):
        read(p, assay="SCT")
    cut = tmp_path / "cut.h5Seurat"
    cut.write_bytes(p.read_bytes()[:3000])
    with pytest.raises(AdapterError, match="damaged or incomplete"):
        read(cut)


# ---- through the catalogue -----------------------------------------------------------------


def test_manifest_to_store(tmp_path, new_catalog, bundle, counts, seurat):
    man = tmp_path / "manifest"
    man.mkdir()
    x, names = counts
    write_mex(tmp_path / "m", x, names)
    zipped(tmp_path / "m", man / "matrix.zip")
    zipped(bundle[0], man / "xenium.zip")
    shutil.copy(seurat[0], man / "atlas.h5Seurat")
    sheets = {
        "atlas": "id,name\nk,K\n",
        "donors": "id\np1\np2\n",
        "specimens": "id,donor,type\nS1,p1,biopsy\nS2,p2,biopsy\n",
        "datasets": "id,specimen,modality\nsc,S1,scrnaseq\nxe,S1,xenium\nsn1,S1,snrnaseq\nsn2,S2,snrnaseq\nvi,S1,visium\n",
        "files": "dataset,path,role,format\nsc,matrix.zip,omics,10x-matrix\nxe,xenium.zip,omics,xenium\n"
                 "sn1,atlas.h5Seurat,omics,h5seurat\nsn2,atlas.h5Seurat,omics,h5seurat\nvi,matrix.zip,omics,10x-matrix\n"}
    for k, v in sheets.items():
        (man / f"{k}.csv").write_text(v)
    cat = new_catalog()
    rep = cat.import_manifest(man)
    assert rep.ok, rep.errors
    assert next(f for f in cat.records("file") if f["dataset"] == "xe")["xenium"]["num_protein_targets"] == 2
    store = ObjectStore.of(cat)
    res = {r.dataset: r for r in store.ingest(cat, ["sc", "xe", "vi"])}
    assert res["sc"].status == res["xe"].status == "written"
    assert res["vi"].status == "failed" and "without positions" in res["vi"].message
    for ds, donor in (("sn1", "p1"), ("sn2", "p2")):
        assert store.ingest(cat, [ds], {"where": {"patient": donor}})[0].rows == 10
    assert {"cells: CD3E mean", "cells: PanCK mean"} <= set(store.read("xe").columns)
    es = ExpressionStore.of(cat)
    assert es.embeddings("sn1") == ["umap"] and es.measured("xe") == set(GENES)
    assert set(store.read("sn2")["cells: barcode"]).isdisjoint(store.read("sn1")["cells: barcode"])
