"""Extension E2, the Visium step: the Space Ranger adapter (both position layouts, the MEX
matrix, `spots: all`), the spot map and image endpoints, the plot specification's image mark
and true-size spots, the desktop view-model and IBIF napari (E2.4, E2.7, E2.8)."""
import gzip
import json
import shutil

import numpy as np
import pandas as pd
import pytest

from metaatlas.gui import mplrender, plotspec
from metaatlas.io import AdapterError
from metaatlas.io.visium import Outs, VisiumAdapter
from metaatlas.objects import ObjectStore
from metaatlas.service import LocalService, ServiceError

pytest.importorskip("h5py")
pytest.importorskip("PIL")

from metaatlas.vv.checks.visium import _FakeViewer, _h5_gene  # noqa: E402
from metaatlas.vv.synth import visium as sv  # noqa: E402


@pytest.fixture(scope="module")
def s3b(atlas, tmp_path_factory):
    folder = tmp_path_factory.mktemp("s3b")
    shutil.copytree(atlas, folder, dirs_exist_ok=True)
    info = sv.add(folder)
    return folder, info


@pytest.fixture
def s3b_cat(s3b, new_catalog):
    folder, info = s3b
    cat = new_catalog(folder / "rrid_cache.tsv")
    rep = cat.import_manifest(folder / "manifest")
    assert rep.ok, rep.errors
    vs = sorted(d["id"] for d in cat.records("dataset") if d["modality"] == "visium")
    res = ObjectStore.of(cat).ingest(cat, vs)
    assert all(r.status == "written" for r in res), [r.message for r in res if r.status != "written"]
    return folder, cat, vs


def _outs(folder, ds):
    return folder / "manifest" / "data" / "visium" / ds


def _truth(folder, ds):
    return pd.read_csv(folder / "truth" / "visium" / f"{ds}.spots.csv")


# ---- the adapter --------------------------------------------------------------------------


@pytest.mark.parametrize("layout", ["sr1", "sr2"])
def test_adapter_reads_both_layouts(s3b, layout):
    folder, info = s3b
    per = pd.read_csv(folder / "truth" / "visium.csv")
    ds = per[per["layout"] == layout]["dataset"].iloc[0]
    raw = VisiumAdapter().read(_outs(folder, ds), {})
    t = _truth(folder, ds)
    under = t[t["in_tissue"] == 1].set_index("barcode")
    f = raw.frame.set_index("barcode").loc[under.index]
    assert len(raw.frame) == len(under)
    assert np.allclose(f["_x"] - sv.OFFSET_UM, under["x_um"], atol=1e-3)
    assert np.allclose(f["_y"] - sv.OFFSET_UM, under["y_um"], atol=1e-3)
    assert np.allclose(f["spot_diameter"], sv.SPOT_UM)
    assert raw.source == "visium:graphclust"
    # the clusters are the majority niche, numbered from 1
    names = list(sv.sn.NICHES)
    assert (f["_cell_type"].astype(int) == under["niche"].map(lambda n: names.index(n) + 1)).all()
    # counts: the QC totals are the matrix's row sums; a gene equals h5py's reading
    h = _h5_gene(_outs(folder, ds) / "filtered_feature_bc_matrix.h5", "HAVCR1")
    j = list(raw.expression["features"]["name"]).index("HAVCR1")
    got = pd.Series(np.asarray(raw.expression["matrix"][:, j].todense()).ravel(), index=raw.frame["barcode"])
    assert np.array_equal(got.loc[under.index].to_numpy(), h.loc[under.index].to_numpy())
    assert np.array_equal(f["qc:total_counts"].to_numpy(), np.asarray(raw.expression["matrix"].sum(1)).ravel()[
        raw.frame.reset_index().set_index("barcode").loc[under.index, "index"].to_numpy()])
    geo = raw.napari["visium"]
    assert geo["microns_per_pixel"] == pytest.approx(sv.MPP)
    hi = geo["images"]["hires"]
    assert (hi["width"], hi["height"]) == (sv.HIRES_PX, sv.HIRES_PX)
    assert hi["um_per_px"] == pytest.approx(sv.MPP / info["scalefactors"]["hires"])
    assert hi["extent_um"][0] == pytest.approx(-hi["um_per_px"] / 2)        # pixel 0's centre at 0


def test_adapter_all_spots_and_mex(s3b, tmp_path):
    folder, _ = s3b
    ds = pd.read_csv(folder / "truth" / "visium.csv")["dataset"].iloc[0]
    src = _outs(folder, ds)
    raw_all = VisiumAdapter().read(src, {"spots": "all"})
    t = _truth(folder, ds)
    assert len(raw_all.frame) == len(t)
    off = raw_all.frame["in_tissue"] == 0
    assert off.any() and (raw_all.frame.loc[off, "qc:total_counts"] == 0).all()
    with pytest.raises(AdapterError, match="spots"):
        VisiumAdapter().read(src, {"spots": "some"})
    # the MEX folder instead of the .h5
    import scipy.io
    import scipy.sparse as sp

    from metaatlas.io.xenium import read_10x_matrix
    m, feats, bcs = read_10x_matrix(src / "filtered_feature_bc_matrix.h5", src / "x", ds)
    dst = tmp_path / "outs"
    shutil.copytree(src, dst)
    (dst / "filtered_feature_bc_matrix.h5").unlink()
    mex = dst / "filtered_feature_bc_matrix"
    mex.mkdir()
    import io
    buf = io.BytesIO()
    scipy.io.mmwrite(buf, sp.coo_matrix(m.T))
    (mex / "matrix.mtx.gz").write_bytes(gzip.compress(buf.getvalue()))
    feats.to_csv(mex / "features.tsv.gz", sep="\t", header=False, index=False, compression="gzip")
    pd.Series(bcs).to_csv(mex / "barcodes.tsv.gz", sep="\t", header=False, index=False, compression="gzip")
    a, b = VisiumAdapter().read(src, {}), VisiumAdapter().read(dst, {})
    assert (a.expression["matrix"] != b.expression["matrix"]).nnz == 0
    assert list(a.frame["barcode"]) == list(b.frame["barcode"])


def test_adapter_options_and_errors(s3b, tmp_path):
    folder, _ = s3b
    ds = pd.read_csv(folder / "truth" / "visium.csv")["dataset"].iloc[0]
    src = _outs(folder, ds)
    raw = VisiumAdapter().read(src, {"microns_per_pixel": 1.0, "cell_type": "none", "genes": "HAVCR1; NOPE"})
    assert raw.napari["visium"]["spot_diameter_um"] == pytest.approx(sv.SPOT_UM / sv.MPP)   # 110 px × 1 µm
    assert "_cell_type" not in raw.frame and "expr:HAVCR1" in raw.frame
    assert any("NOPE" in n for n in raw.notes)
    with pytest.raises(AdapterError, match="annotation"):
        VisiumAdapter().read(src, {"cell_type": "kmeans_7"})
    assert VisiumAdapter().detect(src) and not VisiumAdapter().detect(tmp_path)
    bad = tmp_path / "bad"
    shutil.copytree(src, bad)
    (bad / "spatial" / "scalefactors_json.json").write_text(json.dumps({"tissue_hires_scalef": 0.1}))
    with pytest.raises(AdapterError, match="spot_diameter_fullres"):
        Outs.open(bad)
    shutil.rmtree(bad / "spatial")
    with pytest.raises(AdapterError, match="not a Space Ranger output"):
        Outs.open(bad)


# ---- service, plot specification, view-model and napari ---------------------------------------


def test_spot_map_and_image_endpoints(s3b_cat):
    folder, cat, vs = s3b_cat
    svc = LocalService(cat)
    d = vs[0]
    r = svc.dataset_spots(d)
    t = _truth(folder, d)
    assert r["spots"] == int((t["in_tissue"] == 1).sum()) and r["spot_diameter_um"] == pytest.approx(55.0)
    assert r["image"]["res"] == "lowres" and not plotspec.problems(r["spec"])
    assert r["spec"]["usermeta"]["spots"] == {"diameter": 55.0}
    assert r["spec"]["layer"][0]["mark"]["type"] == "image"
    g = svc.dataset_spots(d, color="gene:HAVCR1", res="none")
    assert g["kind"] == "quantitative" and g["image"] is None and len(g["spec"]["layer"]) == 1
    with pytest.raises(ServiceError) as e:
        svc.dataset_spots(d, color="gene:NOT-A-GENE")
    assert e.value.status == 404
    other = next(x["id"] for x in cat.records("dataset") if x["modality"] != "visium")
    with pytest.raises(ServiceError) as e:
        svc.dataset_spots(other)
    assert e.value.status == 404
    # a tile: cropped in µm, downsampled, with its extent
    full = svc.dataset_image(d, "hires")
    u = full["um_per_px"]
    assert (full["width"], full["height"]) == (sv.HIRES_PX, sv.HIRES_PX)
    tile = svc.dataset_image(d, "hires", x0=400.0, x1=600.0, y0=400.0, y1=600.0, max_px=64)
    assert max(tile["width"], tile["height"]) <= 64
    assert tile["extent_um"][0] == pytest.approx(400.0, abs=u) and tile["extent_um"][1] == pytest.approx(600.0, abs=u)
    with pytest.raises(ServiceError) as e:
        svc.dataset_image(d, "hires", x0=5e4, x1=6e4)
    assert e.value.status == 400
    with pytest.raises(ServiceError) as e:
        svc.dataset_image(d, "nope")
    assert e.value.status == 404


def test_spot_map_drawn_at_true_size(s3b_cat, tmp_path):
    from matplotlib.collections import EllipseCollection
    from matplotlib.figure import Figure
    _, cat, vs = s3b_cat
    r = LocalService(cat).dataset_spots(vs[0])
    fig = Figure(figsize=(4, 4))
    dr = mplrender.draw(r["spec"], fig)
    ell = next(a for a, _ in dr.hits if isinstance(a, EllipseCollection))
    assert np.allclose(np.asarray(ell._widths) * 2, 55.0)
    assert len(dr.ax.get_images()) == 1
    lo, hi = dr.ax.get_ylim()
    assert lo > hi                                   # y grows downwards, as in the image
    assert dr.row(ell, 0)["barcode"] == r["rows"][0]["barcode"]
    assert mplrender.save(r["spec"], tmp_path / "spots.png").exists()


def test_plotspec_image_mark_rules():
    ok = plotspec.spot_map([{"barcode": "a", "x": 1.0, "y": 2.0, "value": "1"}], 55.0,
                           image={"url": "data:image/png;base64,AAAA", "extent_um": [0, 10, 0, 10]})
    assert not plotspec.problems(ok)
    bad = json.loads(json.dumps(ok))
    del bad["layer"][0]["encoding"]["url"]
    assert any("image needs" in p for p in plotspec.problems(bad))
    bad = json.loads(json.dumps(ok))
    bad["usermeta"]["spots"] = {"diameter": -1}
    assert any("usermeta.spots" in p for p in plotspec.problems(bad))
    with pytest.raises(ValueError):
        mplrender.image_array("https://example.org/x.png")


def test_view_model_and_napari(s3b_cat):
    from metaatlas.gui import napari_bridge
    from metaatlas.gui.viewmodels import DatasetsVM
    folder, cat, vs = s3b_cat
    m = DatasetsVM(LocalService(cat))
    m.open(vs[0])
    assert m.is_visium and m.is_spatial and m.spatial["spots"] > 0 and m.spatial["image"]["res"] == "lowres"
    m.colour_by("gene:HAVCR1", image_res="hires")
    assert m.spatial["kind"] == "quantitative" and m.spatial["image"]["res"] == "hires"
    req = m.napari_request()
    assert req["visium"]["spot_diameter_um"] == pytest.approx(55.0)
    v = _FakeViewer()
    added = napari_bridge.open_dataset(v, req, objects=ObjectStore.of(cat).read(vs[0]))
    assert len(added) == 2
    img = next(ly for ly in v.layers if ly.kw["kind"] == "image")
    pts = next(ly for ly in v.layers if ly.kw["kind"] == "points")
    assert img.kw["rgb"] and img.data.shape[:2] == (sv.HIRES_PX, sv.HIRES_PX)
    assert pts.kw["size"] == pytest.approx(55.0)
    # a spot's µm position is its Space Ranger pixel on the hires image, through the layer's scale
    t = _truth(folder, vs[0])
    t = t[t["in_tissue"] == 1]
    info = json.loads((folder / "truth" / "visium.json").read_text())
    u = img.kw["scale"][0]
    assert np.allclose(np.sort(np.asarray(pts.data)[:, 1] / u),
                       np.sort(t["pxl_col_in_fullres"].to_numpy() * info["scalefactors"]["hires"]), atol=1e-6)


# ---- deconvolution (E2.5) -----------------------------------------------------------------------


def _deconv_csv(folder, ds, which="perfect"):
    return folder / "manifest" / "data" / "visium-deconvolution" / f"{ds}.{which}.csv"


def test_deconvolution_import_checks(s3b_cat, tmp_path):
    from metaatlas.deconvolution import DeconvolutionError, DeconvolutionStore, read_table
    folder, cat, vs = s3b_cat
    st = DeconvolutionStore.of(cat)
    m = st.import_table(cat, vs[0], _deconv_csv(folder, vs[0]), "synthetic", "perfect")
    assert m["kind"] == "proportions" and m["key"] == "synthetic@perfect" and len(m["types"]) == 6
    assert m["source"]["sha256"] and m["spots"] >= m["rows"]
    with pytest.raises(DeconvolutionError, match="already has"):
        st.import_table(cat, vs[0], _deconv_csv(folder, vs[0]), "synthetic", "perfect")
    m2 = st.import_table(cat, vs[0], _deconv_csv(folder, vs[0]), "synthetic", "perfect", replace=True)
    assert len(m2["history"]) == 1
    p = st.proportions(vs[0], "synthetic@perfect")
    assert np.allclose(p.drop(columns="barcode").sum(1), 1)
    t = read_table(_deconv_csv(folder, vs[0]))
    for bad, why in ((t.assign(PT=-1.0), "negative"), (t.assign(PT=np.nan), "missing"),
                     (pd.concat([t, t.iloc[[0]]]), "twice"), (t.assign(PT="x"), "not numeric"),
                     (pd.concat([t, t.iloc[[0]].assign(barcode="NOPE")]), "not spots")):
        f = tmp_path / "bad.csv"
        bad.to_csv(f, index=False)
        with pytest.raises(DeconvolutionError, match=why):
            st.import_table(cat, vs[0], f, "synthetic", "bad", replace=True)
    for method in ("a/b", "a:b", ""):
        with pytest.raises(DeconvolutionError):
            st.import_table(cat, vs[0], _deconv_csv(folder, vs[0]), method, "perfect")
    with pytest.raises(DeconvolutionError, match="mapping names"):
        st.import_table(cat, vs[0], _deconv_csv(folder, vs[0]), "synthetic", "m", mapping={"Nope": None})


def test_deconvolution_cli_integration_and_spot_colours(s3b_cat, capsys):
    from metaatlas.cli import main
    from metaatlas.integrate import Integrations, IntegrationSpec
    from metaatlas.vv.synth.omics import HIERARCHY
    folder, cat, vs = s3b_cat
    if str(cat.url).startswith("sqlite"):          # the command line, on a store folder
        rc = main(["deconvolution", "import", str(cat.store_dir), "--folder", str(_deconv_csv(folder, vs[0]).parent),
                   "--suffix", ".noisy.csv", "--method", "synthetic", "--reference", "noisy"])
        assert rc == 0, capsys.readouterr().err
        assert capsys.readouterr().out.count("synthetic@noisy") == len(vs)
        assert main(["deconvolution", "list", str(cat.store_dir), vs[0]]) == 0
        assert "synthetic@noisy" in capsys.readouterr().out
    else:
        from metaatlas.deconvolution import DeconvolutionStore
        for d in vs:
            DeconvolutionStore.of(cat).import_table(cat, d, _deconv_csv(folder, d, "noisy"), "synthetic", "noisy")
    cat.freeze("synthetic-kidney", "r1")
    donors = pd.read_csv(folder / "truth" / "donors.csv")
    spec = IntegrationSpec(name="vis", release="r1", select={"cohorts": sorted(donors["cohort"].unique())},
                           modalities={"visium": ["visium"]}, hierarchy={"nodes": HIERARCHY, "mappings": []},
                           deconvolution={"visium": {"result": "synthetic@noisy"}})
    run = Integrations(cat).run(spec)
    long = pd.read_csv(f"{run['folder']}/proportions.csv")
    at2 = long[long["depth"] == 2]
    assert run["present"]["visium"] > 0
    assert np.allclose(at2.groupby("donor")["proportion"].sum(), 1)
    # the spot map: a type's proportion, or the dominant type
    svc = LocalService(cat)
    r = svc.dataset_spots(vs[0], color="deconv:synthetic@noisy:Podocyte", res="none")
    assert r["kind"] == "quantitative" and r["deconvolutions"][0]["key"] == "synthetic@noisy"
    d = svc.dataset_spots(vs[0], color="deconv:synthetic@noisy:dominant", res="none")
    assert d["kind"] == "nominal" and {x["value"] for x in d["rows"]} <= set(sv.TYPES) | {"(no row)"}
    with pytest.raises(ServiceError):
        svc.dataset_spots(vs[0], color="deconv:synthetic@noisy:Nope")
    # weight: total needs an abundance result
    bad = spec.model_copy(update={"name": "vis2", "deconvolution": {"visium": {"result": "synthetic@noisy",
                                                                                "weight": "total"}}})
    with pytest.raises(ValueError, match="abundance"):
        Integrations(cat).run(IntegrationSpec(**bad.model_dump()))
