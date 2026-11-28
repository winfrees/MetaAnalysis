"""Adapters, the normaliser and the object store."""
import json

import numpy as np
import pandas as pd
import pytest

from metaatlas.cli import main
from metaatlas.io import AdapterError, Column, RawTable, adapter_for
from metaatlas.io.normalize import CORE, normalize
from metaatlas.objects import ObjectStore
from metaatlas.vv.checks import Context
from metaatlas.vv.checks.io import _compare_objects, _truths, build, fixtures, ingest_all
from metaatlas.vv.synth.atlas import quick_spec


@pytest.fixture
def io_catalog(atlas, tmp_path):
    ctx = Context(truth=atlas, work=tmp_path, limits={}, spec=quick_spec())
    cat, files, have_omics = build(ctx, "t")
    yield cat, files, have_omics
    ctx.close()


@pytest.mark.req("VV-IO-01", "VV-IO-02")
def test_detection_without_a_format():
    f = fixtures()
    assert adapter_for(f / "ibif" / "nuclei.csv").name == "ibif-table"
    assert adapter_for(f / "ibif" / "all_objects.csv").name == "ibif-table"
    assert adapter_for(f / "ibif" / "sample.ibif").name == "ibif-workspace"
    assert adapter_for(f / "vtea" / "objects.csv").name == "vtea-table"
    assert adapter_for(f / "vtea" / "objects.parquet").name == "vtea-table"
    with pytest.raises(AdapterError):
        adapter_for(f / "vtea" / "objects.dictionary.csv")


def test_ingest_is_idempotent_and_tracks_changes(io_catalog):
    cat, files, _ = io_catalog
    store, first = ingest_all(cat, files)
    assert first["ibif-nuclei"].status == "written"
    again = store.ingest(cat, ["ibif-nuclei"], {"objects": "nuclei"})
    assert again[0].status == "unchanged"
    assert store.ingest(cat, ["ibif-nuclei"], {"objects": "nuclei"}, force=True)[0].status == "written"
    # a different option is a different table
    assert store.ingest(cat, ["ibif-nuclei"], {})[0].status == "written"
    assert "objects: CD68 mean" in store.read("ibif-nuclei").columns


def test_sql_across_datasets(io_catalog):
    cat, files, _ = io_catalog
    store, results = ingest_all(cat, files)
    written = {k for k, r in results.items() if r.status == "written"}
    con = store.connect(cat)
    counts = dict(con.sql("SELECT dataset_id, count(*) FROM objects GROUP BY 1").fetchall())
    assert set(counts) == written
    assert counts["ibif-nuclei"] == 18  # 9 nuclei × 2 time points
    joined = con.sql("SELECT o.dataset_id, d.modality FROM objects o JOIN datasets d ON o.dataset_id = d.id "
                     "WHERE o.dataset_id = 'vtea-csv' LIMIT 1").fetchall()
    assert joined == [("vtea-csv", "3d-cytometry")]
    markers = {r[0] for r in con.sql("SELECT DISTINCT marker FROM dictionary WHERE kind = 'intensity'").fetchall()}
    assert {"DAPI", "CD68", "CD3"} <= markers


def test_core_columns_first_and_features_sorted(io_catalog):
    cat, files, _ = io_catalog
    store, _ = ingest_all(cat, files)
    cols = list(store.read("ibif-joined").columns)
    assert cols[: len(CORE)] == CORE
    assert cols[len(CORE):] == sorted(cols[len(CORE):])


@pytest.mark.req("VV-IO-01")
def test_the_value_check_detects_a_wrong_value(io_catalog):
    """The comparison behind VV-IO-01 fails when a single value is off by 0.1%."""
    cat, files, _ = io_catalog
    store, _ = ingest_all(cat, files)
    frame = store.read("ibif-nuclei")
    nt, _ = _truths()
    assert all(ok for _, ok in _compare_objects(frame, nt, "nuclei"))
    frame.loc[3, "nuclei: CD68 mean"] *= 1.001
    bad = [q for q, ok in _compare_objects(frame, nt, "nuclei") if not ok]
    assert bad == ["nuclei: CD68 mean"]


def test_normalizer_rules():
    ds = {"id": "d", "voxel_z_um": 2.0, "voxel_y_um": 0.5, "voxel_x_um": 0.5}
    ch = [{"index": 0, "name": "DAPI", "marker": "DAPI"}, {"index": 1, "name": "x", "marker": "CD68"}]
    f = pd.DataFrame({"id": [1, 2], "z": [1, 2], "a": [10.0, 20.0], "b": [1.0, 2.0], "c": [5.0, 6.0]})
    raw = RawTable(f, {"id": Column("object_id"), "z": Column("centroid", axis="z", unit="px"),
                       "a": Column("feature", "cells", channel=1, stat="stddev", kind="intensity"),
                       "b": Column("feature", "cells", channel="nope", stat="mean", kind="intensity"),
                       "c": Column("feature", "cells", stat="diam", unit="px", kind="geometry")}, "cells", 3)
    out = normalize(raw, ds, ch, "test")
    assert list(out.frame["centroid_z_um"]) == [2.0, 4.0]
    assert "cells: CD68 std" in out.frame.columns          # stddev -> std, channel 1 -> CD68
    assert "cells: nope mean" in out.frame.columns          # unmatched channel keeps its name
    assert "cells: diam (px)" in out.frame.columns          # anisotropic px length kept in px
    d = out.dictionary.set_index("column")
    assert not d.loc["cells: nope mean", "mapped"] and d.loc["cells: CD68 std", "mapped"]
    assert any("no channel record" in n for n in out.notes)
    with pytest.raises(AdapterError, match="voxel"):
        normalize(raw, {"id": "d"}, ch, "test")
    dup = RawTable(f, {"a": Column("feature", "c", channel=1, stat="mean", kind="intensity"),
                       "b": Column("feature", "c", channel="x", stat="mean", kind="intensity")}, "c", 3)
    with pytest.raises(AdapterError, match="two columns"):
        normalize(dup, ds, ch, "test")
    repeated = RawTable(pd.DataFrame({"id": [1, 1]}), {"id": Column("object_id")}, "c", 3)
    with pytest.raises(AdapterError, match="unique"):
        normalize(repeated, ds, ch, "test")


def test_generic_adapter_needs_a_valid_map(io_catalog):
    cat, files, _ = io_catalog
    store = ObjectStore.of(cat)
    assert store.ingest(cat, ["generic-nm"], {}, adapter="table")[0].status == "failed"
    bad = {"columns": {"nope": {"role": "object_id"}}}
    r = store.ingest(cat, ["generic-nm"], bad, adapter="table")[0]
    assert r.status == "failed" and "nope" in r.message


def test_folder_files_are_checksummed(io_catalog):
    cat, files, _ = io_catalog
    ws = [f for f in cat.records("file") if f["dataset"] == "ibif-workspace"][0]
    assert ws["size"] > 0 and len(ws["sha256"]) == 64
    p = files / "ibif" / "sample.ibif" / "measurements" / "nuclei.csv"
    p.write_text(p.read_text(encoding="utf-8") + "\n")
    bad = [c for c in cat.verify_files() if c.status != "ok"]
    assert [c.key for c in bad] == ["ibif-workspace:ibif/sample.ibif"]


def test_cli_objects(io_catalog, capsys):
    cat, files, _ = io_catalog
    store = str(cat.store_dir)
    cat.close()
    assert main(["objects", "ingest", store, "ibif-nuclei", "--option", "objects=nuclei"]) == 0
    assert main(["objects", "ingest", store, "generic-nm"]) == 1   # needs a column map
    maps = json.loads((files / "maps.json").read_text(encoding="utf-8"))
    assert main(["objects", "ingest", store, "generic-nm", "--adapter", "table",
                 "--option", "columns=" + json.dumps(maps["nm"]), "--option", "ndim=3"]) == 0
    assert main(["objects", "list", store]) == 0
    assert main(["objects", "show", store, "ibif-nuclei", "--dictionary"]) == 0
    assert main(["objects", "sql", store, "SELECT count(*) AS n FROM objects"]) == 0
    assert main(["objects", "sql", store, "SELECT nope FROM objects"]) == 1
    out = capsys.readouterr().out
    assert "written" in out and "CD68" in out


def test_omics_adapters(io_catalog):
    cat, files, have_omics = io_catalog
    if not have_omics:
        pytest.skip("anndata not installed")
    store, results = ingest_all(cat, files)
    assert results["omics-h5ad"].status == "written" and results["omics-zarr"].status == "written"
    o = store.read("omics-h5ad")
    assert {"rna: CD68 expression", "cells: total_counts"} <= set(o.columns)
    assert o["cell_type_cl"].str.startswith("CL:").all()
    assert np.isfinite(o["centroid_x_um"]).all()



def test_fixtures_are_unchanged_by_the_suite(io_catalog):
    """build() works on a copy: the packaged fixtures are never modified."""
    assert not (fixtures() / "vtea" / "permuted.csv").exists()
