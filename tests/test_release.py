"""Data releases (E1.11): missing and retired records, the per-dataset release diff, the
Xenium bundle summary, and the data releases an experiment states."""
import shutil

import pandas as pd
import pytest

from metaatlas.cli import main

pytest.importorskip("h5py")

from metaatlas.vv.synth import xenium as sx  # noqa: E402


@pytest.fixture
def s4(atlas, tmp_path):
    folder = tmp_path / "s4"
    shutil.copytree(atlas, folder)
    sx.add(folder)
    return folder


def _drop_rows(man, sheet, col, value):
    df = pd.read_csv(man / f"{sheet}.csv", dtype=str, keep_default_na=False)
    df[df[col] != value].to_csv(man / f"{sheet}.csv", index=False)


def test_bundle_summary_is_stored(s4, new_catalog):
    cat = new_catalog(s4 / "rrid_cache.tsv")
    assert cat.import_manifest(s4 / "manifest").ok
    t = pd.read_csv(s4 / "truth" / "xenium.csv").set_index("dataset")
    for f in (f for f in cat.records("file") if f.get("format") == "xenium"):
        x = f["xenium"]
        assert x["cells"] == t.loc[f["dataset"], "cells"] and x["layout"] == t.loc[f["dataset"], "layout"]
        assert x["software"].startswith("xenium-") and x["annotation"]["graphclust"]["clusters"] >= 2
    other = [f for f in cat.records("file") if f.get("format") != "xenium"]
    assert other and not any("xenium" in f for f in other)


def test_missing_records_and_retiring(s4, new_catalog):
    cat = new_catalog(s4 / "rrid_cache.tsv")
    assert cat.import_manifest(s4 / "manifest").ok
    cat.freeze("synthetic-kidney", "r1")
    man = s4 / "manifest"
    ds = pd.read_csv(s4 / "truth" / "xenium.csv")["dataset"].iloc[-1]
    _drop_rows(man, "datasets", "id", ds)
    _drop_rows(man, "files", "dataset", ds)
    r = cat.import_manifest(man, dry_run=True, retire_missing=True)
    assert r.retired == {"dataset": 1, "file": 1} and not r.written
    assert ds in [d["id"] for d in cat.records("dataset")]
    r = cat.import_manifest(man)
    assert r.missing["dataset"] == [ds] and not r.retired and "--retire-missing" in r.summary()
    r = cat.import_manifest(man, retire_missing=True)
    assert r.ok and r.retired == {"dataset": 1, "file": 1} and "retired 2" in r.summary()
    assert ds not in [d["id"] for d in cat.records("dataset")]
    cat.freeze("synthetic-kidney", "r2")
    dd = cat.dataset_diff("r1", "r2")
    assert list(dd["dataset"]) == [ds] and list(dd["change"]) == ["removed"]


def test_retired_record_can_return(s4, new_catalog, tmp_path):
    cat = new_catalog(s4 / "rrid_cache.tsv")
    original = tmp_path / "original"
    shutil.copytree(s4 / "manifest", original)
    assert cat.import_manifest(s4 / "manifest").ok
    man = s4 / "manifest"
    ds = pd.read_csv(s4 / "truth" / "xenium.csv")["dataset"].iloc[0]
    _drop_rows(man, "datasets", "id", ds)
    _drop_rows(man, "files", "dataset", ds)
    assert cat.import_manifest(man, retire_missing=True).retired["dataset"] == 1
    for sheet in ("datasets.csv", "files.csv"):
        shutil.copy(original / sheet, man / sheet)
    r = cat.import_manifest(man)
    assert r.ok and r.created.get("dataset") == 1
    h = cat.history("dataset", ds)
    assert [x["version"] for x in h] == [1, 2, 3] and h[1]["data"]["retired"] and h[2]["is_current"]


def test_retiring_a_referenced_record_is_refused(s4, new_catalog):
    cat = new_catalog(s4 / "rrid_cache.tsv")
    assert cat.import_manifest(s4 / "manifest").ok
    man = s4 / "manifest"
    # a panel left out of the manifest while its datasets stay
    _drop_rows(man, "panels", "id", "XEN-V1-KIDNEY")
    r = cat.import_manifest(man, retire_missing=True)
    assert not r.ok and any(i.code == "retired_still_referenced" for i in r.issues)
    assert "XEN-V1-KIDNEY" in [p["id"] for p in cat.records("panel")]


def test_new_release_and_cli(s4, tmp_path, capsys):
    store = tmp_path / "store"
    store.mkdir()
    shutil.copy(s4 / "rrid_cache.tsv", store)
    assert main(["import", str(store), str(s4 / "manifest")]) == 0
    assert main(["release", "freeze", str(store), "synthetic-kidney", "r1"]) == 0
    info = sx.new_release(s4)
    capsys.readouterr()
    assert main(["import", str(store), str(s4 / "manifest")]) == 0
    assert "not in the manifest" in capsys.readouterr().out
    assert main(["import", str(store), str(s4 / "manifest"), "--retire-missing"]) == 0
    assert "retired" in capsys.readouterr().out
    assert main(["release", "freeze", str(store), "synthetic-kidney", "r2"]) == 0
    out = tmp_path / "diff.csv"
    assert main(["release", "diff", str(store), "r1", "r2", "--datasets", "--csv", str(out)]) == 0
    dd = pd.read_csv(out).set_index("dataset")
    assert set(dd.index) == {info["reprocessed"], info["removed"]}
    row = dd.loc[info["reprocessed"]]
    assert row["software_b"] == sx.NEW_SOFTWARE and row["cells_b"] == info["cells_after"]
    assert row["source_release_a"] == sx.RELEASE and row["source_release_b"] == sx.NEW_RELEASE
