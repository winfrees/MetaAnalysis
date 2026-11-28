import shutil

from metaatlas.cli import main


def test_cli_round_trip(atlas, tmp_path, capsys):
    store = tmp_path / "store"
    man = tmp_path / "manifest"
    shutil.copytree(atlas / "manifest", man)
    assert main(["init", str(store)]) == 0
    shutil.copy(atlas / "rrid_cache.tsv", store / "rrid_cache.tsv")
    assert main(["check", str(store), str(man)]) == 0
    assert main(["import", str(store), str(man), "--issues", str(tmp_path / "issues.csv")]) == 0
    assert main(["query", str(store), "donor", "cov.egfr < 45"]) == 0
    assert main(["datasets", str(store), "modality == 'visium'", "--csv", str(tmp_path / "v.csv")]) == 0
    assert (tmp_path / "v.csv").exists()
    assert main(["cohort", str(store), "AKI"]) == 0
    assert main(["counts", str(store)]) == 0
    assert main(["coverage", str(store)]) == 0
    assert main(["verify-files", str(store)]) == 0
    assert main(["release", "freeze", str(store), "synthetic-kidney", "r1", "--note", "test"]) == 0
    assert main(["release", "list", str(store)]) == 0
    assert main(["release", "verify", str(store), "r1"]) == 0
    assert main(["release", "diff", str(store), "r1", "r1"]) == 0
    assert main(["ontology"]) == 0
    out = capsys.readouterr().out
    assert "release r1 frozen" in out and "intact" in out


def test_cli_reports_errors(atlas, tmp_path, capsys):
    store = tmp_path / "store"
    man = tmp_path / "manifest"
    shutil.copytree(atlas / "manifest", man)
    (man / "specimens.csv").write_text((man / "specimens.csv").read_text(encoding="utf-8").replace("D0001", "D9999", 1))
    assert main(["import", str(store), str(man)]) == 1
    assert "unknown_reference" in capsys.readouterr().out
    assert main(["query", str(store), "donor", "site =="]) == 1
