"""E4.0: analyses run here, in a local process or as a SLURM job (GPU when the spec asks)."""
import json
import stat
import sys
from types import SimpleNamespace

import pytest

from metaatlas.engine.executors import SlurmConfig
from metaatlas.unsupervised import AnalysisSpec
from metaatlas.unsupervised.submit import command, jobs, slurm_script, submit

BASE = {"name": "kidney", "release": "r1", "select": {"cohorts": ["REF"]}}


def _cat(tmp_path):
    return SimpleNamespace(store_dir=tmp_path, url=str(tmp_path / "catalog.sqlite"))


def test_compute_is_not_part_of_the_spec_hash():
    a = AnalysisSpec.model_validate(BASE)
    b = AnalysisSpec.model_validate({**BASE, "compute": {"executor": "slurm", "device": "gpu"}})
    assert a.hash() == b.hash() and b.compute.device == "gpu"
    with pytest.raises(ValueError):
        AnalysisSpec.model_validate({**BASE, "sketch": {"cells": 10}})
    assert a.hash() != AnalysisSpec.model_validate({**BASE, "sketch": {"cells": 5000}}).hash()


def test_slurm_script_asks_for_a_gpu_and_runs_the_same_command(tmp_path):
    cat = _cat(tmp_path)
    s = slurm_script(cat, "kidney@1", tmp_path, SlurmConfig(partition="gpu", gpus=1, setup=["module load cuda"]))
    assert "#SBATCH --gres=gpu:1" in s and "#SBATCH --partition=gpu" in s and "module load cuda" in s
    assert s.rstrip().endswith("kidney@1")
    assert command(cat, "kidney@1")[1:3] == ["-m", "metaatlas.unsupervised.submit"]


def test_submit_to_a_fake_sbatch_records_the_job(tmp_path):
    fake = tmp_path / "sbatch"
    fake.write_text(f"#!{sys.executable}\nimport sys\nopen(sys.argv[1] + '.seen', 'w').write('x')\n"
                    "print('Submitted batch job 4242')\n")
    fake.chmod(fake.stat().st_mode | stat.S_IEXEC)
    cat = _cat(tmp_path)
    spec = AnalysisSpec.model_validate({**BASE, "compute": {"executor": "slurm", "device": "gpu"}})
    rec = submit(cat, spec, slurm_config=SlurmConfig(sbatch=str(fake)))
    assert rec["slurm_job"] == "4242" and rec["gpus"] == 1 and rec["ref"] == "kidney@1"
    assert "--gres=gpu:1" in open(rec["script"]).read()
    assert (tmp_path / "analyses" / "kidney" / "jobs" / f"{rec['id']}.sbatch.seen").exists()
    assert [j["id"] for j in jobs(cat, "kidney")] == [rec["id"]]
    assert json.loads((tmp_path / "analyses" / "kidney" / "v1.json").read_text())["name"] == "kidney"
    bad = tmp_path / "bad"
    bad.write_text("#!/bin/sh\necho no partition >&2\nexit 1\n")
    bad.chmod(bad.stat().st_mode | stat.S_IEXEC)
    with pytest.raises(RuntimeError, match="no partition"):
        submit(cat, spec, slurm_config=SlurmConfig(sbatch=str(bad)))


def test_scvi_plug_in_trains_on_counts_with_one_batch_covariate(monkeypatch):
    """scvi-tools stands in as a fake module: the call it gets, and what comes back."""
    import types

    import numpy as np
    import pandas as pd

    from metaatlas.unsupervised import methods as M
    seen = {}

    class SCVI:
        @staticmethod
        def setup_anndata(ad, batch_key):
            seen["batch"] = sorted(set(ad.obs[batch_key]))

        def __init__(self, ad, n_latent):
            self.n, self.k = ad.n_obs, n_latent

        def train(self, max_epochs=None, accelerator="cpu", **kw):
            seen.update(epochs=max_epochs, accelerator=accelerator)

        def get_latent_representation(self):
            return np.zeros((self.n, self.k))

    fake = types.ModuleType("scvi")
    fake.settings = types.SimpleNamespace(seed=None)
    fake.model = types.SimpleNamespace(SCVI=SCVI)
    monkeypatch.setitem(sys.modules, "scvi", fake)
    counts = np.random.default_rng(0).poisson(2, (30, 8))
    keys = pd.DataFrame({"site": ["a", "b"] * 15, "run": ["1"] * 30})
    Z = M.scvi(counts, keys, latent=4, epochs=3, seed=1, device="gpu")
    assert Z.shape == (30, 4) and seen == {"batch": ["a|1", "b|1"], "epochs": 3, "accelerator": "gpu"}
    assert fake.settings.seed == 1
    with pytest.raises(ValueError):
        AnalysisSpec.model_validate({**BASE, "integrate": {"method": "scvi"}, "sketch": {"cells": 5000}})
    a = AnalysisSpec.model_validate(BASE)
    assert "latent" not in json.dumps(a.hash()) and a.hash() == AnalysisSpec.model_validate(
        {**BASE, "integrate": {"latent": 30}}).hash()
