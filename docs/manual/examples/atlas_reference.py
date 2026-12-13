"""Workflow 8 of the user manual: an atlas RNA reference, label transfer to Xenium, and the
correspondence of protein (imaging) clusters to RNA clusters.

Runs on the synthetic atlas, so it needs no data of your own:

    metaatlas-vv generate work/truth --quick
    python docs/manual/examples/atlas_reference.py work

On your own atlas, skip `build_store` and select your datasets in the specs instead.
"""
import json
import shutil
import sys
from pathlib import Path

from metaatlas.catalog.api import Catalog
from metaatlas.objects import ObjectStore
from metaatlas.unsupervised import Analyses
from metaatlas.unsupervised.correspondence import correspond
from metaatlas.unsupervised.spec import AnalysisSpec
from metaatlas.vv.checks.unsupervised import all_datasets
from metaatlas.vv.synth import trajectories as T


def build_store(work: Path):
    """A store with tier S5: snRNA-seq, Xenium, and IF imaged on the Xenium sections afterwards."""
    folder, store = work / "s5", work / "s5-store"
    shutil.rmtree(folder, ignore_errors=True)
    shutil.rmtree(store, ignore_errors=True)
    shutil.copytree(work / "truth", folder)
    summary = T.add(folder, technologies=("snrnaseq", "xenium", "post-xenium-if"))
    store.mkdir()
    shutil.copy(folder / "rrid_cache.tsv", store / "rrid_cache.tsv")
    cat = Catalog.open(store)
    report = cat.import_manifest(folder / "manifest")
    assert report.ok, report.errors[:3]
    cat.freeze("synthetic-kidney", "r1")
    ObjectStore.of(cat).ingest(cat, all_datasets(summary))
    return cat, summary


def main(work):
    work = Path(work)
    cat, s = build_store(work)
    analyses = Analyses(cat)
    cohorts = sorted(T.COHORTS)

    # 1. One embedding of snRNA-seq and Xenium on their shared genes; Xenium labelled from snRNA-seq.
    rna = AnalysisSpec.model_validate({
        "name": "rna-atlas", "release": "r1",
        "select": {"cohorts": cohorts, "datasets": s["datasets"] + s["xenium"]["datasets"]},
        "features": {"hvg": 500}, "reduce": {"pcs": 30},
        "integrate": {"method": "harmony", "batch": ["panel_family", "site"]},
        "cluster": {"resolution": [0.2]},
        "transfer": {"reference": {"modality": ["snrnaseq"]}, "query": {"modality": ["xenium"]},
                     "k": 15, "min_confidence": 0.5, "min_support": 0.1},
        "seed": 0})
    rna_run = analyses.run(analyses.register(rna))
    t = json.loads((Path(rna_run["folder"]) / "transfer.json").read_text())
    print("transfer: per status", t["status"])
    lod = t["leave_donor_out"]
    print("transfer: per label", t["labels"])
    print(f"reference labelled from itself, one donor left out: accuracy {lod['accuracy']:.3f}, "
          f"calibration error {lod['ece']:.3f}")

    # 2. The protein clusters of the IF imaged on the Xenium sections.
    protein = AnalysisSpec.model_validate({
        "name": "post-if", "release": "r1",
        "select": {"cohorts": cohorts, "datasets": s["post-xenium-if"]["datasets"]},
        "reduce": {"pcs": 30}, "integrate": {"method": "harmony", "batch": ["site"]},
        "cluster": {"resolution": [0.1, 0.2]}, "seed": 0})
    protein_run = analyses.run(analyses.register(protein))

    # 3. Which protein cluster is which RNA cluster: markers, labels and the same cells.
    pairs, matches, info = correspond(cat, protein_run["folder"], rna_run["folder"])
    print("links used:", info["links"])
    print(matches[["protein_cluster", "match", "score", "confidence", "disagree"]].to_string(index=False))
    print("written to", info["folder"])


if __name__ == "__main__":
    main(sys.argv[1] if len(sys.argv) > 1 else "work")
