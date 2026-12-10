"""A demo store: the synthetic atlas with tiers S3 (snRNA-seq), S3b (Visium) and S4 (Xenium), imported, frozen, ingested, with one
experiment run (with statistics) and one integration run. For trying the GUI, its tests and
the manual's screenshots.

    metaatlas-vv demo demo/            # then: metaatlas gui demo/store
"""
from __future__ import annotations

import shutil
from pathlib import Path

from .atlas import generate, quick_spec
from .omics import HIERARCHY, MAPPINGS

EXPERIMENT = {
    "name": "aki-vs-ref", "description": "Demo: AKI and CKD against the reference cohort",
    "release": "r1", "source": {"objects": "ingested"},
    "select": {"cohorts": ["REF", "AKI", "CKD"], "modality": ["3d-cytometry", "multiplex-if"]},
    "design": {"outcomes": [{"composition": {}}, {"feature": {"name": "objects: CD68 mean", "types": ["Macrophage"]}}],
               "contrasts": [["AKI", "REF"], ["CKD", "REF"]], "batch": ["site"],
               "models": {"composition": ["propeller", "dirichlet-multinomial"]}},
}
PIPELINES = [
    {"name": "external-threshold", "version": v, "adapter": "external-command",
     "description": "Demo: an external program that segments a nuclear channel (not run in the demo)",
     "requires": {"modality": ["3d-cytometry", "multiplex-if"], "channels": {"nuclei": "DAPI"}},
     "steps": [{"command": ["python", "segment.py", "--threshold", str(t)]}]}
    for v, t in ((1, 0.5), (2, 0.6))
]
INTEGRATION = {
    "name": "imaging-vs-snrna", "release": "r1", "select": {"cohorts": ["REF", "AKI", "CKD"]},
    "modalities": {"imaging": ["3d-cytometry", "multiplex-if"], "snrna": ["snrnaseq"]},
    "hierarchy": {"nodes": HIERARCHY, "mappings": MAPPINGS},
    "features": [{"name": "objects: CD68 mean", "modality": "imaging", "types": ["Macrophage"]}],
    "concordance": {"pairs": [["imaging", "snrna"]],
                    "known_biases": ["snRNA-seq: podocytes are lost in dissociation; macrophages are over-recovered"]},
    "plugins": [{"name": "pca"}],
}


def build(folder, spec=None) -> dict:
    """Write `folder/truth` and `folder/store`; returns the experiment and integration records."""
    from ...catalog import Catalog
    from ...experiments import Experiments, ExperimentSpec
    from ...integrate import Integrations, IntegrationSpec
    from ...objects import ObjectStore
    from . import omics
    folder = Path(folder)
    truth, store = folder / "truth", folder / "store"
    if store.exists():
        shutil.rmtree(store)
    generate(truth, spec or quick_spec())
    omics.add(truth)
    from . import visium, xenium
    visium.add(truth)
    xenium.add(truth)
    store.mkdir(parents=True)
    shutil.copy(truth / "rrid_cache.tsv", store / "rrid_cache.tsv")
    with Catalog.open(store) as cat:
        rep = cat.import_manifest(truth / "manifest")
        if not rep.ok:
            raise RuntimeError("the demo manifest does not import")
        cat.freeze("synthetic-kidney", "r1", note="demo")
        from ...pipelines.spec import PipelineSpec
        for p in PIPELINES:
            cat.register_pipeline(PipelineSpec(**p), "demo")
        ObjectStore.of(cat).ingest(cat)
        from ...deconvolution import DeconvolutionStore  # S3b's noisy tables, as an imported result
        dst = DeconvolutionStore.of(cat)
        for f in sorted((truth / "manifest" / "data" / "visium-deconvolution").glob("*.noisy.csv")):
            dst.import_table(cat, f.name[: -len(".noisy.csv")], f, "synthetic", "noisy")
        ex = Experiments(cat)
        run = ex.run(ex.plan(ExperimentSpec(**EXPERIMENT)))
        integ = Integrations(cat).run(IntegrationSpec(**INTEGRATION))
    return {"store": str(store), "experiment": run["run_id"], "integration": integ["run_id"]}
