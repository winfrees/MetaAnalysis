"""A demo store: the synthetic atlas with tiers S3 (snRNA-seq), the niche tier, S3b (Visium), S4
(Xenium) and S5 (cell states and lineages), imported, frozen, ingested, with one experiment run
(with statistics), one integration run, one niche integration (2D imaging and Visium spots, with
the bias correction) and one unsupervised analysis run of S5 (clusters, states, two
trajectories). For trying the GUI, its tests and the manual's screenshots.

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
NICHE_INTEGRATION = {
    "name": "niches-imaging-visium", "release": "r1", "select": {"cohorts": ["REF", "AKI", "CKD"]},
    "modalities": {"if2d": ["multiplex-if"], "visium": ["visium"]},
    "hierarchy": {"nodes": HIERARCHY, "mappings": MAPPINGS},
    "concordance": {"pairs": [["visium", "if2d"]]},
    "deconvolution": {"visium": {"result": "synthetic@noisy"}},
    "niches": {"definition": "kidney-niches", "spots": {"cells": 8}, "correction": "if2d"},
}

# the unsupervised analysis of S5 (E4), light on stability so the demo builds quickly
ANALYSIS = {
    "name": "kidney-states", "release": "r1", "description": "Demo: clusters, cell states and two lineages of S5",
    "select": {"cohorts": ["REF", "AKI", "CKD"], "modality": ["snrnaseq"]},
    "features": {"hvg": 500}, "integrate": {"method": "harmony", "batch": ["site"]},
    "cluster": {"resolution": [0.1, 0.4], "stability": {"seeds": 1, "repeats": 1}}, "seed": 0,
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
    from . import niches, visium, xenium
    niches.add(truth)
    visium.add(truth)                  # after the niche tier: the same donors' niche proportions
    xenium.add(truth)
    from . import trajectories
    s5 = trajectories.add(truth)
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
        niche_run = _niche_integration(cat)
        analysis = _analysis(cat, s5)
    return {"store": str(store), "experiment": run["run_id"], "integration": integ["run_id"],
            "niche_integration": niche_run["run_id"], "analysis": analysis and analysis["run_id"]}


def _analysis(cat, s5) -> dict | None:
    """The unsupervised analysis of S5's datasets: its states and trajectories (E4). None, with a
    warning, where the `unsupervised` extra or vtea-core is not installed (the rest of the demo
    does not need them, and harmonypy has no Windows build)."""
    import warnings

    from ...unsupervised import Analyses, AnalysisSpec
    from ...unsupervised.methods import MissingExtra
    from . import trajectories as T
    spec = {**ANALYSIS, "select": {**ANALYSIS["select"], "datasets": s5["datasets"]},
            "states": T.ANALYSIS_STATES, "trajectories": T.ANALYSIS_TRAJECTORIES}
    try:
        return Analyses(cat).run(AnalysisSpec.model_validate(spec))
    except MissingExtra as e:
        warnings.warn(f"demo built without its unsupervised analysis: {e}", stacklevel=2)
        return None


def _niche_integration(cat) -> dict:
    """Niches defined on the niche tier's 2D windows (named by their planted niche), registered as
    kidney-niches, then an integration of 2D imaging and Visium spots with them."""
    import numpy as np

    from ...integrate import Integrations, IntegrationSpec
    from ...integrate import neighbourhoods as nb
    from ...integrate import niches as N
    from ...objects import ObjectStore
    from . import niches as sn
    store = ObjectStore.of(cat)
    ws = []
    for d in sorted(r["id"] for r in cat.records("dataset") if r["id"].endswith("-niche2d")):
        w, _ = nb.windows(nb.dataset_cells(store.read(d)))
        ws.append(w)
    import pandas as pd
    d, _ = N.define({"multiplex-if": pd.concat(ws, ignore_index=True)}, sn.TYPES, name="kidney-niches",
                    k=len(sn.NICHES), seed=0)
    P = np.array([sn.NICHES[k] for k in sn.NICHES])
    names = [list(sn.NICHES)[int(np.argmin(((P - np.asarray(m)) ** 2).sum(1)))] for m in d.mean_composition]
    if len(set(names)) == len(names):
        d = d.rename(names)
    N.NicheRegistry.of(cat).register(d, note="demo")
    return Integrations(cat).run(IntegrationSpec(**NICHE_INTEGRATION))
