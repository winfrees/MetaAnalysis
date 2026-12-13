"""cell2location (Kleshchevnikov et al. 2022, Nat Biotechnol 40:661) for metaatlas's deconvolution step.

    command: [conda, run, -n, metaatlas-cell2location, python, "{scripts}/run_cell2location.py",
              "{input}", "{output}", "{reference}"]

Two stages, as cell2location's tutorial: a regression model estimates each reference type's
expression signature (with the reference's datasets as batches), then the spatial model maps
the spots on it. Writes abundances.csv: estimated cells of each type per spot (the posterior
mean, `means_cell_abundance_w_sf`; metaatlas normalises it per spot for proportions).

Settings (all optional):
    n_cells_per_location: 8      # expected cells per spot (tissue-dependent: count nuclei in the image)
    detection_alpha: 20          # 20 for within-batch variation in sensitivity, 200 if little
    reference_epochs: 250
    spatial_epochs: 30000
    batch_key: dataset           # reference obs column used as the regression's batch (or null)
    use_gpu: auto                # auto, true, false
    signatures: null             # a folder holding signatures.csv from an earlier run on the same
                                 # reference: skips the regression stage
    seed: 0

    dry_run: false               # true: read and check the inputs, write equal proportions,
                                 # without cell2location (a check of the wiring)

Environment: envs/cell2location.yml (docs/deconvolution.md).
"""
import json
import sys
from pathlib import Path

import pandas as pd


def main(argv):
    if len(argv) < 2:
        sys.exit("usage: python run_cell2location.py {input} {output} [{reference}]")
    inp, out = Path(argv[0]), Path(argv[1])
    job = json.loads((inp / "job.json").read_text(encoding="utf-8"))
    ref_dir = Path(argv[2]) if len(argv) > 2 else Path(job["reference_folder"])
    settings = job.get("settings") or {}
    import anndata
    vis = anndata.read_h5ad(inp / "spots.h5ad")
    ref = anndata.read_h5ad(ref_dir / "cells.h5ad")
    genes = [g for g in vis.var_names if g in set(ref.var_names)]
    if len(genes) < 20:
        sys.exit(f"only {len(genes)} genes in both the spots and the reference")
    vis, ref = vis[:, genes].copy(), ref[:, genes].copy()
    types = sorted(ref.obs["type"].astype(str).unique())
    print(f"{vis.n_obs} spots, {ref.n_obs} cells, {len(genes)} genes, {len(types)} types", file=sys.stderr)
    if settings.get("dry_run"):
        pd.DataFrame(1 / len(types), index=pd.Index(vis.obs_names, name="barcode"),
                     columns=types).to_csv(out / "proportions.csv")
        return

    import numpy as np
    import scvi
    from cell2location.models import Cell2location, RegressionModel
    seed = int(settings.get("seed", 0))
    scvi.settings.seed = seed
    np.random.seed(seed)
    gpu = settings.get("use_gpu", "auto")
    accel = {"auto": "auto", True: "gpu", False: "cpu", "true": "gpu", "false": "cpu"}.get(gpu, "auto")

    sig_dir = settings.get("signatures")
    if sig_dir:
        inf_aver = pd.read_csv(Path(sig_dir) / "signatures.csv", index_col=0).loc[genes]
    else:
        ref.obs["type"] = ref.obs["type"].astype(str)
        batch = settings.get("batch_key", "dataset")
        RegressionModel.setup_anndata(ref, labels_key="type",
                                      batch_key=batch if batch in ref.obs else None)
        reg = RegressionModel(ref)
        reg.train(max_epochs=int(settings.get("reference_epochs", 250)), accelerator=accel)
        ref = reg.export_posterior(ref, sample_kwargs={"num_samples": 1000, "batch_size": 2500})
        names = ref.uns["mod"]["factor_names"]
        inf_aver = ref.varm["means_per_cluster_mu_fg"][[f"means_per_cluster_mu_fg_{n}" for n in names]].copy()
        inf_aver.columns = names
    inf_aver.to_csv(out / "signatures.csv")          # reusable: settings.signatures

    Cell2location.setup_anndata(vis)
    mod = Cell2location(vis, cell_state_df=inf_aver,
                       N_cells_per_location=float(settings.get("n_cells_per_location", 8)),
                       detection_alpha=float(settings.get("detection_alpha", 20)))
    mod.train(max_epochs=int(settings.get("spatial_epochs", 30000)), batch_size=None, train_size=1,
              accelerator=accel)
    vis = mod.export_posterior(vis, sample_kwargs={"num_samples": 1000, "batch_size": mod.adata.n_obs})
    ab = vis.obsm["means_cell_abundance_w_sf"].copy()
    ab.columns = [c.replace("meanscell_abundance_w_sf_", "") for c in ab.columns]
    ab.index.name = "barcode"
    ab.to_csv(out / "abundances.csv")
    q = vis.obsm["q05_cell_abundance_w_sf"].copy()
    q.columns = [c.replace("q05cell_abundance_w_sf_", "") for c in q.columns]
    q.index.name = "barcode"
    q.to_csv(out / "abundances_q05.csv")             # the 5% quantile: a conservative estimate


if __name__ == "__main__":
    main(sys.argv[1:])
