# Unsupervised analysis and trajectories (E4)

metaatlas can find structure in the cells themselves. It reduces and integrates the selected
datasets, clusters the cells, checks that the integration and the clusters are sound, and fits
trajectories between **cell states** that you define. The plan is
[plans/unsupervised-trajectories.md](plans/unsupervised-trajectories.md); this page covers what
is built (E4 step 1: snRNA-seq and scRNA-seq counts).

Embeddings, clusters and pseudotime describe cells. Cohort comparisons along them stay at the
donor level (E4.11, to come).

## Setup

```bash
pip install -e ".[unsupervised]"            # harmonypy, leidenalg, igraph
# on Windows the extra leaves out harmonypy: version 2 has no Windows wheels and does not build with
# MSVC. Install the pure-Python 0.0.10 by hand (pip install "harmonypy==0.0.10"); its corrections are
# not the same numbers as version 2's, and the VV-UNS checks are run with version 2.
# trajectories use vtea-core's Slingshot port (the one IBIF napari uses):
pip install --no-deps "vtea-core @ git+https://github.com/winfrees/vtea-python#subdirectory=packages/vtea-core"
```

## An analysis spec

```yaml
metaatlas_analysis_version: 1
name: kidney-states
release: r1
select: {cohorts: [REF, AKI, CKD], modality: [snrnaseq]}
features: {hvg: 2000}                 # or genes: [...] for a fixed list
reduce: {pcs: 30}
integrate: {method: harmony, batch: [site]}
cluster:
  resolution: [0.2, 0.5, 1.0]
  k: 15
  stability: {seeds: 3, leave_donors_out: 0.2, repeats: 3}
quality: {k: 30, dominated: 0.5, keys: [donor, dataset]}
states:
  PT: {labels: [PT]}
  PT healthy: {rule: "LRP2 > 3.6", within: PT}
  PT repaired: {rule: "PROM1 > 2.6", within: PT}
  PT failed: {rule: "CCL2 > 3.3", within: PT}
  EC: {labels: [Endothelial]}
  EC resting: {rule: "PLVAP > 3.3", within: EC}
  EC activated: {rule: "SELE > 3.9", within: EC}
trajectories:
  - {name: pt, scope: PT, start: PT healthy, ends: [PT repaired, PT failed]}
  - {name: ec, scope: EC, start: EC resting, ends: [EC activated], method: dpt}
seed: 0
```

```python
from metaatlas.unsupervised import Analyses, load
a = Analyses(catalog)
ref = a.register(load("kidney-states.yaml"))    # "kidney-states@1"; the same content keeps its version
run = a.run(ref)                                 # run["folder"]
```

`select` is the experiment selection (cohorts, modality, region, QC, `where`, datasets).
Datasets without counts in the expression store are left out, and `run.json` lists them with the
reason.

## What a run does

1. **Genes:** the genes every selected dataset measures.
2. **Normalisation:** log1p of counts per 10,000.
3. **Variable genes:** dispersion z-scores computed within each dataset and then averaged, so a
   difference between datasets does not count as variation.
4. **PCA:** the SVD of the scaled genes, with each component signed so that its largest loading
   is positive.
5. **Integration:** Harmony (harmonypy) on the batch keys, or `none`.
   - **Batch keys:** `dataset`, `site`, `run`, `panel_family`, `modality`, or any column of the
     dataset view.
   - **Choosing keys:** a key confounded with the donor (one dataset per donor) also removes
     donor biology, such as a cohort's shift along a trajectory. Prefer keys that vary within
     donors or groups.
6. **Clusters:** Leiden (RB configuration) on the kNN graph, at each resolution.
   - **Stability:** reported for each resolution, as the ARI across Leiden seeds and with a
     share of donors left out (graph and clusters remade).
   - **Choice:** the chosen resolution is the lowest one within 0.02 of the most stable, unless
     `cluster.choose` sets it.
7. **Markers:** per cluster, the log2 fold, mean and fraction expressing.
8. **Quality** (`quality.json`):
   - **Batch mixing:** per batch key, iLISI and kBET's rejection rate, before and after
     integration.
   - **Labels kept apart:** for the cells' existing labels, cLISI and silhouette before and
     after integration. `over_corrected` is set if the silhouette falls, or cLISI rises, by more
     than 0.05.
   - **Dominated clusters:** clusters with more than half their cells from one donor or dataset
     are flagged as possible artefacts, not types.
9. **States:** which cells belong to each state (`states.csv`).
10. **Trajectories:** each one runs within its scope:
    1. the scope's own variable genes, PCA and the same integration;
    2. a diffusion map (Haghverdi et al. 2016);
    3. k-means on the first `dcs` components;
    4. the start cluster is the one with the largest **share** of start-state cells, and each
       end likewise;
    5. **Slingshot** (vtea-core) fits a lineage per end, or **diffusion pseudotime** is taken
       from the start state's most extreme cell (`method: dpt`).

    Slingshot gives a lineage to every leaf of its tree. The reported `pseudotime` averages only
    over lineages that end in a declared end state, so a side branch nobody asked for does not
    set the clock of the cells near it. Per-lineage pseudotime and weights are kept as well.

    Use Slingshot for branching lineages. For one unbranched lineage, diffusion pseudotime is
    the more stable choice.

## Cell states

A state is one of:
- `labels`: the cells' labels;
- `clusters`: clusters of the run, with `resolution` (the chosen one if left out);
- `rule`: a marker rule over log CP10k, `"LRP2 > 4 and HAVCR1 < 3"`.

Any of them can be restricted with `within: <state>`. States are written inline or registered as
versioned records (`StateRegistry.of(catalog).register(CellState(...))`) and named
`name@version`. Hierarchy nodes as states come with E4.16.

## The run folder

`<store>/analyses/<name>/runs/<run_id>/`:

| File | Contents |
|---|---|
| `analysis.yaml` | the spec |
| `cells.parquet` | per cell: dataset, row, donor, cohort, label, batch keys, a cluster per resolution, the chosen `cluster` |
| `embedding.npz` | `pca`, `integrated`, the loadings, variance explained and genes |
| `markers.csv` | markers per cluster |
| `states.csv` | one column per state |
| `quality.json` | per-resolution stability, mixing, label conservation, flags |
| `trajectory_<name>.parquet` / `.json` | pseudotime (0–1), lineage, per-lineage pseudotime and weights; the tree and settings |
| `run.json` | spec hash and version, release, datasets with their object tables' hashes, software versions, seed, timings |

The same spec, release and seed give identical results (VV-UNS-01).

## Comparing cohorts (E4.11)

Experiments take three outcomes that read an analysis run:

```yaml
design:
  outcomes:
    - progression: {analysis: kidney-states@1, trajectory: pt}       # run: <run_id>, default the latest
    - clusters: {analysis: kidney-states@1}                          # resolution: default the chosen one
    - along_pseudotime: {analysis: kidney-states@1, trajectory: pt, lineage: PT repaired, bins: 5}
  contrasts: [[AKI, REF], [CKD, REF]]
```

### progression

For each unit (donor by default), the outcome gives:
- `mean pseudotime`: the mean over its cells in the trajectory;
- `share <end state>`: for a branching Slingshot trajectory, among its cells clearly on one
  declared lineage (past the trunk), the share on each lineage.

Each measure is compared between groups with an OLS fit on the unit values, never on pooled
cells. The experiment writes `progression.csv` (per unit) and `progression_cells.csv`.

### clusters

The outcome counts each unit's cells per cluster. It is compared with the composition models,
like cell types, and written to `clusters.csv`.

### along_pseudotime

The outcome tests whether a gene changes along the trajectory differently between cohorts (a
cohort × pseudotime interaction), with the donor as the unit:
1. **Cells:** the trajectory's cells, or with `lineage: <end state>` those on that lineage (weight
   ≥ 0.5, trunk included, pseudotime along it).
2. **Bins:** the cells are binned by pseudotime (`bins`, default 5). Per unit and bin, a
   pseudobulk of `genes` (default: every measured gene) and of the whole library.
3. **Slope per unit:** log2 CPM, minus the mean over units of the same bin. Taking out the
   shared curve means units placed differently along pseudotime do not differ for a gene whose
   curve is not a line. The slope over the bins' centres is weighted by cells. Bins with fewer
   than `min_cells` cells are left out, and a unit needs `min_bins` bins.
4. **Test:** the slopes are compared between groups with an OLS fit, gene by gene, then
   corrected for multiple testing.

The experiment writes `along_pseudotime.csv` (unit × bin × gene).

### Provenance

The run's `run.json` names the analysis run each outcome used (`analysis_runs`).

## In the GUI (E4.12)

The **Analyses** section opens a run and has three tabs:
- **Embedding:** the first two integrated (Harmony) or PCA dimensions, coloured by cluster, a
  resolution's clusters, label, donor, cohort, dataset, a state, a trajectory's pseudotime, or a
  gene (log1p CP10k). Above 50,000 cells, the cells are binned.
- **Clusters:**
  - the quality summary;
  - stability per resolution, where clicking a resolution recolours the embedding by its
    clusters;
  - markers per cluster;
  - cluster sizes, with the clusters flagged as one donor's or dataset's.
- **Lineages:** each donor's mean pseudotime by cohort, and a gene along pseudotime (one line per
  cohort over one point per donor and bin). Clicking a donor opens it in the Atlas.

The demo store (`metaatlas-vv demo`) includes S5 and an analysis run of it, `kidney-states`.
Endpoints and plot specifications: `gui/web/analyses.md` (VV-UNS-11).

## Verification (tier S5)

`vv.synth.trajectories.add` gives every donor an snRNA-seq dataset of 700 nuclei in the quick
suite (1,500 in full). It plants:
- **a branching PT lineage:** healthy → injured → repaired or failed;
- **a linear endothelial lineage:** resting → activated;
- **cohort shifts along both lineages;**
- **a cohort × pseudotime interaction:** SPP1 rises along PT in AKI donors only;
- **myofibroblasts:** a sub-type labelled Fibroblast;
- **a stressed-nuclei artefact** in one donor;
- **gene-wise site and dataset batch effects.**

`add(batch=False)` writes the same nuclei without the batch effects, as a control.

| Requirement | Result on the quick suite |
|---|---|
| VV-UNS-01 | PCA equals NumPy's SVD, Harmony equals harmonypy, Leiden equals leidenalg, and a rerun is identical |
| VV-UNS-02 | Harmony brings the site mixing to the control's level and keeps the types apart. An integration that merges PT and endothelium is flagged |
| VV-UNS-03 | Clusters recover the planted populations (ARI ≈ 0.98), myofibroblasts included |
| VV-UNS-04 | The artefact is one cluster, flagged as one donor's. The chosen resolution is stable across seeds and with donors left out |
| VV-UNS-05 | PT pseudotime ρ ≈ 0.98 with the planted position, with branches about 99 % right past the branch point. Endothelial ρ ≈ 0.93 |
| VV-UNS-11 | The Analyses views come through declared endpoints with contract cases and valid plot specifications. They show the run unchanged: positions, clusters, LRP2 against an independent log1p CP10k, and progression and cohort lines exactly |
| VV-UNS-06 | Per-donor progression follows the planted donor positions, and the planted AKI and CKD shifts are detected. The donor-level test holds its level under permuted cohorts; a test pooling cells does not. Along pseudotime, the planted SPP1 × AKI interaction is found (q ≈ 0.002), 7.6 % of the other gene tests reach p < 0.05, and the slope test holds its level under permutation (4.8 %) |

**Still to come:**
- R fixtures (Harmony, Slingshot);
- Xenium and imaging tiers;
- Visium domains (E4.7);
- the GUI's remaining views: UMAP for display, the correspondence view and tissue maps of states.
