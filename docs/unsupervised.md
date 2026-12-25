# Unsupervised analysis and trajectories (E4)

metaatlas can find structure in the cells themselves. It reduces and integrates the selected
datasets, clusters the cells, checks that the integration and the clusters are sound, and fits
trajectories between **cell states** that you define. The plan is
[plans/unsupervised-trajectories.md](plans/unsupervised-trajectories.md); this page covers what
is built: every task of the plan (E4.0–E4.17), for snRNA-seq and scRNA-seq counts, Xenium,
imaging cytometry and Visium.

Embeddings, clusters and pseudotime describe cells. Cohort comparisons along them stay at the
donor level (E4.11).

## Setup

```bash
pip install -e ".[unsupervised]"            # harmonypy, leidenalg, igraph
# on Windows the extra leaves out harmonypy: version 2 has no Windows wheels and does not build with
# MSVC. Install the pure-Python 0.0.10 by hand (pip install "harmonypy==0.0.10"); its corrections are
# not the same numbers as version 2's, and the VV-UNS checks are run with version 2.
# scVI as the integration (optional; PyTorch, large):  pip install -e ".[scvi]"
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
       from start-state cells (`method: dpt`). Of the furthest start-state cells and a random
       sample, those are the quarter whose pseudotimes best put the start state's cells first,
       and their pseudotimes are averaged. From one cell alone, the result depends on which
       cell is drawn.

    Slingshot gives a lineage to every leaf of its tree, also to a leaf made by a few outlying
    cells. Clusters that lie on no lineage to a declared end state (side branches) are therefore
    left out, and the rest is fitted again. Without this, a side branch takes ordinary cells of
    the trunk with it. The left-out cells have no `pseudotime` and lineage 0. The trajectory's
    `.json` gives their clusters (`side_branches`) and the number of cells
    (`cells_without_pseudotime`): look at them, because a side branch can also be a real state
    you did not declare. Per-lineage pseudotime and weights are kept as well.

    Use Slingshot for branching lineages. For one unbranched lineage, diffusion pseudotime is
    the more stable choice.

## Feature spaces per technology (E4.1)

An analysis works in one technology's feature space. `features.space: auto` (the default) picks
it from the selected datasets' modality. Imaging and sequencing datasets are not analysed
together: each technology is analysed on its own, and they are related through the integrated
deliverables (E4.8, E4.9; E4.10 to come).

| Space | Datasets | Features | Normalisation |
|---|---|---|---|
| `rna` | snRNA-seq, scRNA-seq, Visium spots (E4.7) | the genes every dataset measures; the most variable ones | log1p CP10k |
| `xenium` | Xenium | panel genes; across v1 and 5K, the **shared genes** only; a small panel uses all its genes | `normalise: area` (the default): log1p(counts per 100 µm² of cell); or `cp10k`. `min_counts` leaves out cells with fewer transcripts |
| `imaging` | 3D cytometry, multiplex IF, CODEX, IMC | marker intensities (`stat`, default `mean`), matched by **HGNC target**; optionally `morphology: [volume_um3]` or `area_um2` | arcsinh(x / `cofactor`), default 150 (or per marker); log for sizes. Then, per level of `scale_by` (default `site`; `none` to skip), centred on the median and divided by the spread to the 99th percentile |

Notes on Xenium:
- **Panel families:** v1 and 5K differ in probe efficiency gene by gene. Integrate with
  `batch: [panel_family]`.
- **Normalising by area:** this keeps a cell's total, which CP10k would remove. A cell that is
  bigger because it is injured keeps that signal.

Notes on imaging:
- **Which markers:** the default is every marker with an HGNC target measured in every selected
  dataset. A second channel for the same target (another clone) is averaged in. Different sites'
  panels line up by target whatever the channel order or channel name (a channel named `KIM1`
  with target HGNC:17866 is `HAVCR1`).
- **Markers on some panels only:** they are left out and listed in `run.json`
  (`features_excluded`), never imputed. To use them, narrow the selection to the datasets that
  stain them.
- **Pooling is assumed for now:** comparability records for markers (E4.17) will make it
  explicit.
- **Why a quantile scale:** a staining or site gain multiplies the signal but not the
  background. Centring alone leaves it; scaling the median-to-99th-percentile spread removes it.
- **Choosing `scale_by`:** scaling per site rather than per dataset keeps donor biology, since
  each dataset is one donor. `run` (staining run) can be integrated with Harmony on top.
- **Clustering:** imaging can also use vtea-core's `cluster.method`:
  - `kmeans` or `gmm` with `n: [k, …]`;
  - `auto`, k-means with k chosen by BIC over `n: [k_min, k_max]`.

  Stability is computed the same way as for Leiden (other seeds, donors left out). Centroid
  methods suit the identity markers (`features.markers`). On every feature, PT's spread along its
  programmes makes k-means split PT while merging small types (ARI 0.66 on S5, against 1.0 for
  Leiden). On S5, BIC chose too many clusters.

**Trajectories** may name their own features (`trajectories[].features`): genes or markers, used
instead of the scope's variable genes. This is useful when most features do not vary within a
type (imaging), or counts are sparse (Xenium).

**In the GUI:** `gene:<marker>` colours an imaging run by arcsinh(intensity / cofactor) from the
object tables.

**Not yet for imaging:** the `along_pseudotime` outcome reads counts, so it covers RNA and Xenium
only. `progression` and `clusters` work for every space.

## Spatial domains (E4.7)

A `domains:` block gives each Visium spot (or any dataset whose object table has positions)
probabilities of belonging to each of `n` spatial domains:

```yaml
select: {cohorts: [REF, AKI, CKD], modality: [visium]}
features: {hvg: 500}
reduce: {pcs: 20, scale: false}     # keep the log scale for spots (below)
integrate: {method: none}
cluster: {resolution: [0.3]}
domains:
  n: 4               # domains (2–50)
  smoothing: 3.0     # the neighbour prior's strength β; 0 turns it off
  dims: 10           # the embedding's first dims
  radius_um: 150     # neighbours: spots of the same section within this (Visium: the six nearest)
  depth: regress     # or none
```

**The model.** Each domain is a Gaussian, with a diagonal variance, over the spots' first `dims`
dimensions of the run's embedding. The neighbour prior is a Potts model fitted by mean field:

    q_ik ∝ π_k · N(y_i | μ_k, σ²_k + t / depth_i) · exp(β · mean over neighbours j of q_jk)

This is the hidden Potts model of HMRF-EM (Zhang et al. 2001). BayesSpace (Zhao et al. 2021) fits
the same prior by MCMC. Taking the mean over neighbours makes β mean the same at a section's edge
as inside it.

Three choices make it work on spots. Each was needed on S5:
- **Depth.** A spot's total counts would otherwise take the first principal component and a
  domain of their own. `depth: regress` removes log(1 + total counts) from the embedding.
  The variance then gains a technical term t / depth, with t estimated per dimension. A shallow
  spot's transcriptome therefore counts for less and its neighbours for more, which is the
  point of smoothing.
- **No z-scores (`reduce.scale: false`).** A spot is a sum of about 7 cells, so composition
  noise is large. Z-scored sparse genes weigh as much as the well-expressed genes that tell
  compositions apart. Spots that, by chance, hold PT cells only then become a domain of their
  own.
- **Diagonal, not full, covariances.** A full covariance per domain lets the chance-pure spots
  claim a domain (on S5, ARI fell from 0.78 to 0.27, even when starting from the truth).

**Two starts.** A mixture's fit depends on its start, and one start can end with a region split in
two and another region lost (it did on the full S5 atlas, ARI 0.66). With smoothing, the fit
therefore runs twice: from k-means on the spots, and from k-means on the spots averaged with
their neighbours. The one with the higher objective is kept, and `domains.json` records its
`start` and `objective`. No planted or known regions are used in the choice.

**Outputs:**
- **`domains.parquet`:** per spot, the dataset, row, donor, position, the most likely domain
  `domain`, its probability `p_max`, and `p_0 … p_{n-1}`. Domains are numbered by size, 0 the
  largest.
- **`domains.json`:** the fit: weights, means, variances, the technical variance,
  log-likelihood, iterations and convergence, mean neighbours, and spots without neighbours.
- **`cells.parquet`** gains `domain`. `total_counts` is kept for every RNA run.

**Reading the probabilities.** Inside a region they can be taken at face value (S5: 98 % of the
spots given ≥ 95 % are right). A spot that straddles a boundary holds two regions' cells, while
the model gives it one domain. Its middling probabilities are therefore overconfident (S5: spots
given 0.6–0.7 are right 43 % of the time). The expected calibration error over all spots is
0.055.

**Comparing cohorts.** The `clusters` outcome with `of: domains` counts each unit's expected
spots per domain: the sum of its spots' probabilities, so an uncertain spot counts towards each
domain by its probability. These are compared with the composition models like cluster counts.
Rows are named `domain k`, and the counts are not whole numbers (noted).

## Spatial gradients and states in spots (E4.7b)

**Gradients.** Name a gradient between two domains, by their numbers in a run of the same spec
(domains are numbered by size, and a rerun with the same spec and seed numbers them the same):

```yaml
domains:
  n: 4
  gradients:
    - {start: 0, end: 3, name: injury}    # e.g. cortex → the injured region
```

Each spot is placed on the axis from the start domain's mean to the end domain's mean, in the
same depth-corrected space the domains use: 0 at the start's mean, 1 at the end's. The value is
then averaged with its neighbours' mean `steps` times (default 2), half its own value and half
theirs. `domains.parquet` gains `gradient:<name>`, and `domains.json` records each gradient's
domains, steps and the distance between the means. Values outside 0–1 are kept.

It is a **gradient of mixtures**: how far a spot's transcriptome has moved from one region
towards another. It is not a trajectory of cells. On S5, the cortex → injury gradient follows
the planted mean PT pseudotime of each spot's cells with r = 0.85, and r = 0.84 on the
low-depth spots. Diffusion pseudotime over the spots did much worse (ρ 0.31), because spot
noise dominates its graph.

**States in spots.** A cell-resolved trajectory reaches Visium through the deconvolution
reference (docs/deconvolution.md, "Trajectory states"). The reference's `states` block splits
one type, such as PT, into pseudotime bins, and splits each bin past the branch by lineage.
Deconvolution then estimates each spot's fraction of each state, and
`deconvolution.spot_states` gives, per spot:
- the type's share;
- each state's share of the type;
- the spot's **mean pseudotime**.

On S5, with PT in 4 bins split past 0.5:
- spot mean pseudotime against the planted one: r = 0.89;
- the failed lineage's share of PT over 150 µm neighbourhoods: r = 0.90 (single spots: 0.65);
- the repaired lineage, in only 67 spots: r = 0.63 over neighbourhoods.

Read states over neighbourhoods or regions: a spot holds about three PT cells.

## An atlas RNA reference and label transfer (E4.8)

snRNA-seq, scRNA-seq and Xenium can be analysed together: the `rna` space takes the genes
every selected dataset measures. Give the technologies as batch keys. A dataset without a key
gets the level `(none)`: snRNA-seq has no panel family, so `panel_family` separates snRNA-seq,
Xenium v1 and Xenium 5K.

A `transfer:` block labels the query cells, such as Xenium, from labelled reference cells:

```yaml
select: {cohorts: [REF, AKI, CKD], modality: [snrnaseq, xenium]}
features: {hvg: 500}
integrate: {method: harmony, batch: [panel_family, site]}
cluster: {resolution: [0.2]}
transfer:
  reference: {modality: [snrnaseq]}     # or datasets: [...]
  query: {modality: [xenium]}
  k: 15
  min_confidence: 0.5
  min_support: 0.1
  exclude_labels: []                    # reference labels to leave out
```

**How a cell is labelled.** Its k nearest labelled reference cells in the integrated embedding
vote, each weighted by 1 / distance. The winning label's share of the vote is the
**confidence**. Below `min_confidence` the cell stays unlabelled (`low confidence`).

**Novel cells.** kNN always finds neighbours, so a cell of a type the reference lacks would
otherwise get a confident wrong label. The run's joint clusters, at the chosen resolution, are
used instead. A cluster's **reference support** is its share of labelled reference cells,
relative to that share over the whole run. Query cells in clusters with support below
`min_support` are `novel` and stay unlabelled.

A distance score (`distance_z`) is reported beside it but not used: on S5 it found a held-out
type at 10 embedding dimensions and missed it at 30 and at 5.

**Outputs.**
- `transfer.parquet`, per query cell:
  - `label`, `best`, `confidence`, `support`, `distance_z` and `status`;
  - each label's probability (`p:<label>`);
  - the cell's own label, if it has one (`own_label`).
- `transfer.json`:
  - the settings and the reference labels;
  - the counts per status and per label;
  - each cluster's support;
  - the query's own labels against the transferred ones, as a cross-tabulation, not as truth;
  - the reference labelled from itself, leaving one donor out at a time: accuracy, recall per
    label and calibration error. This is what to expect where the query resembles the
    reference.
- `cells.parquet` gains `transferred`.

Transferred labels are in the reference's vocabulary. S5's snRNA-seq calls myofibroblasts
fibroblasts, so its Xenium myofibroblasts are labelled fibroblasts too.

## RNA–protein cluster correspondence (E4.9)

An imaging analysis and an RNA analysis each have their own clusters. The correspondence says
which protein cluster is which RNA cluster, from up to three independent links:

```python
from metaatlas.unsupervised.correspondence import correspond
pairs, matches, info = correspond(catalog, imaging_run_folder, rna_run_folder,
                                  mapping=None)   # {label: hierarchy node}, to compare labels coarser
```

| Link | Needs | Score per (protein cluster, RNA cluster) |
|---|---|---|
| **markers** | imaging channels whose HGNC target the RNA run measures (at least 2) | each cluster's mean of each target (the imaging space's scaled intensity; the RNA's log CP10k or counts per area), z-scored across its run's clusters; the Pearson correlation of the two profiles (−1 to 1) |
| **labels** | labelled cells in both runs | the cosine similarity of the clusters' label compositions, after `mapping` (0 to 1) |
| **cells** | post-Xenium IF: an object table with a `xenium cell` column, on the same region as a Xenium dataset in the RNA run | for the linked cells, the share of the protein cluster's cells in the RNA cluster, corrected for chance: (P(r \| p) − P(r)) / (1 − P(r)), floored at 0 |

The same-cells link is the strongest: the same cells, not similar ones. Its score is 0 for
random links, and a protein type split into several clusters scores each of them fully.

**The match.** Each protein cluster's match is the RNA cluster with the best mean of its
available scores (markers rescaled to 0–1). Its **confidence** is the margin over the second
best. Where the links name different RNA clusters, the cluster is flagged (`disagree`).

**Outputs** (`<store>/analyses/correspondence/<imaging run>--<RNA run>/`):
- `pairs.csv`: every pair, each link's score and the combined score;
- `matches.csv`: per protein cluster, the match, its score and confidence, each link's own best,
  and the flag;
- `summary.json`: both runs and analyses, the links used, the shared targets, the share of
  labelled cells, and the linked objects per post-IF dataset with the counts per pair.

**The post-Xenium IF table** (the provisional E1.12 format): an IBIF napari measurement table
with one more column, `xenium cell`, holding the Xenium cell id (`cell_id` in the bundle's
`cells` table) that each object was measured in. Ingest it as modality `multiplex-if` on the
Xenium dataset's region. The object table then has `objects: xenium cell`, and the link is made
per region.

## Cell states

A state is one of:
- `labels`: the cells' labels;
- `clusters`: clusters of the run, with `resolution` (the chosen one if left out);
- `rule`: a marker rule over the space's values, `"LRP2 > 4 and HAVCR1 < 3"`. These are log CP10k
  (RNA), log counts per 100 µm² (Xenium), or scaled arcsinh intensities (imaging; 1 is a site's
  99th percentile).

Any of them can be restricted with `within: <state>`. States are written inline or registered as
versioned records (`StateRegistry.of(catalog).register(CellState(...))`) and named
`name@version`. Two more kinds (E4.15):
- `node`: a node of the atlas hierarchy and every node below it. The spec names the hierarchy
  version (`hierarchy: kidney@3`), and the run records it. A cell belongs to a node when its
  label, from any source, maps to the node or a descendant.
- `labels` with `source`: labels from an annotation source, such as an earlier run's clusters
  (`cluster:<analysis>/<run>@<resolution>`) or an IBIF napari clustering.

The same cells give the same states, and the same trajectories, whichever kind defines them
(VV-UNS-12).

## Clusters as annotations, and new hierarchy nodes (E4.5, E4.16)

A run's clusters become an annotation source with `metaatlas annotations from-run STORE NAME`.
IBIF napari's Cytometry clusters come in with
`metaatlas annotations import-napari STORE DATASET derived.csv [--workspace W] [--as-run NAME]`;
with `--as-run`, they also become a run of the same kind as a metaatlas analysis.

A cluster that is not yet in the hierarchy can be proposed as a new node:

```bash
metaatlas analyses candidates STORE kidney-states --hierarchy kidney@2        # the screen
metaatlas analyses propose STORE kidney-states 6 --node Myofibroblast --parent Fibroblast \
    --hierarchy kidney@2 --author curator-a
metaatlas analyses review STORE <proposal> accept --reviewer reviewer-b        # not the author
```

The proposal carries an evidence pack:
- stability across seeds and left-out donors;
- the share of the cluster from any one donor, site or dataset;
- the donors and technologies it covers;
- its share of the parent;
- its separation from sibling clusters (silhouette);
- markers against the siblings, tested over donors (paired t, BH);
- a suggested Cell Ontology term.

A candidate must pass five checks: stable, not dominated by one level of a key, enough donors,
distinct, and part of its parent. Accepting it writes a new hierarchy version, which adds the
node and maps the cluster's source label to it. The author can't accept their own proposal.
Integrations and analyses name the hierarchy version they used (VV-UNS-13).
`metaatlas hierarchy register|list|show` manages the versions.

## Marker comparability (E4.17)

Imaging datasets pool a marker by its HGNC target. With `features.comparability: records`, only
markers with an accepted comparability record are pooled; the rest are listed as excluded
("no accepted comparability record"). The default, `assume`, pools every shared target.

```bash
metaatlas markers propose STORE CD44 --author site-lead-a --key site
metaatlas markers review STORE <proposal> accept --adjudicator reviewer-b
metaatlas markers status STORE
```

The evidence compares the marker's intensity quantiles and its profile across cell types between
sites. It suggests acceptance when the per-type profiles correlate (r ≥ 0.8) between every pair
of sites. A second person adjudicates; a proposal can also be held undecided (VV-UNS-14).

## Sketching and where a run runs (E4.0)

For millions of cells, `sketch: {cells: 200000}` runs the pipeline on a sketch stratified by
dataset (at least `floor` cells each), then projects every other cell:
- onto the sketch's PCA;
- with each batch's integration shift;
- into clusters, by its `k` nearest sketched neighbours, with a `projection_confidence`;
- along pseudotime, the same way.

The cells table marks the `sketched` cells. Sketching isn't available together with domains,
transfer or scVI.

`compute: {executor: local|slurm, device: cpu|gpu}` says where `metaatlas analyses submit`
runs it:
- `local`: a separate process;
- `slurm`: an sbatch job built from a SLURM config, with `--gres=gpu:1` for `device: gpu`.

Every route runs the same `python -m metaatlas.unsupervised.submit STORE REF`, so the results do
not depend on where the run happened; `compute` is not part of the spec's hash. Jobs are listed
by `metaatlas analyses jobs` (VV-UNS-10).

## scVI (E4.2)

`integrate: {method: scvi, latent: 10, epochs: null}` replaces the PCA + Harmony embedding with
scVI's latent space, trained on the raw counts of the chosen genes. The batch keys are joined into
one covariate, and training runs on `compute.device`. This is for RNA and Xenium only and needs
the `scvi` extra. Trajectories within a scope still use Harmony on their own PCA.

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
like cell types, and written to `clusters.csv`. With `of: domains`, it counts a run's spatial
domains instead: each unit's expected spots per domain (see Spatial domains).

### along_pseudotime

The outcome tests whether a gene changes along the trajectory differently between cohorts (a
cohort × pseudotime interaction), with the donor as the unit:
1. **Cells:** the trajectory's cells, or with `lineage: <end state>` those on that lineage (weight
   ≥ 0.5, trunk included, pseudotime along it).
2. **Bins:** the cells are binned by pseudotime (`bins`, default 5). Per unit and bin, a
   pseudobulk of `genes` (default: every measured gene) and of the whole library.
3. **Slope per unit:** how the unit's log2 CPM departs from a curve all units share, as a slope
   over the bins' centres. The curve is a smooth function of pseudotime (4 degrees of freedom),
   fitted together with a level per unit, weighted by cells. Bins with fewer than `min_cells`
   cells are left out, and a unit needs `min_bins` bins. So units placed differently along pseudotime do not
   differ for a gene whose curve is not a line. In simulations with a gene that rises and falls 6-fold
   and groups placed differently, 3 % of tests without a real difference were significant at 5 %;
   taking off each bin's mean instead gave nearly all. With a very sharp curve (20-fold within a
   fifth of the axis) it was 8 % with 5 bins and none with 10: use more bins for such genes. A
   strong real difference in one group bends the shared curve, so check the direction of a weak
   difference in the other groups on the plot.
4. **Test:** the slopes are compared between groups with an OLS fit, gene by gene, then
   corrected for multiple testing.

The experiment writes `along_pseudotime.csv` (unit × bin × gene).

### Provenance

The run's `run.json` names the analysis run each outcome used (`analysis_runs`).

## In the GUI (E4.12)

The **Analyses** section opens a run and has five tabs:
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
- **Tissue:** a spatial dataset of the run (Xenium, imaging), with its cells at their positions,
  coloured by cluster, label, a state or pseudotime.
- **Correspondence:** a stored RNA–protein correspondence (E4.9), shown as a heat map of protein
  × RNA clusters by the combined link score, with each protein cluster's match, its confidence,
  and whether the links disagree.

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

`add(technologies=("xenium", "imaging"))` measures the same donors' positions again (E4.1):
- **Xenium:** a section per donor, alternately on a v1-sized panel (121 genes) and a 5K-sized one
  (300 genes). Counts scale with cell area, and each panel family has its own probe efficiency
  per gene.
- **3D cytometry:** a dataset per donor, with 18 markers plus cell volume (PT cells swell with
  injury). Each site has its own panel: channel order, reagents, a CD3 clone, KIM-1 under its
  alias, and a gain per marker. Each staining run adds its own gain. SOX9 is on one site's panel
  only.
- **Post-Xenium IF** (`post-xenium-if`, with `xenium`; E4.9): every third Xenium section stained
  again, measured in its Xenium cells. 13 markers (the identity markers and the programmes' named
  genes); the registration keeps 92 % of the cells and links 5 % of the objects to a neighbouring
  cell (the truth keeps both ids). Each type's first RNA marker gene is named for the protein its
  identity marker targets, so markers can be compared by target.

`add(technologies=("visium",))` adds a Visium section per donor (E4.7), Space Ranger outs over a
1.3 mm field in the quick suite (2 mm in full). It plants:
- **four regions:** cortex; glomeruli as disks; an injured region whose radius grows with the
  donor's injury; a fibrotic band whose width grows with the donor's failed repair (`VISIUM_DOMAINS`
  gives each region's cell-type composition);
- **about 7 cells per spot:** a spot's counts are the sum of its cells' profiles;
- **an injury gradient:** PT injury and endothelial activation fall over one injured-region radius
  from its centre;
- **noisy spots:** 15 % of the spots at a tenth of the depth.

The truth per spot (`truth/s5/<dataset>.spots.csv`): the region at its centre, cells per type and
per PT state, the PT cells' mean position, the distance from the injured centre, and whether it
is noisy.

| Requirement | Result on the quick suite |
|---|---|
| VV-UNS-01 | PCA equals NumPy's SVD, Harmony equals harmonypy, Leiden equals leidenalg, and a rerun is identical |
| VV-UNS-02 | Harmony brings the site mixing to the control's level and keeps the types apart. An integration that merges PT and endothelium is flagged |
| VV-UNS-03 | Clusters recover the planted populations, myofibroblasts included: snRNA-seq ARI 1.00. Xenium ARI: 5K 1.00, v1 0.98, both panels on shared genes 0.98. 3D cytometry ARI: Leiden 1.00, k-means on the identity markers 1.00. SOX9 is left out and listed |
| VV-UNS-04 | The artefact is one cluster, flagged as one donor's. The chosen resolution is stable across seeds and with donors left out |
| VV-UNS-05 | Full atlas. snRNA-seq: PT pseudotime ρ 0.98 with the planted position, 99.8 % of nuclei given one, branches 99.8 % right past the branch point, endothelial ρ 0.93. Xenium: PT ρ 0.91, branches 93 %, endothelial ρ 0.82. 3D cytometry: PT ρ 0.96, branches 99 %, endothelial ρ 0.90. The limit is 0.8 for Xenium and imaging. **The Xenium endothelium is close to its limit:** over six random draws of start cells ρ is 0.79 to 0.82, and a linear fit to the planted positions themselves reaches only 0.84 on these sparse counts. It uses `neighbours: 100`, chosen on this atlas, and the quarter of start cells averaged was chosen on it too |
| VV-UNS-08 | Domains on S5's Visium sections (full atlas, 23,550 spots): ARI 0.81 against the planted regions (92 % of spots right), each region its own domain, the same as the fit started from the truth. Smoothing raises ARI from 0.41 to 0.81 (noisy spots: 0.41 to 0.79); smoothing 0 is the plain mixture. Expected calibration error 0.048; 99 % of confident spots inside regions are right. Per-donor shares follow the planted ones (r 0.95–0.98). The experiment's counts are the probabilities' sums, and the injured domain's AKI excess is found (propeller q 3 × 10⁻¹²). The cortex → injury gradient follows the spots' planted PT pseudotime (r 0.88; noisy spots 0.87). Against a reference with PT's trajectory states, each spot's mean pseudotime follows the planted one (r 0.90), and the failed lineage's share over neighbourhoods follows it too (r 0.94) |
| VV-UNS-07 | Post-Xenium IF (7 sections) and 3D cytometry, each against the Xenium and snRNA-seq runs: every protein cluster matched to an RNA cluster of its planted type (100 % of the protein cells in all four pairings). On the post-IF sections the same cells alone recover them (100 %, with 5 % of the objects linked to a neighbouring cell); shared markers alone (17 targets) and labels alone do too. With the links shuffled, the best same-cell score is 0.15; the weakest real cluster's best is 0.89 |
| VV-UNS-15 | snRNA-seq and Xenium (v1 and 5K) in one embedding on 121 shared genes: 99.9 % of the labelled Xenium cells are right (v1 99.8 %, 5K 99.9 %), with 100.0 % labelled. Calibration error 0.0015; the reference's leave-one-donor-out accuracy 99.7 %. With podocytes left out of the reference, 99.1 % of the Xenium podocytes are flagged novel and no other cell is |
| VV-UNS-11 | The Analyses views come through declared endpoints with contract cases and valid plot specifications. They show the run unchanged: positions, clusters, LRP2 against an independent log1p CP10k, and progression and cohort lines exactly |
| VV-UNS-12 | Full atlas. States from marker rules, a source's labels, hierarchy nodes and clusters all recover both lineages: PT ρ 0.98, branches 99.8 % right, 99.8 % of PT cells given a pseudotime, endothelial ρ 0.93. Rules, labels and nodes that hold the same cells give identical states and trajectories |
| VV-UNS-09 | **One criterion is missed on the full atlas, by Visium:** the share of PT past the branch point on the failed-repair lineage, r 0.53 with what the donor's section holds, against a limit of 0.60 (snRNA-seq 0.94, Xenium 0.71, 3D cytometry 0.87, limit 0.70). Donor mean pseudotime passes: snRNA-seq r 0.99, Xenium 0.99, 3D cytometry 0.99, Visium 0.88 (limit 0.80). Visium is judged against the PT cells planted in the donor's own section, the other technologies against the donor's planted value. A section's regions differ at the same donor position, so its own cells follow the donor's value only with r 0.91 (position) and 0.69 (failed share), before any deconvolution. Against the donor's values, Visium reaches 0.77 and 0.48. The other criteria pass: no pair of technologies disagrees, shuffled donors are found, and injured-region PT is further along in all 50 donors |
| VV-UNS-06 | Per-donor progression follows the planted donor positions, and the planted AKI and CKD shifts are detected. The donor-level test holds its level under permuted cohorts; a test pooling cells does not. Along pseudotime, the planted SPP1 × AKI interaction is found (q 6 × 10⁻¹⁹), on the full atlas 5.1 % of the other gene tests reach p < 0.05, and the slope test holds its level under permutation (5.0 %) |

**Still to come:**
- R fixtures (Harmony, Slingshot);
- `along_pseudotime` with imaging intensities;
- the GUI's remaining views: UMAP for display, the correspondence view, tissue maps of domains, gradients and states, and transferred labels;
- clusters of a joint analysis as a deconvolution reference's types (the rest of E4.8);
- the last integrated deliverable (E4.10: one trajectory seen by several technologies).
