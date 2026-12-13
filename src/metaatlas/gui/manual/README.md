# metaatlas user guide

metaatlas brings many imaging and omics datasets together as one atlas. You browse it by
cohort, donor, tissue and dataset. You run the same dataset pipeline over many cohorts and
compare the groups, with the donor as the unit. And you put the modalities side by side.

This guide covers the desktop application. Everything it does can also be done from the
command line (`metaatlas --help`), and every action calls the same service.

## Contents

1. [Starting](#1-starting)
2. [The panel](#2-the-panel)
3. [Atlas](#3-atlas)
4. [Cohorts](#4-cohorts)
5. [Datasets](#5-datasets)
6. [Genes](#6-genes)
7. [Analyses](#7-analyses)
8. [Pipelines](#8-pipelines)
9. [Experiment designer](#9-experiment-designer)
10. [Runs](#10-runs)
11. [Results](#11-results)
12. [Integration](#12-integration)
13. [Export](#13-export)
14. [Working with a server](#14-working-with-a-server)

## 1. Starting

```bash
pip install "metaatlas[gui]"            # the application (Qt, matplotlib)
metaatlas gui path/to/store             # a store folder (or a database URL with --store-dir)
metaatlas gui --server http://host:8765 # a metaatlas server (see section 12)
metaatlas gui                           # the store or server you used last
```

To try it without data of your own, make the demo store first. It holds the synthetic kidney
atlas with one experiment and one integration already run:

```bash
metaatlas-vv demo demo
metaatlas gui demo/store
```

**Docking into napari:** to have **Open in IBIF napari** use an existing viewer, dock the
panel there:

```python
from metaatlas.gui.panel import dock
from metaatlas.service import LocalService
dock(viewer, LocalService.open("path/to/store"))
```

## 2. The panel

The panel works like IBIF napari's:
- **The buttons:** one row of icon buttons, one per section. Hover over a button to see its name
  and what it does.
- **The title:** the current section's name is shown under the buttons.
- **The guide:** **?** opens this guide, with a Find box.

The sections lead into each other:
- a dataset in the atlas tree opens in **Datasets**;
- a donor's point on a results plot lists that donor's datasets;
- **Run** in the designer shows the job in **Runs**.

Errors appear in red at the bottom of the section.

## 3. Atlas

![The atlas browser](images/atlas.png)

**The tree.** It runs Atlas → Cohorts (and All donors) → Donors → Specimens → Regions →
Datasets.
- **Counts:** the number beside each node is the number of datasets under it that pass the
  filters.
- **Filters:** search text, release, modality, QC and site.
- **Opening a dataset:** double-click it to open it in **Datasets**.

**The coverage grid.** Each donor has one row per modality:
- **present:** blue;
- **only failed QC:** orange;
- **missing:** grey.

Click a cell to show only that donor in the tree.

## 4. Cohorts

![The cohort builder](images/cohorts.png)

**The table.** The existing cohorts, each with its size and its definition: a static list, a
query, or both.

**Comparing cohorts.** Tick cohorts to compare their covariate balance:
- donors per sex, age band and site;
- the numeric covariates (mean, SD and range).

**A new cohort.**
1. Give it an id.
2. Give a donor query, such as `sex == "female" and cov.egfr < 60`, and/or a list of donor ids.
3. Press **Preview**. Its members appear, and the cohort joins the balance plots as *(draft)*.

Cohorts are curated records, so a new cohort is saved through the manifest. **Copy manifest
row** puts the cohort on the clipboard as a row of `cohorts.csv`.

## 5. Datasets

![A dataset](images/datasets.png)

**Finding datasets.** Search with a query, such as `modality == "3d-cytometry" and qc ==
"passed"`, then select a dataset. Its tabs:

| Tab | What it shows |
|---|---|
| Metadata | the dataset, specimen, region and donor fields |
| Channels | the channel → reagent → marker map, with clone and RRID |
| Files | paths, roles, formats, sizes and SHA-256 checksums |
| Objects | objects per cell type in its object table |
| Results | the experiment runs that used it (double-click to open one) |
| QC | Xenium datasets only: QC passed or failed, the reasons, and every metric with its limit |
| Spatial | Xenium: the cells at their positions (µm), coloured by cell type or by a gene's counts. Visium: the spots at their true size over the tissue image |

![A Xenium section coloured by LRP2](images/datasets-xenium.png)

**Spatial (Xenium).**
- **Colouring:** **Cell type** colours the cells by type. To colour by a gene, type the
  start of its name, then pick it from the list of genes on the dataset's panel, or press
  Enter.
- **Genes off the panel:** a gene the panel does not have is refused with a message. It is
  not shown as 0.
- **Large sections:** above 20,000 cells, the cells are binned on a grid. Each bin shows its
  mean count, or its most common cell type.

![Xenium QC](images/datasets-xenium-qc.png)

**QC (Xenium).** One row per metric, with its value, its limit and whether it passed. A dataset
that fails names the metrics that failed. The same table comes from `metaatlas xenium qc`.

![A Visium section coloured by each spot's dominant deconvolved type](images/datasets-visium.png)

**Spatial (Visium).**
- **What is drawn:** each spot under tissue is drawn at its true diameter (55 µm) and
  position over the H&E. **Image** picks the lowres or hires image, or none.
- **Colouring:** **Cell type** colours the spots by Space Ranger's cluster. These clusters
  are tissue domains, not cell types: a spot holds several cells. Gene colouring works as for
  Xenium.
- **Deconvolution:** when deconvolution results are stored for the dataset
  (`metaatlas deconvolution import`), **Deconvolution** colours the spots by a type's
  proportion, or by each spot's dominant type. The method and reference are named on the plot.
- **In napari:** **Open in IBIF napari** adds the hires H&E, scaled to µm, and the spots as
  points 55 µm across, with every spot's columns as properties.

![Spatial statistics of a Visium section](images/datasets-visium-stats.png)

**Spatial statistics (Visium).** Enter genes (or leave the box empty for every gene; the
highest are shown), pick a deconvolution result and a radius, and press **Compute**.
- **Moran's I:** the spatial autocorrelation of each gene, shaded by its z-score.
- **Enrichment:** for each pair of deconvolved types, whether the second is more (red) or less
  (blue) common than chance around the first.
- **Drill-down:** click a gene's bar to map it, or a cell of the matrix to map its *from* type.

**Open in IBIF napari** opens the dataset in napari, in the same process:
- its IBIF napari workspace, if the object table came from one, or else its image files;
- its objects as points at their centroids, at the dataset's voxel size, coloured by cell
  type, with every feature as a property.

For a Xenium dataset this shows its cells. The bundle's own images and cell boundaries will open
once IBIF napari has its Xenium reader.

![A snRNA-seq dataset's UMAP](images/datasets-embedding.png)

**Single-cell datasets (snRNA-seq, scRNA-seq).** Two more tabs:
- **Embedding:** the UMAP (or PCA, or any embedding in the file), coloured by cell type or, after
  typing a gene and pressing Enter, by its counts.
  - **Large datasets:** above 50,000 cells, the cells are binned. Clicking a bin lists its cells
    below the plot.
- **QC:** for each QC metric in the file (total counts, genes per cell, doublet score…), its
  median and the number of cells outside median ± 3 MAD. Select a metric to see its
  histogram, with those bounds drawn.

## 6. Genes

![Genes across datasets](images/genes.png)

Genes across the datasets of a selection.

**The selection** (left):
- **Cohorts:** each donor's group.
- **Modalities:** snRNA-seq by default.
- **Types:** the datasets' own labels, or atlas types through an integration run, at a depth
  of the hierarchy.

**The views:**
- **Dot plot:** type genes, separated by commas; the list beside them suggests symbols, with the
  genes the atlas measures first. Per gene and type, the dot's size is the fraction of cells
  that detect the gene, and its colour is the mean (log1p counts per 10,000), scaled per gene.
- **Heat map:** the same means as a grid. With one type given, it shows genes × donors instead:
  each donor's pseudobulk log2 CPM within that type.
- **Violin:** the first gene, per type and cohort.
  - **Cells:** shown as boxes (quartiles, with the range as a line).
  - **Donors:** one dot per donor, its mean, because donors are the replicates.
  - **Comparing two cohorts:** choose them, and the pseudobulk test of each type is in the
    title and the table below (voom, with the donor as unit; Statistics).

Cells of datasets that do not measure a gene, such as a Xenium panel without it, are left out
for that gene, never counted as 0.

## 7. Analyses

![An analysis run's embedding, coloured by PT pseudotime](images/analyses-pseudotime.png)

The Analyses section shows unsupervised analysis runs (`docs/unsupervised.md`). Pick a run in
**Run**; it has three tabs.

**Embedding.** The first two integrated (Harmony) or PCA dimensions of every cell.
- **Colour:** the chosen clusters, a resolution's clusters (`cluster@0.5`), the cells' own
  labels, donor, cohort or dataset, a state (`state:PT failed`), or a trajectory's pseudotime
  (`pseudotime:pt`; cells outside its scope are grey).
- **A gene:** type it in the box beside **Colour** and press Enter to colour by its log1p counts
  per 10,000.
- **Space:** the integrated embedding or the PCA before integration, to see what integration
  changed.
- **Large runs:** above 50,000 cells the cells are binned.

![Cluster stability, markers and flags](images/analyses-clusters.png)

**Clusters.**
- **Summary line:** the chosen resolution, how well batches mix before and after integration
  (iLISI), and how well labels separate (silhouette).
- **Stability:** for each resolution, the agreement (ARI) between Leiden seeds and with a share
  of donors left out. Click a resolution to recolour the embedding by its clusters.
- **Markers:** the top genes of each cluster (log2 fold against the other cells).
- **Cluster table:** cells and donors per cluster. A cluster made mostly of one donor's or one
  dataset's cells is flagged: it is more likely a batch than a cell type. In the demo, cluster 7
  is one donor's 69 cells.

![Each donor's progression along the PT trajectory](images/analyses-lineages.png)

**Lineages.**
- **Progression:** each donor's mean pseudotime along a trajectory, by cohort. One point is
  one donor; click a point to open the donor in the Atlas.
- **A gene along pseudotime:** pick the gene; one line per cohort over one point per donor and
  pseudotime bin. The statistics of both come from an experiment (`progression` and
  `along_pseudotime` outcomes), not from this view.

## 8. Pipelines

![The pipeline registry](images/pipelines.png)

**The registry.** It lists every pipeline version. Select one to see its spec and input
contract (modalities, QC, channel roles, voxel-size ranges). **Versions** compares two
versions field by field.

**Import…** registers a pipeline from either of these files:
- a pipeline spec (YAML or JSON), as IBIF napari exports it;
- a vtea-core `.vtea.json` protocol, which becomes a one-step vtea-core pipeline.

Importing the same content again does not make a new version.

## 9. Experiment designer

![The experiment designer](images/designer.png)

The five tabs build an experiment step by step:

| Tab | What you set |
|---|---|
| 1 Pipeline | name, release, and where the objects come from: the ingested object tables, or a registered pipeline |
| 2 Cohorts | the groups; modalities; QC |
| 3 Outcomes | cell type composition, and a feature (e.g. `objects: CD68 mean`) of chosen cell types |
| 4 Design | contrasts (`AKI-REF` means AKI against the reference), covariates, batch, composition models |
| 5 Executor | serial, local or SLURM, and workers |

The buttons:
- **Check:** lists what is missing.
- **Plan:** shows what would run.
  - **Datasets:** which ones are used, and why the others are not.
  - **Batch confounding:** Cramér's V between batch and group.
  - **Warnings:** anything to look at before running.
- **Save YAML… / Open YAML…:** save the experiment as YAML, or load one. It is the same file
  as `metaatlas experiment run` uses.
- **Run:** starts the experiment in the background and opens **Runs**.

## 10. Runs

![Runs](images/runs.png)

The section has three lists:
- **Background jobs:** the experiments and integrations started from the GUI, each with its
  state and any error.
- **Pipeline runs:** these include runs started from the command line.
- **Datasets of the selected run:** for each dataset, its state, its steps (with how many were
  cached) and any error.

The view refreshes every two seconds. **Cancel run** asks a pipeline run to stop before each
dataset's next step.

## 11. Results

![Results](images/results.png)

Choose an experiment run on the left. Then choose the outcome, contrast and model, and
optionally a cell type and a colour. The plot tabs:

| Plot | Shows |
|---|---|
| Forest | each cell type's estimate with its 95% interval; significant ones (q < 0.05, or credible for the Bayesian model) in orange |
| Composition | stacked proportions per donor |
| Volcano | estimate against −log10 p, for every test |
| Donor values | a feature's mean per donor, by group, coloured by a covariate |
| Tests | every test: estimate, interval, p, q and warnings |

**Every point is clickable.**
- **A donor's point:** lists that donor's datasets in the run; double-click one to open it.
- **A cell type:** lists its tests across contrasts and models.

The models and their scales are described in the statistics documentation
(`docs/statistics.md`).

## 12. Integration

![The mapping editor](images/integration.png)

**Mapping editor.** It edits the atlas cell type hierarchy and how each source's labels map
onto it.
- **Adding a node:** give a name, a Cell Ontology term and a parent. Type a few letters in the
  CL box (e.g. *podocyte*) to look the term up.
- **Mapping labels:** the lower table lists every label found in the object tables, with its
  source (e.g. `anndata:cell_type` or `ibif-napari phenotype`), its object count and its
  current mapping. Select a label, choose a node and press **Set**.
- **Unmapped labels:** to leave a label unmapped, choose *(unmapped)* and give the reason (e.g.
  doublets).
- **Checking:** problems (an unknown parent, an invalid CL term, a cycle) are shown at once.
- **Saving:** **Save hierarchy…** writes the YAML that an integration spec names.

![Concordance](images/integration-results.png)

**Results** shows an integration run:
- **Concordance:** for a node at a depth, the donors' proportions in the two modalities
  against each other (with the identity line), and the Bland–Altman plot. Below them, the bias
  of every node with its interval.
- **Donor × modality table:** one row per donor. A modality the donor lacks is empty (NA), never
  0.
- **Missingness:** why each donor lacks a modality.

![Niches of an integration run](images/integration-niches.png)

**Neighbourhoods.** For a run with niches (`docs/integration.md`), the **Neighbourhoods** tab
shows:
- **Modality:** the niche proportions per donor for each modality, including
  `visium:corrected` when the spot bias correction ran.
- **Composition:** niche × cell type. Click a niche to show its concordance between modalities.
- **Niches per donor:** click a donor's bar to open their section's niche map.
- **Niche map:** Visium spots at their true size over the H&E, or imaging window centres,
  coloured by niche.
- **Spot bias factors:** each type's factor, its donor-bootstrap interval, and whether it was
  applied.

## 13. Export

![Export](images/export.png)

**Figures.** Every plot shown in the other sections is offered here.
- **Save figure…** writes SVG, PNG or PDF.
- **Save specification…** writes the plot's specification (Vega-Lite JSON). It opens in the
  Vega editor and, later, in the web application.

**Experiment runs.**
- **Save report…:** the statistics report (Markdown).
- **Save tables…:** every test (CSV).
- **RO-Crate…:** copies the whole run folder (spec, design, aggregates, statistics,
  provenance) with an RO-Crate description.

## 14. Working with a server

A store can be served to the desktop application on other computers, and later to the web
application:

```bash
pip install "metaatlas[server]"
metaatlas serve path/to/store --host 0.0.0.0 --port 8765
metaatlas gui --server http://that-computer:8765
```

The desktop works the same against the server, because every section calls the same service
as it does in-process. The API is described at `http://that-computer:8765/docs`.

**Desktop-only:** **Open in IBIF napari** needs napari on the computer that holds the data.

**No access control yet:** the server is for one user on a trusted network. Accounts, roles
and an audit log come with server mode (M8).
