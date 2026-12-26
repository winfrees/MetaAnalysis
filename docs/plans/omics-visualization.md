# Plan: visualising single-cell and spot-based spatial transcriptomics

metaatlas reads single-cell and single-nucleus RNA-seq (AnnData) and spatial transcriptomics
(SpatialData; Xenium in `docs/plans/xenium.md`). It uses them for composition, features and
integration. It cannot yet **show** them the way people who work with these data expect:
- embeddings coloured by cluster or gene;
- dot plots of marker genes;
- violins;
- for spot-based data such as 10x Visium, the spots on the H&E image coloured by gene,
  cluster or deconvolved cell type.

This plan adds those views to the GUI (M7's sections and plot specifications), with the
statistics guard-rails of the atlas:
- cells are shown, but groups are compared per donor;
- spots are mixtures, so cell types come from deconvolution, stated as such.

**Status:** built on synthetic data (extension **E2**, after M7). It shares the expression store with E1
(Xenium). The requester's answers are recorded in §0 (2026-11-29).

**Step 1 is built** (2026-12-07): the single-cell views. It covers:
- E2.1: embeddings from the files' `obsm` in the expression store, and the embedding view,
  binned above 50,000 cells, with drill-down to a bin's cells;
- E2.2: gene search, dot plot, heat map (per type, or per donor within a type), and the
  donor-aware violin with its pseudobulk test;
- E2.3: single-cell QC histograms with median ± 3 MAD bounds;
- a new Genes section, Embedding and QC tabs in Datasets, and tier S3 with a planted UMAP,
  PCA and doublet score;
- VV-VIZ-01, 02, 06 and 07.

The violin is drawn as a box with donor dots, because the plot subset has no density
transform; a web client can draw true violins from the same data. The curator-set QC
thresholds of E2.3 are replaced for now by median ± 3 MAD; thresholds stored in the catalogue
come later.

**The Visium step is built** (2026-12-10). It covers:
- E2.4: a Space Ranger adapter (`io.visium`: both position layouts, the `.h5` or MEX matrix,
  clusters as tissue domains), spots in µm with their geometry kept with the object table;
  the spot map (`/datasets/{id}/spots`) with spots at their true 55 µm over the H&E; and an
  image endpoint (`/datasets/{id}/image`) that returns a crop in µm, downsampled to a
  requested size (a tile);
- E2.7: tier S3b, with Space Ranger outputs over the synthetic donors, a synthetic H&E with
  every nucleus drawn, counts summed from each spot's cells, a planted HAVCR1 effect, and
  perfect and noisy deconvolution tables ready for E2.5;
- E2.8: Open in IBIF napari for Visium, with the hires H&E scaled to µm and the spots as a
  Points layer 55 µm across;
- VV-VIZ-03.

See [`../visium.md`](../visium.md).

**Deconvolution import is built** (2026-12-10), the first half of E2.5:
- results stored per dataset as `method@reference`, checked at import, proportions or
  abundances;
- mapping onto the hierarchy, with unmapped columns listed and left out;
- spot modalities in integrations (`deconvolution:`), so Visium joins the donor table and
  concordance;
- spot maps coloured by a deconvolved proportion or dominant type;
- VV-VIZ-04 and 05.

Pies per spot are left for the web client, because Vega-Lite's arc mark has no data-unit
size; the dominant type is drawn instead.

**References and deconvolution pipelines are built** (2026-12-10): E2.10 and the second half of E2.5.
- `metaatlas reference build`: references from the catalogue's single-cell datasets.
  - Types are taken at a hierarchy depth.
  - Unresolved cells are counted.
  - Weak types are coarsened by `min_cells` and `min_donors`, with the merges reported.
  - Signatures are per-dataset scaled.
  - The cells are written as MEX and as h5ad.
  - Versions are immutable and content-addressed.
- The `deconvolution` pipeline adapter.
  - It runs on each Visium dataset through the engine, with the method, settings, reference
    and data checksums in the cache key.
  - Results are stored with their provenance.
  - Methods: `nnls` built in; RCTD, cell2location and ENIGMA through shipped wrappers, with
    environment files and a `dry_run` setting.
- VV-VIZ-08 and 09.
- How-to: [`../deconvolution.md`](../deconvolution.md).

Two departures from the table in §4:
- **The reference builder is a command, not an engine step.** It reads many datasets at once
  and writes one artefact, while engine steps run per dataset. It is versioned and
  content-hashed all the same, and the deconvolution step names its version.
- **Deconvolution is an adapter of its own**, `deconvolution`, rather than a bare
  `external-command`. The adapter prepares the spots and the reference, and stores the result;
  the methods still run as external commands.

The wrappers have been dry-run, but not yet run against installed RCTD, cell2location and
ENIGMA packages (see the status note in deconvolution.md).

**Spatial statistics are built** (2026-12-11): E2.6, `stats.spot_spatial`.
- Moran's I per gene over spots, with the randomisation variance.
- Neighbourhood enrichment between deconvolved types, from proportions (a soft version of M5's
  cell statistic, identical to it for one-type spots), against a spot-permutation null.
- Both as experiment outcomes (`spatial` with `source: spots`, and `autocorrelation`), a
  Datasets tab, and the endpoint `GET /datasets/{dataset}/spatial-stats`.
- VV-VIZ-11. How-to: [`../visium.md`](../visium.md#spatial-statistics-e26).

E3's Visium parts are built too (see the E3 plan).

**VV-VIZ-10 is built** (2026-12-12): tier S3b can write matched snRNA-seq sets with a planted
per-type nuclear share of RNA (`visium.NUCLEAR`). `deconvolution.reference_agreement` compares
two references' results per type. On sections, the snRNA-seq bias is as expected from the
shares, the scRNA-seq reference removes it, and the comparison recovers the shares within 10%;
see [`../deconvolution.md`](../deconvolution.md#verification).

**The region summary view is built** (2026-12-12; VV-VIZ-12). A gene or a deconvolved
proportion is shown per UBERON region and donor (`views.region_summary`, `POST /region-summary`,
Genes → By region); see [`../visium.md`](../visium.md#region-summary).

**E2 is complete** apart from what needs real data or installed methods: running the RCTD,
cell2location and ENIGMA wrappers against their packages.

## 0. Answer that shapes this plan (2026-11-29)

| Question | Answer | What it changes |
|---|---|---|
| Which deconvolution methods first? | **ENIGMA, cell2location and RCTD** (confirmed 2026-11-29) | These three come first (§4, E2.5) |
| The default deconvolution reference | **The atlas's snRNA-seq, at the deepest level of the hierarchy** (2026-11-29) | The default pipelines build their reference from the atlas's snRNA-seq datasets of the experiment's release, annotated at the hierarchy's leaves (E2.10). Proportions at coarser levels are sums over the hierarchy, so they stay consistent with every other modality (VV-INT-04) |
| A scRNA-seq reference where the atlas has one? | **Yes** (2026-11-29) | Where the atlas has scRNA-seq for the hierarchy's types, a **scRNA-seq reference** is offered beside the default snRNA-seq one (E2.10). It captures whole-cell RNA, as Visium spots do. A pipeline can run with both, and the agreement view shows where they differ |
| Should metaatlas run deconvolution, and with which reference? | **As part of a workflow / pipeline** (2026-11-29) | Deconvolution is a **pipeline step** (E2.5). The method, its settings and the single-cell reference are inputs of the pipeline spec, so they are versioned and hashed, and an experiment can sweep over methods or references. Results made elsewhere can still be imported |
| Integration with spot-based data | **Neighbourhood-based integration with Visium** (2026-11-29) | A plan of its own, E3 (`neighbourhood-integration.md`); E2 provides the Visium import and deconvolution it builds on |

**ENIGMA's role.** ENIGMA was designed for bulk RNA-seq. It estimates each sample's cell type
fractions and, beyond most methods, each sample's cell-type-specific expression, from a
single-cell reference. So in the atlas it serves two purposes:
- **Bulk RNA-seq datasets:** deconvolved into cell type fractions (composition, like any
  modality), and into cell-type-specific expression per donor, which feeds the pseudobulk
  feature models alongside snRNA-seq.
- **Visium spots:** a spot is a small bulk sample, so ENIGMA can be applied per spot. Whether
  it does as well as the spot-specific methods (cell2location, RCTD) on spots is checked on
  the synthetic spot mixtures (VV-VIZ-05) before it is offered there.

## 1. Who does what (journeys J9, J10)

- **J9, single-cell:** an analyst opens an snRNA-seq dataset.
  - **Per dataset:** the UMAP coloured by cell type, then by a gene; a dot plot of marker
    genes by cell type, to check the annotation; QC per dataset.
  - **Across the atlas:** a gene across donors and cohorts as a violin per cell type, with one
    point per donor on top, and its pseudobulk test.
- **J10, spot-based:** an analyst opens a Visium section.
  - **The tissue:** the H&E with spots coloured by a gene, by cluster, and by the deconvolved
    proportion of a cell type.
  - **Drill-down:** clicking a spot gives its barcode, counts and estimated composition.
  - **Across donors:** proportions from deconvolution next to imaging (M6 concordance).

## 2. What exists and what is missing

| Exists | Missing |
|---|---|
| AnnData / SpatialData adapters: cell type, CL term, QC columns, chosen genes, `obsm["spatial"]` | Embeddings (`obsm["X_umap"]`, PCA); all genes on demand (the expression store, E1.3); spot geometry (diameter, image scale factors) and the tissue image |
| GUI sections with plot specifications (Vega-Lite subset) and drill-down | Plots for 10⁵–10⁶ points; image backgrounds; per-gene colouring at scale |
| M6 integration: hierarchy, donor table, concordance | Deconvolution results as a modality's cell type proportions; synthetic spot mixtures (an M6 gap) |
| Statistics for composition and features | Pseudobulk model for counts (E1.6) |

## 3. Views

Each view is a plot specification builder in `metaatlas.gui.plotspec`, with its view-model,
endpoint, contract case and web-readiness note, as for every M7 view.

**Single cell (a dataset, or several pooled):**

| View | What it shows | Notes |
|---|---|---|
| Embedding | UMAP / t-SNE / PCA from `obsm`, coloured by cell type, cluster, donor, cohort, QC or a gene | Above about 50,000 points the service bins them (density or the binned mean of a gene) and the plot draws the bins; clicking a bin lists its cells |
| Dot plot | genes × cell types: dot size = fraction of cells expressing, colour = mean (scaled) expression | Genes from a search with HGNC autocomplete, or a marker list; the atlas hierarchy's level chosen |
| Violin / box per group | a gene's expression per cell type and group | **One point per donor on top** (its mean), and the pseudobulk result in the title. Cells show the spread; donors are the replicates |
| Heatmap | marker genes × cell types (or × donors, pseudobulk) | Scaled per gene; clustered order optional |
| QC | per dataset: genes and counts per cell, % mitochondrial, doublet score, as histograms or violins by donor | Thresholds the curator set are drawn as lines |
| Gene across the atlas | a gene's pseudobulk per donor × cell type, by cohort | The feature view of Results, for counts |

**Spot-based (Visium, Visium HD bins):**

| View | What it shows | Notes |
|---|---|---|
| Spot map | spots as circles at their true size over the H&E (hires image and scale factors), coloured by a gene, cluster or a deconvolved proportion | The image is served as tiles from a pyramid; spots outside the tissue are hidden by default |
| Composition map | each spot's deconvolved cell types, as pies (zoomed in) or the dominant type (zoomed out) | Deconvolution results are imported (§4), with the method named on the plot |
| Region summary | a gene or proportion per annotated region (UBERON) and donor | Regions from the catalogue's annotations |
| Spatial statistics | Moran's I per gene, neighbourhood enrichment between deconvolved types | Computed per dataset, compared per donor (as M5's spatial outcome) |

**Across modalities:**
- RNA (sn / scRNA, Xenium, Visium) against protein (imaging) of the same gene, per donor and
  cell type;
- the deconvolved proportions against imaging proportions, in the M6 concordance views.

## 4. Data and services

- **Expression store (E1.3):** gene queries and pseudobulk; it also holds embeddings
  (`obsm`) and normalised values on request (log1p CP10k, computed on the fly).
- **Spot geometry:** a Visium dataset's object table gains `spot_diameter_um`, `array_row`,
  `array_col` and `in_tissue`.
  - **Positions:** in µm, from the full-resolution pixel positions and the image's microns
    per pixel.
  - **The image:** the H&E and its scale factors (`scalefactors_json.json`) are registered in
    the catalogue as the dataset's image.
  - **Visium HD:** its binned outputs (8 µm, 16 µm) are read as square spots.
- **Deconvolution as a pipeline step (§0).** ENIGMA, cell2location and RCTD run as steps of a
  metaatlas pipeline (M3). The pipeline spec names:
  - **the method and its settings;**
  - **the single-cell reference:** a catalogue selection, with the annotation column and the
    hierarchy depth to deconvolve into, plus any reference-building settings (genes, minimum
    cells per type). **The default is the atlas's snRNA-seq at the deepest level of the
    hierarchy** (§0): the snRNA-seq datasets of the experiment's release that passed QC, with
    their labels mapped through the atlas hierarchy to its leaves. **A scRNA-seq reference** is
    offered where the atlas has scRNA-seq (§0). Another selection or depth is a setting of the
    pipeline;
  - **the environment:** cell2location is Python and wants a GPU; RCTD (spacexr) and ENIGMA
    are R packages. They run through the `external-command` adapter, in a pinned container or
    conda environment, on the local machine, the facility server or SLURM.

  The reference's content hash is part of the step's cache key. So the same spots
  deconvolved against another reference, or another release of it, are a new result, never a
  silent reuse. An experiment's `sweep` can compare methods or references, and the agreement
  view shows how much they differ.
- **Outputs, as for an import:**
  - per spot (or per bulk sample) × cell type abundance tables, with the method, version and
    reference recorded;
  - ENIGMA's cell-type-specific expression, as per sample × cell type × gene values in the
    expression store.

  They map through the atlas hierarchy, like any label source, and become the spot dataset's
  composition: proportions per spot, and their sum per donor.
- **Import:** results made outside metaatlas (and by other methods, such as Tangram) can still
  be imported, with their method and reference declared. They are marked as imported, not
  reproducible from the catalogue.
- **Service endpoints (each with a contract case):**

  | Endpoint | Returns |
  |---|---|
  | `GET /datasets/{id}/embedding` | binned or raw points |
  | `GET /datasets/{id}/expression?gene=…` | expression values |
  | `GET /genes?q=…` | gene search |
  | `POST /dotplot` | dot plot aggregates |
  | `GET /datasets/{id}/spots` | spot positions and values |
  | `GET /datasets/{id}/image/{z}/{x}/{y}` | image tiles |

- **Rendering:** plot specifications stay the Vega-Lite subset, extended with an `image`
  layer (tiles) and binned rects for large point sets. Above the binning threshold, the
  desktop may use napari or a GPU scatter instead of matplotlib. The specification is
  unchanged, so the web path (deck.gl or Vega) stays open.

## 5. Tasks

| Task | Description |
|---|---|
| E2.1 | Embeddings and gene queries in the service (expression store); the embedding view with binning and drill-down |
| E2.2 | Dot plot, heatmap and donor-aware violin; gene search (HGNC); pseudobulk result attached (E1.6) |
| E2.3 | Single-cell QC views per dataset, with the curator's thresholds |
| E2.4 | Visium geometry and image in the catalogue and adapter (positions in µm, scale factors, in-tissue); image tiles endpoint; the spot map |
| E2.5 | **Deconvolution as pipeline steps:** ENIGMA, cell2location and RCTD as `external-command` steps with pinned environments. The reference is defined in the pipeline spec (catalogue selection, annotation, depth, settings) and hashed into the cache key. Runs locally, on the server or on SLURM. Import of external results with declared method and reference. Mapping to the hierarchy; composition maps; spot-based and bulk proportions in M6 integration |
| E2.10 | **Reference building:** a pipeline step that builds a deconvolution reference from catalogue single-cell datasets: cell types at a hierarchy depth, gene selection, per-type signatures. It is registered as a versioned artefact that deconvolution steps name.<ul><li>**The default:** the atlas's snRNA-seq at the deepest level of the hierarchy (§0).</li><li>**Too few nuclei:** a leaf type with fewer reference nuclei than a set minimum (from enough donors) is coarsened to its parent in this reference. The reference reports which types were coarsened and why, and deconvolved proportions keep the hierarchy, so coarser levels remain exact sums.</li><li>**Unresolved nuclei:** those mapped only to an inner node ("unresolved", M6) are left out of the leaf signatures, and counted in the report.</li><li>**Shared genes:** the gene set is restricted to genes measured in both the reference and the spots.</li><li>**scRNA-seq (§0):** where the atlas has scRNA-seq, the same step builds a scRNA-seq reference by the same rules. The two references are separate artefacts.</li><li>**Coverage:** each artefact records which leaf types it covers, since a scRNA-seq set may lack fragile types.</li><li>**Comparing them:** a deconvolution pipeline names one reference, or sweeps over both; their agreement per type shows the nuclear against whole-cell bias directly.</li></ul> |
| E2.6 | Spatial statistics for spots (Moran's I, enrichment of deconvolved types) as a spatial outcome |
| E2.7 | Synthetic tier S3b: spot mixtures over the synthetic donors (§6), closing M6's gap |
| E2.8 | "Open in IBIF napari" for Visium: H&E with spots as a Points layer at their true size |
| E2.9 | V&V VV-VIZ-* (§6); user guide chapter; web-readiness notes |

## 6. Verification & validation

**Synthetic tier S3b (spots).** For the synthetic donors:
- **Spot composition:** spots on the Visium lattice (55 µm spots, 100 µm apart) over the S1
  spatial layout. Each spot's true composition is the cells inside it.
- **Counts:** the sum of those cells' expression profiles, scaled by a capture efficiency and
  a known per-spot library size.
- **The image:** a synthetic H&E image with the scale factors.
- **Deconvolution:** a "perfect" deconvolution table (the truth), and a noisy one with a
  known bias, to test the import and the concordance.

| ID | Kind | Requirement | Acceptance (draft) |
|---|---|---|---|
| VV-VIZ-01 | verification | Every view's data equal an independent calculation | Dot plot fractions and means, heatmap values, donor means on violins and pseudobulk sums: exact (or 1e-12 relative) from the source matrix |
| VV-VIZ-02 | verification | Binning keeps every point | Bin counts sum to the number of cells; a clicked bin lists exactly its cells |
| VV-VIZ-03 | verification | Spots are drawn at the right place and size over the image | Spot centre error ≤ 1 image pixel at each resolution; diameter within 2 % |
| VV-VIZ-04 | verification | Deconvolution import and mapping | Proportions per spot sum to 1 (or the method's total); donor sums equal an independent sum; unmapped types listed |
| VV-VIZ-05 | validation | Spot-based proportions recover the truth | With the perfect table: exact; with the noisy one, the known bias is recovered by concordance within 0.02 (as VV-INT-03) |
| VV-VIZ-08 | validation | ENIGMA, cell2location and RCTD on the synthetic spot mixtures (and ENIGMA on synthetic bulk samples), compared with the true composition, before any is offered for spots | Per method: per-spot proportion error and donor-level CCC with the truth reported; a method is offered for spots when its donor-level CCC is ≥ 0.9 (draft) |
| VV-VIZ-09 | verification | Deconvolution pipelines are reproducible and tied to their reference | The same pipeline on the same spots and reference gives identical tables (cached on re-run); changing the reference (a dataset, its release, the depth or a setting) changes the cache key and produces a new result; the result records method, version and reference hash |
| VV-VIZ-10 | validation | snRNA-seq and scRNA-seq references | On synthetic spots whose cell types differ in nuclear against whole-cell RNA (known per type), the snRNA-seq reference shows the planted bias; the scRNA-seq reference removes it within sampling error; the two-reference comparison recovers the per-type difference |
| VV-VIZ-06 | verification | Every new view keeps its web path | As VV-GUI-04: endpoints in OpenAPI with contract cases; valid specifications; notes |
| VV-VIZ-07 | verification | Large data stay usable | Embedding of 10⁶ cells shown in under 3 s; a gene query over 10⁶ cells in under 1 s (draft) |

## 7. Open questions

(Answered on 2026-11-29 and recorded in §0: the deconvolution methods; deconvolution as a
pipeline step; the default snRNA-seq reference at the deepest level; a scRNA-seq reference
where the atlas has one.)

- **Which embeddings to trust:** an atlas-wide integrated embedding (scVI / Harmony) is
  itself an analysis. Is it imported as a dataset-level result, or computed in metaatlas?
- **Scale on the desktop:** matplotlib with binning, or a GPU scatter (vispy / napari) for
  embeddings above 10⁶ cells?
- **Licence and storage:** large H&E images are copied as tiles into the store, or served
  from the source (OME-Zarr), when the source is on shared storage?
