# Plan: Xenium (processed output) as an atlas modality

Xenium sections give single-cell, in-place counts for hundreds to thousands of genes, with
the cells' positions. In the atlas they are a modality like 3D cytometry or snRNA-seq. A
Xenium dataset has:
- **a catalogue record**, with its panel, versions and checksums;
- **an object table**, one row per cell, with position, area, cell type and QC;
- **an expression store** for the counts;
- **and results**: composition, features and spatial statistics per donor, and concordance
  with the other modalities.

The catalogue already lists `xenium` as a modality, and SpatialData stores are read by the
`spatialdata` adapter. What is missing:
- **a reader** for the native output bundle;
- **a place for the counts:** the matrix of all genes does not belong in the object table;
- **Xenium-specific QC:** controls, unassigned transcripts, `qv`;
- **a synthetic Xenium tier** to verify all of it.

IBIF napari opens the same bundles for viewing, re-segmentation and post-Xenium stains
(Napari_Cellpose `docs/xenium-plan.md`). The two are designed together:
- **metaatlas reads:** the native bundle, *or* IBIF napari's AnnData / SpatialData export
  (re-segmented cells, phenotypes);
- **shared test data:** both use the same synthetic bundle writer.

**Status:** built on synthetic data (extension **E1**, after M7 and before or alongside M8). The
requester's first answers are recorded in §0 (2026-11-29).

**Step 1 is built** (2026-11-29):
- E1.1, the adapter;
- E1.2, catalogue checks: panels, pixel size, release;
- E1.3, the expression store;
- E1.4, QC: metrics, limits and the CLI;
- the `panels` and release parts of E1.11 and E1.13;
- E1.9, tier S4;
- VV-XEN-01 to 04 and 10.

Usage is in [`../xenium.md`](../xenium.md). Formats stay provisional until E1.0.

**Step 2 is built** (2026-11-30): E1.6, the pseudobulk model and expression outcomes, with
VV-XEN-05. It provides voom and nb-ql, matched to limma and edgeR, with TMM normalisation
(decision D18).

**Step 3 is built** (2026-12-01): E1.11, data release provenance. It covers:
- a bundle summary in each file record;
- reporting or retiring records that a newer manifest drops;
- `release diff --datasets`;
- `data_releases` in `run.json` and the report;
- VV-XEN-08.

**Step 4 is built** (2026-12-06): E1.7 and the batch key of E1.13. It covers:
- Xenium as an integration modality (mappings, donor table, concordance), which already worked;
- Xenium's known biases stated in the report;
- `panel.family` in the datasets view, as a batch key;
- RNA against protein at donor level (`rna_protein`), with shared-gene libraries;
- VV-XEN-06 and VV-XEN-11 (the latter added to this plan).

**Step 5 is built** (2026-12-07): E1.8, the GUI. It adds:
- QC and Spatial tabs for Xenium datasets in Datasets, with a colour bar for gene counts and
  binning for large sections;
- the service endpoints `dataset_qc`, `dataset_genes` and `dataset_spatial`, with contract
  cases;
- Xenium (tier S4) in the demo store;
- VV-XEN-12.

Two parts wait on IBIF napari:
- "Open in IBIF napari" shows Xenium cells as points; the bundle's images and boundaries need
  its Xenium reader (X1).
- Xenium datasets show in the coverage grid like any modality. A per-dataset QC column in the
  grid is left for later.

**E1.12 waits on IBIF napari's X4.** Registering the stains and measuring them in the Xenium
cells belongs to IBIF napari, which has not started its Xenium milestones. Its export format
is still to be agreed (§6).

**Next:**
- E1.12, once IBIF napari's X4 export exists or its format is agreed;
- E1.0, once real bundles or the 10x page are available.

## 0. Answers that shape this plan (2026-11-29)

| Question | Answer | What it changes |
|---|---|---|
| Which Xenium software versions and panels? | **The atlas's quarterly data releases v6 through v22.1** (confirmed 2026-11-29: these are the atlas's version numbers; its web portal, Explorer and Spatial Viewer follow them). **Panels: Xenium v1 and Xenium Prime 5K** | Each dataset records the release it came from (E1.11). E1.0 maps every release to the XOA / Xenium Ranger versions, layouts and panels of its bundles. Both panel families are supported (E1.13) |
| Is H&E or IF done on the section after the Xenium run? | **Yes** | The post-Xenium stains of a section are datasets of their own (`histology`, `multiplex-if`) on the **same region**, linked to the Xenium dataset by a registration. Protein and RNA of the same cell are compared per cell, not only per donor (E1.12) |

**On the releases (confirmed).** The numbers are the atlas's data releases, not 10x's software
versions (XOA and Xenium Ranger are numbered 1.x–3.x). So:
- **Each atlas release** becomes a source of manifest rows.
- **A re-processed run** in a newer release is a new version of its dataset records, not a
  silent replacement. M1's versioning and release diff show what changed.
- **Frozen releases:** metaatlas releases can be frozen against a stated atlas release.

**The form of the data (answered 2026-11-29):** the atlas distributes the **XOA output** as 10x
documents it in [XOA output at a glance](https://www.10xgenomics.com/support/software/xenium-onboard-analysis/latest/analysis/xoa-output-at-a-glance). So the adapter reads the
standard XOA bundle, not a reduced or portal-specific form. E1.0 takes the file list, formats
and version notes from that page, which has not yet been read for this plan, and from bundles
of the atlas's releases. The bundle descriptions in this plan are therefore provisional
until E1.0.

## 1. What a user does (journey J8)

1. A curator lists the Xenium runs in the manifest: one dataset per region (output bundle),
   with specimen, region (UBERON) and modality `xenium`. The file is the bundle folder or its
   `experiment.xenium`.
2. `metaatlas import` checks the bundle:
   - its files and checksums;
   - the panel's genes against HGNC;
   - the pixel size and the XOA version;
   - whether the cells were re-segmented (and by what).
3. `metaatlas objects ingest` makes the object table:
   - one row per cell, with centroid, cell area, nucleus area and the QC columns;
   - a cell type from the chosen annotation: Xenium's clusters, an AnnData annotation, or
     IBIF napari phenotypes;
   - the counts in the expression store.
4. Experiments use Xenium datasets like any other:
   - composition of cell types;
   - features: a gene's counts per cell type (`rna: <gene> counts`), or a gene set's score;
   - spatial neighbourhood enrichment.

   For counts, the feature model is a pseudobulk model (§4).
5. Integration puts Xenium next to imaging and snRNA-seq:
   - its labels map onto the atlas hierarchy;
   - its proportions enter the donor × modality table and concordance;
   - RNA (Xenium) and protein (imaging) of the same gene are compared per donor.

## 2. Tasks

| Task | Description |
|---|---|
| E1.0 | Formats pinned: a table of the atlas's releases (v6–v22.1) against the XOA / Xenium Ranger versions, file layouts and panels (v1, Prime 5K) of their Xenium bundles; format notes per layout (1.x CSV / gzip, ≥ 2 parquet and `morphology_focus/`, Xenium Ranger outputs, any portal-specific form); small fixtures for each layout, pinned by checksum. Shared with IBIF napari X0 |
| E1.1 | `xenium` adapter (`metaatlas.io.xenium`). It reads `experiment.xenium`, `cells.parquet` and `cell_feature_matrix.h5`, and the clustering under `analysis/`. The object table has `centroid_x_um` and `centroid_y_um` (Xenium is in µm already), `area_um2`, a nucleus-area feature, and QC features (transcripts, control probes, control codewords, unassigned codewords). `cell_type` comes from the option `cell_type` (`graphclust`, `kmeans_k`, or a CSV / AnnData of `cell_id → label`), with `cell_type_source` = `xenium:<annotation>` |
| E1.2 | Catalogue checks for Xenium datasets: the required files are present; the panel genes are valid HGNC symbols, with a list of those that are not; the pixel size and versions are recorded as dataset metadata; the morphology stains map to reagents where IF is used. PHI checks on free-text run names |
| E1.3 | **Expression store** (also for snRNA-seq and Visium; §3). Counts are kept per dataset as a sparse matrix (CSC in Zarr, one chunk per gene block), with the gene index (symbol, Ensembl id, HGNC id, feature type). It is queried by gene, by cells, or as pseudobulk per unit × cell type. Object tables keep only chosen genes as features |
| E1.4 | Dataset QC report for Xenium:<ul><li>median transcripts and genes per cell;</li><li>assigned fraction;</li><li>negative-control probe and codeword rates, with the estimated false discovery rate per gene;</li><li>the `qv` distribution;</li><li>cell area.</li></ul>Each has limits that set QC `passed` / `failed` with reasons. Shown in the GUI's Datasets section |
| E1.5 | Reading IBIF napari's AnnData / SpatialData export (re-segmented cells, phenotypes) as a `xenium` dataset, with provenance: segmentation source and software versions |
| E1.6 | Pseudobulk feature model for counts (§4), shared with snRNA-seq, in `stats` |
| E1.7 | Integration: Xenium labels in the mapping editor; Xenium in concordance (proportions); RNA versus protein per gene (donor level). The known biases to state:<ul><li>panel coverage;</li><li>segmentation: transcripts from neighbouring cells;</li><li>section thickness compared with 3D cytometry.</li></ul> |
| E1.8 | GUI: Xenium datasets in the atlas and coverage grid; a QC tab; spatial plots of cells coloured by type or gene, with drill-down (from the visualisation plan, `docs/plans/omics-visualization.md`); "Open in IBIF napari" opens the bundle with its reader |
| E1.9 | Synthetic tier S4: Xenium bundles for the synthetic donors (§5) |
| E1.10 | V&V: VV-XEN-* (§5) |
| E1.11 | **Data release provenance.** A dataset field records the atlas release it came from (e.g. `v21`), beside the software versions. The manifest import of a newer release:<ul><li>shows, per dataset, what changed (files, versions, cell counts, annotation);</li><li>creates new record versions for re-processed runs;</li><li>reports runs that disappeared.</li></ul>Experiments state the portal release of their data in `run.json` and the report |
| E1.12 | **Post-Xenium stains on the same section.** The H&E or IF image is its own dataset on the same region, with a registration (an affine or non-rigid transform, from IBIF napari's X4) to the Xenium coordinates. Its measurements in the Xenium cells come from IBIF napari's export. The object table then has protein and RNA columns for the same cells. Integration adds a **per-cell** comparison of a gene's RNA counts against its protein's intensity, summarised per donor, with the dynamic range and detection limits stated |
| E1.13 | **Xenium v1 and 5K panels.**<ul><li>**Panels in the catalogue:** the panel is a catalogue record of its own: name, family (v1 / Prime 5K), version and genes (HGNC), with add-on genes marked. Each Xenium dataset names its panel.</li><li>**Not on the panel is NA:** a gene not on a dataset's panel is **missing (NA), never 0**: in the object table's features, in the expression store's queries, in pseudobulk sums and in the donor × modality table.</li><li>**Shared genes only:** experiments and integration that compare a gene across datasets use only the datasets whose panel holds it. The plan names the datasets left out.</li><li>**Gene sets:** clustering and gene-set scores across datasets default to the genes shared by all panels.</li><li>**Batch:** the panel family is a batch key, because panels differ in probe design and sensitivity per gene.</li></ul> |

## 3. The expression store

The object table is for per-object values a model or plot uses. A full count matrix of 5,000
genes for 10⁶ cells does not belong there. So:

- **Where:** `<store>/expression/<dataset>/counts.zarr` holds sparse CSC (genes as columns, so
  reading a few genes is cheap), the cell order of the object table, and `genes.parquet`
  (symbol, Ensembl, HGNC, feature type).
- **Writing:** the adapters for Xenium, AnnData (snRNA-seq) and Visium write it at ingest,
  under the same idempotence rule as object tables: rewritten only when the sources or the
  options change.
- **Queries:**
  - `expression.genes(dataset, [genes])` gives cells × genes;
  - `expression.pseudobulk(units, cell_type_column, genes=None)` gives unit × cell type × gene
    sums and cell counts, computed with DuckDB / Zarr in chunks.
- **Experiments:** the outcome `{feature: {name: "rna: <gene> counts", ...}}` reads the store
  rather than the object table.

## 4. Statistics for counts (pseudobulk)

Testing counts per cell treats cells as replicates. VV-STAT-02 shows how badly that fails, as
it does for intensities. The model for gene counts is **pseudobulk**: sum the counts per unit
(donor) × cell type, then model the sums across units. Two options:
- a negative-binomial GLM with quasi-likelihood dispersion moderation (edgeR's QL style);
- voom-weighted limma.

Both use library sizes and the same design, covariates and batch as the other models.

The model is checked:
- against R's edgeR / limma results on fixtures, as VV-STAT-07 does;
- for calibration under the null by simulation, as VV-STAT-01 does.

The same model serves snRNA-seq and Visium (aggregated by spot type). It goes into `stats`
as a fourth feature model, `pseudobulk`.

## 5. Verification & validation

**Synthetic tier S4 (Xenium).** For the synthetic donors (their true cell type proportions),
each Xenium dataset gets a bundle:
- **cells:** drawn from the donor's proportions, with positions from the S1 spatial process;
- **counts:** from a known mean expression per cell type × gene, over a v1-sized panel (300 genes) for some datasets and a 5K-sized panel for others, sharing part of their genes
  (negative binomial with known dispersion);
- **planted effects:** a known log fold change of a gene in a cell type between cohorts,
  and a known donor effect;
- **controls:** negative-control probes and codewords at known rates;
- **files:** transcripts and polygons when IBIF napari's writer is installed, else the cell
  table and matrix only.

| ID | Kind | Requirement | Acceptance (draft) |
|---|---|---|---|
| VV-XEN-01 | verification | The Xenium adapter reads both layouts and the public fixtures exactly | Object table and counts equal an independent read (pyarrow / h5py); every cell once |
| VV-XEN-02 | verification | The expression store answers exactly | Gene queries and pseudobulk sums equal NumPy sums of the source matrix (exact integers) |
| VV-XEN-03 | verification | Catalogue checks catch planted errors | A missing file, an invalid gene symbol, a wrong pixel size and a version mismatch are each reported, as errors or warnings by kind |
| VV-XEN-04 | validation | Xenium QC flags poor sections | Planted low-quality sections (high negative-control rate, low assigned fraction) fail QC; clean ones pass |
| VV-XEN-05 | validation | The pseudobulk model is calibrated and finds planted effects | Type I error within VV-STAT-01's band at R = 1000; power for the planted log fold change within the analytic expectation; agrees with edgeR / limma on fixtures (estimates 1e-6 relative, p-values 1e-4) |
| VV-XEN-06 | validation | Xenium composition and concordance recover the truth | Donor proportions within sampling error of the truth; Xenium vs imaging concordance as for VV-INT-03 |
| VV-XEN-07 | verification | IBIF napari's export is read with its provenance | Cells, counts and cell types equal the export; segmentation source recorded |
| VV-XEN-08 | verification | Release provenance and re-processing | Importing a newer synthetic release with one re-processed run: that run's records get a new version, the others are unchanged, and the release diff lists exactly the change |
| VV-XEN-09 | validation | Post-Xenium protein per cell | On synthetic sections whose cells have known protein levels, and an IF image registered with a known transform: the per-cell protein values and their correlation with RNA recover the truth (correlation within 0.05) |
| VV-XEN-10 | verification | v1 and 5K panels together | On synthetic v1-panel and 5K-panel datasets: genes absent from a panel are NA in that dataset (never 0) in object tables, the store, pseudobulk and the donor table; an experiment on a gene uses exactly the datasets whose panel holds it, and names the others |
| VV-XEN-11 | validation | RNA and protein of the same gene agree across donors (E1.7) | For each marker in its own cell type with at least 8 donors, the Pearson r of log RNA (Xenium CPM) and log protein (imaging) has a 95% interval above 0 and a log–log slope interval covering 1; with donors shuffled, the mean r is below 0.1 |

## 6. Open questions

- **The post-Xenium stain export (E1.12).** IBIF napari's X4 has not started. The question is whether metaatlas should define the export first: per Xenium cell id, the stain's measurements (`protein: <marker> mean`), the registration (the transform, method and residual error) and the stain dataset's id. IBIF napari would then write that format. *(2026-12-13: E4.9 defines a provisional table: IBIF napari's measurement table plus a column
  `xenium cell`, ingested as `multiplex-if` on the Xenium region; see
  [../unsupervised.md](../unsupervised.md), "RNA–protein cluster correspondence". The registration
  record is still open.)*
- **Granularity:** one dataset per Xenium region (bundle), or per slide with regions as
  catalogue regions? The proposal is per region.
- **Default annotation:** Xenium's graph clusters, or a curated label transfer? The proposal
  is the curator's choice per release, recorded in the catalogue.
- **Transcript-level features:** for example nuclear fraction per gene, or subcellular
  patterns. Later, from IBIF napari's re-assignment.
- **Visium HD and CosMx:** the expression store and pseudobulk model are platform-neutral;
  their readers would follow the same pattern.
