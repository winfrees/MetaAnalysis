# Xenium datasets

Extension E1 (plan: [plans/xenium.md](plans/xenium.md)). This page covers what is built so far
(step 1):
- gene panels and atlas releases in the catalogue;
- the Xenium reader;
- the expression store for counts;
- Xenium QC.

Step 2 adds the pseudobulk model and expression outcomes in experiments (E1.6; see
"Comparing groups" below). Release diffs, post-Xenium stains, integration and the GUI come in
later steps.

**Post-Xenium IF (provisional, E4.9).** An IF stain of the section after the Xenium run is a
`multiplex-if` dataset on the same region: IBIF napari's measurement table plus a column
`xenium cell` with the Xenium `cell_id` of each object. It links protein clusters to RNA clusters
cell by cell (see [unsupervised.md](unsupervised.md), "RNA–protein cluster correspondence").
The registration record and the per-cell RNA–protein comparison of E1.12 are still to come.

**Formats checked (E1.0).** The newer layout, with protein, was checked on one KPMP bundle
(XOA 4.0.1, 480 genes and 27 proteins). The older layout follows 10x's description of the
standard Xenium Onboard Analysis (XOA) output, and still needs a real bundle. The reader accepts
the common variants of each name.

## In the manifest

**A `panels` sheet** has one row per gene panel:

| Column | Meaning |
|---|---|
| `id` | the panel's id, e.g. `XEN-V1-KIDNEY` |
| `name` | its name |
| `family` | `xenium-v1`, `xenium-prime-5k`, `xenium-custom` or `other` |
| `version`, `vendor` | optional |
| `genes_file` | the gene list, relative to the manifest: 10x's `gene_panel.json`, a CSV / TSV with a `gene` (or `symbol`, `name`) column, or one symbol per line |
| `addons_file` | optional: add-on genes, in the same forms |

When the manifest is imported, the gene list is read and stored with the panel. The record
also gets each gene's HGNC id, the gene count and the file's SHA-256.

| Check | Issue |
|---|---|
| The gene file is missing | `file_not_found` (error) |
| The gene file has no genes, or cannot be read | `invalid_panel` (error) |
| A gene is listed twice (exact repeats in 10x's JSON count once) | `duplicate_gene` (error) |
| A symbol is not an approved HGNC symbol | `unknown_gene_symbol` (warning; the gene is kept as given) |
| A dataset names a panel that is not in the sheet | `unknown_reference` (error) |

**`datasets` gets two optional columns:**
- `panel`: the panel id;
- `source_release`: the atlas data release the dataset came from, e.g. `v21`.

Datasets without them keep their earlier record and checksum.

**`files`:** a Xenium dataset's bundle folder is one file row, with role `omics` and format
`xenium`. Its checksum covers every file in the folder. A `.zip` of the folder, as KPMP
distributes it, works the same way. It does not need to be unpacked: only the tables are read
from it, not the images.

## Reading a bundle

```
metaatlas objects ingest STORE [DATASET ...] [--option cell_type=graphclust] [--option genes="LRP2;UMOD"]
```

Two layouts are read:

| Layout | Cells | Matrix | Typical of |
|---|---|---|---|
| `xoa2` | `cells.parquet` | `cell_feature_matrix.h5` (10x HDF5) | XOA 2 and later (Prime 5K; newer v1 runs) |
| `xoa1` | `cells.csv.gz` | `cell_feature_matrix/` (Matrix Market) | XOA 1 (older v1 runs) |

Both need `experiment.xenium`. A folder without one is refused ("not a Xenium bundle").

**The object table** has one row per cell, in the cells table's order:
- `centroid_x_um`, `centroid_y_um` and `area_um2` (Xenium works in µm already);
- `cells: cell_id`;
- the QC counts: `cells: transcript_counts`, `control_probe_counts`, `control_codeword_counts`,
  `unassigned_codeword_counts` and `total_counts`;
- `nucleus: area (µm²)`;
- `cell_type`, from the option `cell_type`, with `cell_type_source` = `xenium:<annotation>`.

| `cell_type` | Labels from |
|---|---|
| `graphclust` (default) | `analysis/clustering/gene_expression_graphclust/clusters.csv` |
| `kmeans_<k>` | `analysis/clustering/gene_expression_kmeans_<k>_clusters/clusters.csv` |
| `protein_graphclust`, `protein_kmeans_<k>` | the same for `protein_expression_…` |
| a CSV path | a file of `cell_id` and a label column |
| `none` | no cell types |

The cluster numbers are labels like any other. Map them to atlas types in the integration
mapping table (docs/integration.md).

**Protein (XOA 4 and later).** Each protein is a column `cells: <protein> mean`: the cell's mean
stain intensity after 10x's background subtraction, in the image's arbitrary units. (10x stores it
multiplied by 10; the reader divides by the factor in the file.)
- **They are not counts.** They are not in the expression store, in library sizes or in the QC rates.
- **A gene and a protein can share a name**, such as CD3E: `rna: CD3E counts` and `cells: CD3E mean`.
- **Compare a protein only with itself.** Brightness differs between proteins, and 10x does not claim
  that values compare between sections.
- **Cell typing** can use them with a marker table, as for CODEX ([cell-typing.md](cell-typing.md)).
  Channel records are optional: without them the proteins keep 10x's names.

**Genes as features:** `--option genes="LRP2;UMOD"` copies those genes into the object table
as `rna: <gene> counts`. A gene that is not in the bundle is left out, with a note, never
filled with 0.

**At ingest the bundle is checked against its catalogue record:**
- every gene in the bundle's matrix must be on the dataset's panel ("not on panel": the panel is
  probably wrong);
- panel genes missing from the matrix are noted;
- the bundle's pixel size (`experiment.xenium`) must equal the dataset's `voxel_x_um` and
  `voxel_y_um`, if they are given.

## The expression store

Count matrices are kept beside the object tables, not in them:

```
store/expression/<dataset>/counts.zarr        cells × features, sparse (CSC): a few genes are read without the rest
store/expression/<dataset>/features.parquet   id, name, type (Gene Expression, Negative Control Probe, …)
store/expression/<dataset>/cells.parquet      the object table's row order
store/expression/<dataset>/meta.json          shape, totals, layout, pixel size, software versions
```

Xenium bundles write it, and so do AnnData and SpatialData files with counts (the layer
`counts`, else `X`; `--option counts_layer=…`, or `--option expression=false` to skip).

```python
from metaatlas.expression import ExpressionStore
es = ExpressionStore.of(catalog)
es.genes("D0001-S1-xenium", ["LRP2", "HAVCR1"])     # cells × genes
es.pseudobulk(cells, genes=["HAVCR1"])               # cells: dataset_id, row, unit, cell_type
```

**A gene that a dataset does not measure is missing (NA), never 0.** `genes()` returns a
column of NaN for it.

In `pseudobulk()`, each gene's sums, cell counts and library sizes come only from the datasets
that measure it. A unit × cell type that none of its datasets measures gets NaN. This lets v1
and 5K sections be pooled.

## Comparing groups (pseudobulk)

An experiment compares gene expression between cohorts with an `expression` outcome:

```yaml
source: {objects: ingested}
select: {cohorts: [REF, AKI], modality: [xenium]}
design:
  outcomes:
    - expression: {genes: [HAVCR1, LRP2], types: [PT]}    # all genes when genes is left out
  contrasts: [[AKI, REF]]
  models: {pseudobulk: voom}                               # or nb-ql
```

How it works:
- **Pseudobulk:** counts are summed per donor × cell type, and the donors are the replicates.
- **Models:** voom (limma) or nb-ql (edgeR's quasi-likelihood test), with TMM normalisation.
  Both are described in [statistics.md](statistics.md).
- **Mixed panels:** a gene that is on only one panel is tested on the donors whose sections
  measure it. Each row says how many it left out. `expression_coverage.csv` names the datasets.
- **Cell types:** these come from the reader's `cell_type` option. Graph-based cluster numbers
  are labels like any other.

## In the GUI

In **Datasets**, a Xenium dataset has two more tabs (E1.8):
- **QC:** passed or failed, the reasons, and each metric with its limit.
- **Spatial:** the cells at their positions, coloured by cell type or by a gene's counts.
  The gene is picked from the dataset's panel; a gene off the panel is refused, not shown
  as 0. Above 20,000 cells the cells are binned.

The service endpoints are `/datasets/{id}/qc`, `/genes` and `/spatial`, so a web client gets
the same data and plot specifications.

**Open in IBIF napari** shows the cells as points. The bundle's morphology images and
boundaries wait for IBIF napari's Xenium reader (its X1).

## In integration

Xenium datasets join M6 integration as a modality. Their graph-based clusters are mapped onto
the hierarchy, and they enter:
- the donor table;
- concordance with snRNA-seq and imaging;
- the RNA against protein comparison (`rna_protein`), at donor level.

The report states Xenium's known biases. The panel family is a batch key in experiments
(`batch: [panel.family]`). See [integration.md](integration.md#xenium-e17).

## A new data release

When the atlas publishes a new release (for example, v22):
1. **Update the atlas folder:** bring in the new and re-processed bundles, and update
   `source_release` for the runs that came from v22.
2. **Re-import:**
   ```
   metaatlas import STORE manifest/ --retire-missing      # runs the release dropped are retired
   metaatlas release freeze STORE synthetic-kidney r2
   metaatlas release diff STORE r1 r2 --datasets          # per dataset: what changed
   metaatlas objects ingest STORE                         # reads only the changed bundles again
   ```

What happens:
- **Re-processed runs** get new record versions. Unchanged runs keep theirs.
- **The dataset diff** shows each change:
  - `source_release` v21 → v22;
  - the bundle's software version (for example, xenium-3.0.0.0 → xenium-3.1.0.4);
  - the cell count;
  - whether the clustering changed;
  - runs that were removed.
- **Experiments** record the data releases of the datasets they used: `data_releases` in
  `run.json`, and a line in the statistics report.

## QC

```
metaatlas xenium qc BUNDLE ...                       bundle folders
metaatlas xenium qc --store STORE [DATASET ...]      a catalogue's Xenium datasets (default: all)
                    [--limits limits.json] [--csv qc.csv] [--json]
```

The exit status is 0 when every section passes, 2 when any fails, and 1 on an error.

| Metric | Default limit |
|---|---|
| cells | ≥ 100 |
| median transcripts per cell | ≥ 10 |
| negative-control probe rate (per probe, over all counts) | ≤ 0.01 |
| negative-control codeword rate | ≤ 0.01 |
| median per-gene false discovery estimate (mean control-probe counts ÷ the gene's counts) | ≤ 0.05 |
| assigned fraction (transcripts in cells; needs `transcripts.parquet`) | ≥ 0.5 |
| fraction of transcripts with qv ≥ 20 (needs `transcripts.parquet`) | ≥ 0.7 |

The median genes per cell, and the number of genes whose false discovery estimate is above 5%,
are reported without a limit. A limits file overrides any of `min_cells`,
`min_median_transcripts_per_cell`, `max_negative_control_probe_rate`,
`max_negative_control_codeword_rate`, `max_median_gene_fdr`, `min_assigned_fraction` and
`min_high_quality_fraction`.

These defaults are a starting point, set on synthetic data. They should be revisited on the
atlas's own sections.

## Test data and V&V

`metaatlas-vv generate TRUTH --xenium` adds synthetic tier S4:
- one Xenium section per synthetic donor;
- half of them on a 300-gene v1-sized panel in the XOA 1 layout, half on a 5K-style panel in
  the XOA 2 layout (1,000 genes in quick mode);
- the two panels share the marker genes and half of the v1 panel's other genes;
- counts are negative binomial, from known means per cell type × gene;
- a planted HAVCR1 increase in proximal tubule cells in AKI;
- control probes and codewords at known rates;
- one deliberately poor section.

The truth is in `truth/xenium.csv` and `truth/xenium.json`.

| Requirement | What it checks |
|---|---|
| VV-XEN-01 | The reader against an independent read (pyarrow, h5py, gzip, scipy), both layouts |
| VV-XEN-02 | Gene queries and pseudobulk against NumPy sums |
| VV-XEN-03 | Panel and release records, and six planted catalogue and bundle errors |
| VV-XEN-04 | QC fails the poor section and passes the others |
| VV-XEN-08 | A synthetic release v22 with one re-processed run (newer software, fewer cells, merged clusters) and one dropped run: new versions only where something changed, the diffs list exactly that, r1 intact, re-ingest only of the changed run, and `data_releases` in run.json |
| VV-XEN-05 | The pseudobulk models against limma and edgeR (three R fixtures), type I error and power by simulation, and the planted HAVCR1 effect found in an S4 experiment |
| VV-XEN-06 | Xenium in integration: donor proportions against the truth, concordance with snRNA-seq and imaging, the known-bias notes, `panel.family` as a batch key |
| VV-XEN-11 | RNA against protein: tier S4 shares the imaging truth's donor effect for the marker genes; the association is found for each marker in its own type, with an adjusted log–log slope consistent with 1 (0.70 to 1.61, every interval covers 1; the plain slopes of three markers do not reach 1), and disappears when donors are shuffled |
| VV-XEN-12 | The GUI's QC and Spatial views: every cell once at its position with its type, a gene's exact counts, bins that keep every cell, QC as computed, refusals with reasons, valid plot specifications |
| VV-XEN-10 | Mixed panels: missing, never 0; pooled counts and experiments use only the datasets that measure a gene |
