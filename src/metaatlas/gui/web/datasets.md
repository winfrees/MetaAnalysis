# Web readiness: datasets

A dataset's metadata, files, channels and markers, object table and results.

**View-model:** `metaatlas.gui.viewmodels.DatasetsVM` (no Qt).

## Endpoints

| Method | Path | What |
|---|---|---|
| GET | `/datasets` | Datasets with their donor, specimen, region, modality, QC and site; filtered by a query and cohorts. |
| GET | `/datasets/{dataset}` | One dataset: its record, donor, specimen, region, files, channels, object table and results. |
| GET | `/datasets/{dataset}/objects` | A dataset's object table: cell type counts, its columns and the first rows. |
| GET | `/datasets/{dataset}/qc` | A Xenium dataset's QC: the metrics, their limits, passed or failed with the reasons, and the bundle summary (E1.8). |
| GET | `/datasets/{dataset}/genes` | The genes a dataset measures (from the expression store), matching a prefix first (E1.8). |
| GET | `/datasets/{dataset}/embedding` | A dataset's embedding from its file (UMAP, PCA …), coloured by a column or a gene's counts; binned above `max_points`, with its plot specification (E2.1). |
| GET | `/datasets/{dataset}/bin` | The cells of one bin of a binned view (an embedding or `spatial`): drill-down (E2.1). |
| GET | `/datasets/{dataset}/spatial` | The cells at their positions, coloured by a column or a gene's counts; binned above `max_points`, with its plot specification (E1.8). |

## Plot specifications

- `plotspec.embedding`: circles in an embedding's first two dimensions, coloured by a nominal or
  quantitative field; binned views carry `ix` / `iy`, and `usermeta.select` names them, so a
  click asks `/datasets/{dataset}/bin` for that bin's cells.
- `plotspec.histogram`: a single-cell QC metric (bars) with the median ± 3 MAD bounds (rules).

- `plotspec.spatial`: circles at x / y (µm, y reversed as in images), coloured by a nominal
  (cell type) or quantitative (gene counts) field; binned views add `cells` to the tooltip.
  The service builds it, so a web client draws the same JSON with Vega-Lite.

## Desktop-only

**Open in IBIF napari** is desktop-only (`gui.napari_bridge`, in the same process as napari). Its web equivalent is a browser image viewer for OME-Zarr (M9).
