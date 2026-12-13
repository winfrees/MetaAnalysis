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
| GET | `/datasets/{dataset}/spots` | A Visium dataset's spots at their centres (µm) and true diameter, coloured by cluster, a column, a gene's counts or a deconvolved proportion or dominant type (`deconv:method@reference:type`), over its tissue image, with its plot specification and the stored deconvolution results (E2.4, E2.5). |
| GET | `/datasets/{dataset}/spatial-stats` | A Visium dataset's spatial statistics (E2.6): Moran's I of genes (`genes`, or every gene with the `top` highest shown) over spots within `radius_um`, and with a deconvolution `result` the neighbourhood enrichment z between its types. Specifications: `plotspec.moran_bars` (select `gene`: map it) and `plotspec.enrichment_matrix` (select `pair`). |
| GET | `/datasets/{dataset}/image` | A Visium dataset's tissue image (`lowres` or `hires`) as a PNG `data:` URL with its extent in µm; `x0`–`x1`, `y0`–`y1` crop it and `max_px` caps its size (a tile, E2.4). |

## Plot specifications

- `plotspec.embedding`: circles in an embedding's first two dimensions, coloured by a nominal or
  quantitative field; binned views carry `ix` / `iy`, and `usermeta.select` names them, so a
  click asks `/datasets/{dataset}/bin` for that bin's cells.
- `plotspec.histogram`: a single-cell QC metric (bars) with the median ± 3 MAD bounds (rules).

- `plotspec.spatial`: circles at x / y (µm, y reversed as in images), coloured by a nominal
  (cell type) or quantitative (gene counts) field; binned views add `cells` to the tooltip.
  The service builds it, so a web client draws the same JSON with Vega-Lite.
- `plotspec.spot_map` (Visium): an `image` layer (Vega-Lite's image mark, its corners at the
  image's extent in µm, from a `data:` URL) under the spots. `usermeta.spots.diameter` is the
  spot diameter in µm: the desktop draws spots at that size in data units. Vega-Lite sizes
  marks in screen pixels, so a web client sets `size` from the zoom (π·(d·px per µm / 2)²).
  For a large hires image, a web client asks `/datasets/{dataset}/image` for tiles of the view.

## Desktop-only

**Open in IBIF napari** is desktop-only (`gui.napari_bridge`, in the same process as napari). Its web equivalent is a browser image viewer for OME-Zarr (M9).
