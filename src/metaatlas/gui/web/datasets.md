# Web readiness: datasets

A dataset's metadata, files, channels and markers, object table and results.

**View-model:** `metaatlas.gui.viewmodels.DatasetsVM` (no Qt).

## Endpoints

| Method | Path | What |
|---|---|---|
| GET | `/datasets` | Datasets with their donor, specimen, region, modality, QC and site; filtered by a query and cohorts. |
| GET | `/datasets/{dataset}` | One dataset: its record, donor, specimen, region, files, channels, object table and results. |
| GET | `/datasets/{dataset}/objects` | A dataset's object table: cell type counts, its columns and the first rows. |

## Plot specifications

none

## Desktop-only

**Open in IBIF napari** is desktop-only (`gui.napari_bridge`, in the same process as napari). Its web equivalent is a browser image viewer for OME-Zarr (M9).
