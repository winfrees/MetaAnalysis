# Object tables

Milestone M2 reads each dataset's objects (cells, nuclei, spots) from the tool that produced
them into **one table format**, stores it as Parquet next to the catalogue, and lets you query
every dataset at once.

```bash
pip install -e ".[omics]"                          # omics adds AnnData / SpatialData
metaatlas objects ingest store                     # every dataset with a readable file
metaatlas objects ingest store D0001-S1-cortex-3d-cytometry --option objects=nuclei
metaatlas objects list store
metaatlas objects show store D0001-S1-cortex-3d-cytometry --dictionary
metaatlas objects sql store "SELECT d.\"donor.diagnosis\" AS diagnosis, o.cell_type, count(*) AS n
                             FROM objects o JOIN datasets d ON o.dataset_id = d.id GROUP BY ALL"
```

## Which reader is used

Each file in the manifest's `files` sheet may name its `format`; otherwise the reader is
chosen from the file. Files with role `table`, `workspace` or `omics` are tried first. A
dataset with several readable files needs `--option file=PATH`.

| Format | Reads | Detected from |
|---|---|---|
| `ibif-table` | IBIF napari Measurements tables (CSV / Excel), joined *All objects* tables, Cytometry typed tables | a `label` column and IBIF size or centroid columns |
| `ibif-workspace` | an IBIF napari workspace folder (`name.ibif`) | `workspace.json` in a `.ibif` folder |
| `vtea-table` | vtea-core table exports (CSV / Parquet) with their `.dictionary.csv` | `object_id` and `centroid-N` columns |
| `anndata` | single-cell / single-nucleus `.h5ad` | the `.h5ad` suffix |
| `xenium` | a 10x Xenium output bundle (XOA 1 and 2 layouts; see [xenium.md](xenium.md)) | a folder with `experiment.xenium` |
| `visium` | a 10x Visium Space Ranger output folder (1.x and ≥ 2 layouts; see [visium.md](visium.md)) | a folder with `spatial/scalefactors_json.json` |
| `spatialdata` | the table element of a SpatialData Zarr store (read with anndata, no spatialdata package needed) | a Zarr folder with `tables/` |
| `table` | any CSV / Parquet, with a column map | never automatic: needs `--option columns=…` |

### Options

Pass them as `--option KEY=VALUE` (VALUE may be JSON).

| Reader | Option | Meaning |
|---|---|---|
| IBIF | `objects` | the primary layer of a joined table (default: the first), or the name for a single layer's objects |
| IBIF workspace | `table` | which measurement table (default: the joined table, else the only one) |
| vtea-core | `axes` | centroid axis order (default `zyx`, or `yx` for 2D) |
| vtea-core | `volume_unit`, `channel`, `objects` | the volume's unit (default `um3`); the channel of a single-channel table; the segmentation's name |
| AnnData / SpatialData | `cell_type`, `cell_type_cl`, `confidence` | obs columns (defaults: `cell_type` … and `cell_type_ontology_term_id`) |
| AnnData / SpatialData | `genes`, `layer` | genes to copy from `X` (or a layer) as expression features |
| AnnData / SpatialData | `spatial_unit`, `table` | the unit of `obsm["spatial"]` (default `um`); which SpatialData table |
| table | `columns`, `objects`, `ndim`, `drop_unmapped` | the column map (dict, or a JSON / YAML file); see below |
| Visium | `spots`, `cell_type`, `microns_per_pixel`, `genes` | `in_tissue` (default) or `all`; the clustering (`graphclust`, `kmeans_<k>`, a CSV, `none`); the scale; genes as features (see [visium.md](visium.md)) |

A column map for the generic reader:

```yaml
Object:          {role: object_id}
Centroid X µm:   {role: centroid, axis: x, unit: um}
Centroid Y µm:   {role: centroid, axis: y, unit: um}
Area µm^2:       {role: size, unit: um2}
Class:           {role: cell_type}
CD68: Cell: Mean: {role: feature, kind: intensity, channel: CD68, stat: mean, objects: cells}
```

## The object table

Core columns first, then features sorted by name:

| Column | Meaning |
|---|---|
| `dataset_id`, `object_id`, `t`, `position`, `region_id` | which object: object IDs are unique per dataset, time point and position |
| `centroid_z_um`, `centroid_y_um`, `centroid_x_um` | the primary objects' centroid in µm |
| `volume_um3` or `area_um2` | the primary objects' size |
| `cell_type`, `cell_type_cl`, `cell_type_source`, `confidence` | the object's type, its CL term, where the type came from, and a confidence (when the source gives one) |
| `<objects>: <marker> <stat>` | an intensity statistic, e.g. `cells: CD68 mean` |
| `<objects>: <measure> (<unit>)` | a geometry feature, e.g. `nuclei: volume (µm³)` |
| `<objects>: <name>` | anything else: clusterings, gate memberships, QC, expression (`rna: CD68 expression`) |

**Units.** Lengths are converted to µm (from px with the dataset's voxel size, and from nm or
mm), and sizes to µm³ or µm². A table in px from a dataset with no voxel size is refused. A
*length* measured in px on anisotropic voxels, such as an equivalent diameter computed with
voxels as the unit, has no single factor to µm. It is kept in px, labelled `(px)`, with a note.

**Markers.** Intensity columns are matched to the dataset's channel records: by index for
vtea-core (`mean_ch2`), by name for IBIF napari. A record name that ends the layer name also
matches (`sample_file DAPI` → `DAPI`). The column is then named by the record's marker, so the
same markers give the same columns whatever the channel order (VV-IO-04). A channel with no
record keeps its own name and is flagged `mapped = false` in the dictionary.

**Statistics.** `stddev` becomes `std`. IBIF napari reports the population standard deviation
and vtea-core the sample one (ddof = 1), so the two are not interchangeable; the dictionary
records which adapter produced each column.

**The data dictionary** (`objects show --dictionary`, or the `dictionary` view) has one row per
column: kind, objects, marker, statistic, units, channel index and name, HGNC target, reagent,
whether the channel was matched, the raw column it came from, and the adapter.

## Phenotypes from IBIF napari

Cytometry phenotypes are rules over the measurement table (a vtea-core phenotype tree), not
values stored per object. Export the **typed table** from the Cytometry workbench (it has
`phenotype`, `phenotype path`, `phenotype level N` and one column per gate) and point the
dataset's file at it: `phenotype` becomes `cell_type`. Reading phenotypes straight from a
workspace waits for the headless recipe in IBIF napari (UPSTREAM.md, U1).

## Storage

```
store/objects/<dataset>/objects.parquet
store/objects/<dataset>/dictionary.parquet
store/objects/<dataset>/meta.json      adapter, options, source checksums, rows, notes, napari path
store/expression/<dataset>/…          count matrices (Xenium, Visium, AnnData, SpatialData): see xenium.md
```

Counts are not put in the object table. Readers that have them (Xenium bundles, and AnnData or
SpatialData files with counts) write them to the expression store (extension E1), where a gene
that a dataset does not measure is missing, never 0.

Ingesting is idempotent. A dataset is read again only if a source file's checksum, its
catalogue record, its channel records, the adapter (or its version) or the options changed;
`--force` reads it anyway. Each dataset is written to a temporary folder and then moved into
place.

In DuckDB (`ObjectStore.connect(catalog)` or `objects sql`) the views are:
- **`objects`:** every dataset's table, with columns unioned by name.
- **`dictionary`:** every dictionary, with `dataset_id`.
- **`datasets`:** the catalogue's joined dataset view, with `donor.*`, `specimen.*`, `region.*` and `cohorts`.

## Python

```python
from metaatlas.catalog import Catalog
from metaatlas.objects import ObjectStore

with Catalog.open("store") as cat:
    store = ObjectStore.of(cat)
    store.ingest(cat)                                  # everything readable
    cells = store.read("D0001-S1-cortex-3d-cytometry")
    con = store.connect(cat)
    con.sql("SELECT dataset_id, count(*) FROM objects GROUP BY 1").df()
```

An adapter for another tool is a class with `name`, `version`, `detect(path)` and
`read(path, options) -> RawTable`, registered as an entry point in the group
`metaatlas.adapters` (see `metaatlas/io/__init__.py`).
