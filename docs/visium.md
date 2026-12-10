# Visium datasets

Extension E2, the Visium step (plan: [plans/omics-visualization.md](plans/omics-visualization.md),
tasks E2.4, E2.7 and E2.8). This page covers:
- the Space Ranger reader;
- the spot map and the image tiles;
- Visium in IBIF napari;
- the synthetic tier S3b.

Deconvolution (cell types per spot: E2.10 and E2.5) comes next. Until then, a Visium dataset's
labels are Space Ranger's clusters, which are tissue domains, not cell types.

## In the manifest

A Visium dataset has one file row: its Space Ranger `outs/` folder, with format `visium`
(role `omics`):

```
dataset,path,role,format
D0003-S1-glomerulus-visium,data/visium/D0003-S1-glomerulus-visium,omics,visium
```

Without a format, a folder with `spatial/scalefactors_json.json` is recognised as Visium.

## What is read

| File | What it holds |
|---|---|
| `filtered_feature_bc_matrix.h5`, or the MEX folder `filtered_feature_bc_matrix/` | counts, spots × genes, for the spots under tissue |
| `spatial/tissue_positions.csv` (Space Ranger ≥ 2, with a header), `tissue_positions_list.csv` (1.x, no header) or `tissue_positions.parquet` | per barcode: `in_tissue`, `array_row`, `array_col`, `pxl_row_in_fullres`, `pxl_col_in_fullres` |
| `spatial/scalefactors_json.json` | `spot_diameter_fullres`, `tissue_hires_scalef`, `tissue_lowres_scalef` |
| `spatial/tissue_hires_image.png`, `tissue_lowres_image.png` | the H&E, downsampled from the full-resolution image |
| `analysis/clustering/gene_expression_graphclust/clusters.csv` (`graphclust/` in 1.x) | graph-based clusters |

**Positions in µm.** A spot is 55 µm across, so the full-resolution image has
`55 / spot_diameter_fullres` µm per pixel. A spot's centre is `pxl_col_in_fullres` (x) and
`pxl_row_in_fullres` (y), times that.

**Pixel convention.** As in Space Ranger and scanpy, a spot at full-resolution pixel `p` is at
pixel `p × scalef` of the hires or lowres image. Pixel `i`'s centre is at `i × µm per pixel`,
so an image `w` pixels wide spans −½ to `w − ½` pixels. That span is the image's `extent_um`.

**The object table** has one row per spot under tissue. Its columns:
- `centroid_x_um`, `centroid_y_um`;
- the spot's area;
- `spots: barcode`, `spots: array_row`, `spots: array_col`, `spots: in_tissue`;
- `spots: diameter (µm)`;
- `spots: total_counts`, `spots: n_genes`.

`cell_type` is the clustering, and `cell_type_source` is `visium:graphclust`. Counts go to the
expression store, with the barcodes as cell ids. The geometry is kept with the object table
(its `napari` record), so the spot map and IBIF napari need no second reading. It holds µm per
pixel, the spot diameter, each image's path, scale factor, µm per pixel, size and extent.

**Options** (`metaatlas objects ingest STORE DATASET --option KEY=VALUE`, as for every reader):

| Option | Meaning |
|---|---|
| `spots` | `in_tissue` (default), or `all`: every spot of the array; spots off tissue have no counts |
| `cell_type` | `graphclust` (default), `kmeans_<k>`, a CSV of `barcode, label` (relative to the folder), or `none` |
| `microns_per_pixel` | overrides the 55 µm spot's scale |
| `genes` | genes to copy into the object table as `expr:<gene>` (counts), separated by `;` |

**Errors.** The read fails when:
- there is no `scalefactors_json.json`, or it has no `spot_diameter_fullres`;
- there is no positions file;
- a spot under tissue is missing from the matrix;
- an annotation that was asked for does not exist.

A gene asked for that the output does not have is left out, with a note; it is never shown as 0.

## The spot map and tiles

`GET /datasets/{dataset}/spots?color=cell_type&res=lowres` returns:
- every spot, with its barcode, x and y in µm, and its value;
- the spot diameter;
- the image it is drawn over;
- the plot specification.

`color` is an object table column or `gene:<symbol>`. `res` is `lowres`, `hires` or `none`.
In the specification, the image is a Vega-Lite `image` layer with its corners at the image's
extent. The spots are circles with `usermeta.spots.diameter`, which the desktop draws at that
diameter in µm.

`GET /datasets/{dataset}/image?res=hires&x0=…&x1=…&y0=…&y1=…&max_px=…` returns a crop in µm as
a PNG `data:` URL, with its extent. It is downsampled to at most `max_px` pixels a side, so a
web client can ask for tiles of the view it shows.

In the desktop app (Datasets → Spatial), **Image** picks the lowres or hires image, or none.

## In IBIF napari (E2.8)

**Open in IBIF napari** adds two layers:
- the hires H&E (lowres when there is no hires), scaled to µm;
- the spots, as a Points layer in µm, 55 µm across, coloured by cluster, with every
  spot's columns as properties.

The two layers share one physical frame, so a spot sits on the pixel Space Ranger gives it.

## Tier S3b (E2.7)

`metaatlas-vv generate TRUTH --visium` gives every Visium dataset of the synthetic atlas a
Space Ranger output. See `metaatlas.vv.synth.visium` for the full description. In short:
- **Tissue:** the niche tier's planted niches, with each donor's niche proportions.
- **Array:** the 55 µm / 100 µm lattice.
- **Image:** a synthetic H&E with every nucleus drawn.
- **Counts:** summed from each spot's cells, with a planted HAVCR1 effect in PT cells of the
  injury niche in AKI donors.
- **Layouts:** both position file layouts, alternating.

Its truth has every spot's position (pixels and µm), cells per type, majority niche and
library factor. Perfect and noisy deconvolution tables are written for E2.5's import.

## Verification

VV-VIZ-03 ("Spots are drawn at the right place and size over the image") checks these
points, on tier S3b through the service:
- **Positions:** spot centres are within 1 image pixel of Space Ranger's pixel × scale factor,
  on both images and in both layouts.
- **Size:** the diameter is within 2 % of 55 µm.
- **Drawing:** the spot map draws every spot at that size over the image's extent.
- **napari:** the layers put each spot on its pixel.
- **Registration:** the image's darkness under a spot follows its cells (Spearman ρ 0.92 in
  the quick atlas, against 0.11 half a spot spacing off).
- **Counts:** gene colours equal h5py's reading of the matrix.
