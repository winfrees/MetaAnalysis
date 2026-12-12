# Visium datasets

Extension E2, the Visium step (plan: [plans/omics-visualization.md](plans/omics-visualization.md),
tasks E2.4, E2.7 and E2.8). This page covers:
- the Space Ranger reader;
- the spot map and the image tiles;
- Visium in IBIF napari;
- the synthetic tier S3b.

- deconvolution results: import, mapping, spot maps and integration (E2.5). Running the
  methods and building references is in [deconvolution.md](deconvolution.md).

A Visium dataset's own labels are Space Ranger's clusters, which are tissue domains, not cell
types. Cell types per spot come from deconvolution.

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

## Deconvolution results (E2.5)

A deconvolution result gives each spot a value per cell type. It is named by its **method**
and its **reference** (the single-cell reference it was deconvolved against), and stored per
dataset as `method@reference`. Results made elsewhere are imported; the deconvolution
pipelines (E2.5, with references built by E2.10) store theirs the same way.

### Importing a result

The table is a CSV, TSV or Parquet file with one row per spot: a barcode column (`barcode`,
`spot`, or the first column) and one numeric column per type.

```
barcode,PT,Podocyte,Endothelial,Macrophage,T cell,Fibroblast
AACGTCAT...-1,0.62,0.00,0.18,0.05,0.03,0.12
```

```
metaatlas deconvolution import STORE D0003-S1-glomerulus-visium rctd.csv --method rctd --reference atlas-snrna@1
metaatlas deconvolution import STORE --folder results/ --suffix .rctd.csv --method rctd --reference atlas-snrna@1
metaatlas deconvolution list STORE [DATASET]
```

With `--folder`, each file `<dataset><suffix>` is imported for its dataset. Before importing,
ingest the dataset (`metaatlas objects ingest`): its spots are the barcodes a table is checked
against.

**Checks.** The import is refused when:
- a value is negative, missing or not a number;
- a barcode appears twice;
- a barcode is not a spot of the dataset.

Spots without a row, and rows that are all 0, are counted and reported. The import is also
refused when the same method and reference are already stored; `--replace` replaces the
result, and the old one's provenance (file, checksum, date) is kept in its history.

**Proportions or abundances.** A table whose rows all sum to 1 (within 10⁻³) holds
proportions, as RCTD and ENIGMA give. Any other table holds abundances (estimated cells, as
cell2location gives). Abundances are kept as given; their proportions are each row over its
total.

### Mapping onto the hierarchy

A type column maps to the atlas node of the same name. Other names need a mapping: a CSV with
columns `column, node`, or a YAML of `column: node`. An empty node means "not a cell type",
e.g. a background column.

```
metaatlas deconvolution import STORE DATASET c2l.csv --method cell2location --reference atlas-snrna@1 --mapping c2l-map.csv
```

A column that maps to nothing is listed as unmapped, with the reason, and left out. Each spot
is then renormalised over its mapped types: an unmapped type is never folded into another one.
Mappings can also be given in the integration spec (below), which add to the import's.

### In integrations

An integration names the result for its spot modality:

```yaml
modalities: {imaging: [3d-cytometry, multiplex-if], visium: [visium]}
deconvolution:
  visium: {result: rctd@atlas-snrna@1, weight: spots}
concordance: {pairs: [[imaging, visium]]}
```

- **A donor's count of a node** is the sum, over its spots, of the node's proportion. This
  count is in spot-equivalents.
- **A donor's proportion** is that count over the donor's total, i.e. the mean over spots.
- **`weight: total`** (abundance results only) weighs each spot by its estimated cells.
- **Coarser levels** are sums over the hierarchy, as for every modality.
- **`labels.csv`** lists each type column in spot-equivalents, mapped or not.
- **Missing results:** a Visium dataset without the named result is not used, and
  `datasets.csv` says why.

### On the spot map

In the spot map, `color` can be `deconv:<method>@<reference>:<type>` for a type's proportion,
or `deconv:<method>@<reference>:dominant` for each spot's largest type. Both name the method
on the plot. The desktop's Spatial tab lists every stored result under **Deconvolution**.

## Spatial statistics (E2.6)

Two statistics over a section's spots. Spots are neighbours when their centres are within
`radius_um`; 150 µm gives each spot its six nearest on the 100 µm lattice.

- **Moran's I of a gene**, of log1p counts per 10,000. Without spatial structure its
  expectation is −1/(n − 1). The z-score uses the variance under randomisation (Cliff and Ord),
  which allows for skewed values.
- **Neighbourhood enrichment between deconvolved types.** A spot is a mixture, so the
  statistic uses proportions instead of labels: for types a and b, the mean proportion of b in
  the neighbours of a's spots, weighted by how much of a each spot holds. The null permutes
  whole spots over the positions. When every spot is a single type, this is exactly the cell
  statistic of `stats.spatial`.

**In the desktop:** Datasets → a Visium dataset → **Spatial statistics**. Enter genes (or leave
it empty for every gene, the highest shown), optionally pick a deconvolution result, and press
**Compute**. Click a gene's bar to map it, or a cell of the enrichment matrix to map its
*from* type. The service endpoint is `GET /datasets/{dataset}/spatial-stats`.

**In experiments:** both are outcomes (docs/experiments.md):
- `spatial` with `source: spots` and the deconvolution `result`: a unit's value is the mean
  enrichment z of its sections, weighted by the *from* type's total proportion;
- `autocorrelation` with `genes`: a unit's value is the mean Moran's I of its sections,
  weighted by their spots.

Both are compared between groups with the unit-level linear model (one test per pair or
gene; the genes of an outcome are adjusted together).

**Validation (VV-VIZ-11)**, on tier S3b in the niche tier's planted niches:

| Measure | Result |
|---|---|
| Moran's I against a dense calculation (5,127 gene × section values) | worst relative error 2e-12 |
| Analytic sd against 2,000 permutations (20 genes) | within 4 % |
| Rejections at 5 % for genes placed at random (2,000) | 0.050 |
| Soft enrichment with one type per spot, against `stats.spatial` | identical |
| Rejections at 5 % for mixtures placed at random (2,160 pair z) | 0.060 |
| Sign of the mean enrichment against the planted co-location (noisy table) | 8 of 8 pairs |
| Marker genes where their type's true share is patterned (26 section × marker pairs) | mean z 2.0 (null 0); 54 % significant (null 5 %) |

The quick truth's sections are small (about 45 spots), which limits power for single genes.
The planted HAVCR1 effect in AKI has too few AKI donors in the quick truth to be a criterion;
its estimate is reported.

## Region summary

**Genes → By region** shows a gene, or a deconvolved type's proportion, per annotated region
(the dataset's region, its UBERON term) and donor: one point per donor and region, coloured by
cohort. To show a proportion, type `method@reference:Type` in the field beside the button,
such as `rctd@atlas-snrna@1:PT`.
- **A gene:** log1p of its counts over the library × 10⁴, pooled over every spot (or cell) of
  the donor's datasets in that region. It works for any modality with counts.
- **A proportion:** the type's mean over those spots.
- **Missing data:** a dataset that does not measure the gene, or lacks the result, is left out
  and named under the plot, never counted as 0.

The endpoint is `POST /region-summary`. Its body is the Genes selection plus `gene`, or
`result` and `type`. The answer has one row per region and donor, and a per-region summary
(donors, mean, sd). VV-VIZ-12 checks the values against an independent reading of the `.h5`
matrices and the deconvolution tables.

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

**VV-VIZ-04** ("Deconvolution results are imported and mapped exactly") checks:
- import of every S3b table;
- donor sums against an independent sum of the files;
- the listing of unmapped and background columns;
- that four invalid tables are refused;
- abundance tables.

**VV-VIZ-05** ("Spot-based proportions recover the truth") checks:
- with the perfect table, donor proportions equal the truth;
- with the noisy table, concordance recovers the planted bias of every type within 0.02;
- Podocyte and Macrophage are flagged.

**VV-VIZ-03** ("Spots are drawn at the right place and size over the image") checks these
points, on tier S3b through the service:
- **Positions:** spot centres are within 1 image pixel of Space Ranger's pixel × scale factor,
  on both images and in both layouts.
- **Size:** the diameter is within 2 % of 55 µm.
- **Drawing:** the spot map draws every spot at that size over the image's extent.
- **napari:** the layers put each spot on its pixel.
- **Registration:** the image's darkness under a spot follows its cells (Spearman ρ 0.92 in
  the quick atlas, against 0.11 half a spot spacing off).
- **Counts:** gene colours equal h5py's reading of the matrix.
