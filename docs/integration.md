# Multimodal integration

Milestone M6 brings modalities together per donor. Imaging cell types and snRNA-seq clusters
are mapped onto one atlas cell type hierarchy. The donor × modality table then holds both, with
missing data stated explicitly. Concordance shows where two modalities agree and where they
are known to differ.

```bash
metaatlas integrate check kidney-hierarchy.yaml               # the hierarchy and mappings (offline)
metaatlas integrate plan store imaging-vs-snrna.yaml          # datasets and donors used, and why not
metaatlas integrate run store imaging-vs-snrna.yaml           # donor table, concordance, plug-ins
metaatlas integrate runs store
metaatlas-vv generate truth --omics                           # synthetic atlas with tier S3 (snRNA-seq)
pip install -e ".[omics]"                                     # AnnData / SpatialData object tables
```

## The atlas cell type hierarchy

A hierarchy file has the nodes, each with a Cell Ontology term, and each source's label
mappings:

```yaml
nodes:
  - {name: Cell, cl: "CL:0000000"}
  - {name: Epithelial, cl: "CL:0000066", parent: Cell}
  - {name: PT, cl: "CL:0002306", parent: Epithelial}
  - {name: Podocyte, cl: "CL:0000653", parent: Epithelial}
  - {name: Immune, cl: "CL:0000738", parent: Cell}
  - {name: Macrophage, cl: "CL:0000235", parent: Immune}
  - {name: T cell, cl: "CL:0000084", parent: Immune}
  # ...
mappings:
  - {source: "ibif-napari phenotype", label: PT, to: PT}             # 1:1
  - {source: "anndata:cell_type", label: PT-S1, to: PT}              # many-to-one: subtypes
  - {source: "anndata:cell_type", label: PT-S3, to: PT}
  - {source: "anndata:cell_type", label: Immune, to: Immune}         # coarsening: onto a parent
  - {source: "anndata:cell_type", label: Doublet, to: null, reason: technical artefact}
```

**The rules.**
- **The tree:** one root; every parent must exist; no cycles; node names are unique.
- **CL terms:** every term must be in the bundled CL snapshot. A term that is not under its
  parent's term in CL is reported as a note, not refused. Atlas hierarchies sometimes group
  differently from CL.
- **The source:** a mapping's `source` is the object table's `cell_type_source`. That is
  `ibif-napari phenotype` and `vtea-core` for imaging, and `anndata:<obs column>` or
  `spatialdata:<table>:<obs column>` for omics. So two annotations of the same data can map
  differently.
- **Unmapped labels:** a label mapped to `null` needs a reason. A label without a mapping is
  unmapped as well, reported as "no mapping".
- **Leaving objects out:** unmapped objects are left out of the totals, and `labels.csv` counts
  them.
- **Labels kept:** each object keeps its original label. The atlas type (`atlas_type`,
  `atlas_cl`) is added beside it.

**Levels.** The root is depth 0. At depth *d*, each object counts at its node's ancestor at that
depth. An object mapped to a shallower node stays at that node and is marked `resolved: false`
(e.g. snRNA-seq "Immune" nuclei at depth 2). This makes a parent's proportion exactly the sum of
its children's (VV-INT-04).

## The integration spec

```yaml
name: imaging-vs-snrna
release: r1
select: {cohorts: [REF, AKI, CKD], qc: [passed]}   # as in an experiment
modalities:                                        # integration modality -> catalogue modalities
  imaging: [3d-cytometry, multiplex-if]
  snrna: [snrnaseq]
hierarchy: kidney-hierarchy.yaml                   # or inline {nodes: …, mappings: …}
depth: 2                                           # the donor table's level (default: deepest)
features:
  - {name: "objects: CD68 mean", modality: imaging, types: [Macrophage]}
concordance:
  pairs: [[imaging, snrna]]
  scale: proportion                                # or logit (propeller's transform)
  known_biases:
    - "snRNA-seq: podocytes are lost in dissociation; macrophages are over-recovered"
plugins:
  - {name: pca}
rna_protein:                                       # RNA against protein per gene (E1.7)
  - {rna: xenium, protein: imaging}                # genes: every gene both measure, unless listed
```

## The donor × modality table

`donor_table.csv` (and `.parquet`) has one row per donor, with its group. For each modality it
has:
- `<modality>:status`;
- `:datasets` and `:objects`;
- per node at the table's depth, `:<node>:count` and `:<node>:proportion`;
- per feature, `:<node>:<feature>:mean` and `:n_cells`.

**Missing is never 0.** A donor without a modality has NA for all of that modality's values.
`missingness.csv` says why:

| Status | Meaning |
|---|---|
| `present` | at least one dataset used, with mapped objects |
| `missing` | no dataset of this modality |
| `excluded` | datasets, none used (the reasons, e.g. "QC failed") |
| `empty` | datasets used, but no object maps to the hierarchy |

A donor measured in a modality with no cell of a type has count 0 and proportion 0.
`proportions.csv` has the same counts and proportions for every depth (long format).

## Concordance

For each modality pair and node (at every depth), over the donors measured in both:

| Measure | Meaning |
|---|---|
| `ccc` (`ccc_low`, `ccc_high`) | Lin's concordance correlation coefficient, with a Fisher-z 95% interval |
| `pearson_r` | correlation: a high r with a low CCC means related, but not on the same scale |
| `bias` (`bias_low`, `bias_high`) | Bland–Altman bias, the mean of b − a, with its 95% CI |
| `loa_low`, `loa_high` | the 95% limits of agreement, bias ± 1.96 SD |
| `p`, `q_hierarchical`, `bias_significant` | a t-test of bias 0, adjusted hierarchically along the tree |

**Hierarchical testing** (Yekutieli 2008, `metaatlas.stats.multiple.hierarchical`):
- The nodes at depth 1 form one family, adjusted with Benjamini–Hochberg.
- A node's children are tested, as a family, only when the node itself was rejected.
- So a bias in "Immune" is looked into further, as macrophages against T cells, only when
  "Immune" itself differs.

**Known biases of the modalities** (state them in `known_biases`):
- **Dissociation (sc/snRNA-seq):** some cell types are under-recovered, e.g. podocytes and other
  large or fragile cells, and some over-recovered. This shows as a bias of known sign.
- **Annotation resolution:** a coarse label ("Immune") lowers the leaf proportions of its
  children in that modality. The parent-level comparison is unaffected.
- **Section depth:** 2D sections compared with 3D cytometry count large cells more often per
  section.

## Xenium (E1.7)

Xenium datasets are a modality like any other, for example `xenium: [xenium]`.

**Cell types.** Their cell types are the labels the reader took: graph-based clusters by default
(source `xenium:graphclust`, labels `1`, `2`, …). They are mapped onto the hierarchy in the
mappings, like any other source:

```yaml
mappings:
  - {source: "xenium:graphclust", label: "1", to: PT}
```

**Biases stated with the results.** When Xenium datasets are used, the report lists Xenium's
known biases under **Known biases**, beside the spec's own:
- only the panel's genes are measured;
- segmentation spills transcripts over from neighbouring cells;
- sections are 5–10 µm thick, against about 50 µm for 3D cytometry volumes;
- when panel families are mixed, the family is a batch.

`run.json` has them as `modality_notes`.

**The panel family as a batch key.** The datasets view joins each dataset's panel (`panel.id`,
`panel.name`, `panel.family`, …). So experiments can use `batch: [panel.family]`, and it is
checked for confounding with the groups like any batch key.

### RNA against protein, at donor level

`rna_protein` compares a gene's RNA with its protein:
- **RNA** comes from a modality with counts in the expression store (Xenium, snRNA-seq). It is
  the pseudobulk CPM per donor and atlas type.
- **Protein** comes from an imaging modality: the cell-weighted mean of the column
  `<objects>: <gene> mean`, or of `protein_feature`, such as `"cells: {gene} mean"`.

For each gene and node, `rna_protein_summary.csv` gives:
- the donors that have both (each with at least `min_cells`, default 20, cells of the type);
- the Pearson r of the logs, with its 95% interval;
- the Spearman ρ;
- the log–log slope, with its 95% interval;
- the **adjusted slope**, with its 95% interval and the `reliability` it was corrected with.

Read the adjusted slope when the question is whether RNA and protein change in proportion. The
plain slope is pulled below 1 by three things that are not biology:
- an abundant gene raises its own library, so its CPM rises less than its RNA. The adjusted
  slope compares the gene with the *other* genes' counts;
- a donor group can shift one of the two alone. The adjusted slope compares donors within their
  groups;
- the protein mean has sampling noise. The slope is divided by the share of the donors'
  variance that is not that noise (`reliability`). Below 0.5, no adjusted slope is given.

Donors measured in only one modality are counted, not used. RNA CPM uses the library over the
genes **every** RNA dataset measures, so v1 and 5K sections are on one scale.

This is an association across donors: RNA and protein come from different sections and cells.
A per-cell comparison needs a stain registered to the Xenium cells (E1.12).

## Visium (E2.5)

A spot modality takes its cell types from a stored deconvolution result:

```yaml
modalities: {imaging: [3d-cytometry, multiplex-if], visium: [visium]}
deconvolution:
  visium: {result: rctd@atlas-snrna@1, weight: spots}   # or weight: total (abundance results)
```

- **Counts:** a donor's count of a node is the sum of its spots' proportions, in
  spot-equivalents.
- **Proportions:** a donor's proportion is the mean over its spots.
- **Unmapped columns** are listed in `labels.csv` and left out.
- **Missing results:** a dataset without the result is not used, with the reason.

Importing results, mappings and the checks are in [visium.md](visium.md).

## Neighbourhoods: windows (E3, step 1)

The niche analyses of E3 (`docs/plans/neighbourhood-integration.md`) describe every modality
by spot-sized **windows**. Step 1 is the window engine, `metaatlas.integrate.neighbourhoods`:

```python
from metaatlas.integrate import neighbourhoods as nb
cells = nb.dataset_cells(object_table)                    # or (hierarchy, mappings) and a depth
w, members = nb.windows(cells, nb.WindowSpec(), z_extent=(0, 50))
composition = nb.fractions(w)
```

**`WindowSpec`:**

| Setting | Default | Meaning |
|---|---|---|
| `diameter_um` | 55 | Visium's spot |
| `spacing_um` | 100 | the hexagonal lattice's spacing (Visium's) |
| `layout` | `lattice` | or `cells`: one window around each cell |
| `slab` | `whole` | 3D: the whole volume; `single`: one slab of `slab_um`, centred; `stack`: consecutive slabs |
| `slab_um` | 10 | a Visium-matched section |
| `edge` | `drop` | windows covered less than `min_covered` (0.5) are dropped; `keep` keeps them with their covered fraction |

**What each window has:** its position, slab and thickness, covered fraction, number of cells,
and a count per type. A cell is in a window if its x, y distance is at most the radius and, in
3D, its z is in `[z_lo, z_hi)`. `members` lists each window's cells, for drill-down.

**Thickness matters.** A 50 µm cylinder holds about five times the cells of a 10 µm one, so it
finds rare types more often. VV-NBH-11 checks this against the expected effect. The thickness
is recorded with every window.

## Niche types (E3, step 2)

`metaatlas.integrate.niches` defines niche types from window compositions, transfers them to
other datasets, and keeps them as versioned records:

```python
from metaatlas.integrate import niches as N
d, train = N.define({"multiplex-if": w2d, "3d-cytometry": w3d}, types, name="kidney-niches")
d = d.rename(["cortex", "glomerular", "injury", "fibrotic"])
ref = N.NicheRegistry(store / "niches").register(d).ref        # "kidney-niches@1"
labels = N.assign(d, other_windows, "multiplex-if")           # niche, confidence, fit_p, definition
```

- **Features:** the centred log-ratio of each window's counts (pseudocount 0.5); Hellinger is
  available.
- **Clustering:** k-means (k-means++, fixed seed). For each k, the stability is the mean ARI
  between bootstrap clusterings. The suggested k is the largest with stability ≥ 0.8; the
  stability of every k is kept, and the curator can give k.
- **The mixture** (`refine="em"`, the default): the k-means niches are refined as a multinomial
  mixture, each niche a composition and a weight. A window's counts are scored as cells drawn
  from a niche, so a 6-cell and a 20-cell window are weighed correctly. Without it, the nearest
  CLR centroid moved about 0.1 of each donor's windows from healthy cortex to injury: one
  macrophage makes a small healthy window look injured in CLR space.
- **Several modalities** are defined jointly: each modality's features are centred on its own
  mean, and each niche records its share of windows from each modality.
- **Transfer:** the most probable niche under the mixture, with its posterior probability as
  the confidence (`rule="centroid"`: the nearest centroid, confidence 1 − d₁/d₂). A window whose
  counts fail a G-test against the niche's composition (p < 0.001) is **unassigned**, not
  forced into a niche.
- **Records:** the same content registers as the same version; new content under a name gets
  the next. Every assignment cites `name@version`.

**Validation** (VV-NBH-03, 04, 08), judged against a multinomial classifier that knows the
planted compositions (the best any method can do on windows of a few cells), on the same
windows:

| Measure | metaatlas | The ceiling |
|---|---|---|
| k chosen | 4 (planted 4) | |
| ARI, 2D sections (windows of ≥ 5 cells) | 0.89 | 0.90 |
| ARI, joint definition, on the 3D volumes | 0.95 | 0.95 |
| Transfer accuracy, 2D definition on the 3D volumes | 97.7% | 97.9% |
| Ordinary windows left unassigned | 0.7% | |

Before the mixture (k-means and the nearest centroid alone) these were 0.72, 0.81 and 90.9%.

## Niche abundance (E3, step 3)

**In an integration** (E3.6), `niches:` assigns a registered definition's niches to each used
dataset's windows, with cells typed by the run's hierarchy and mappings:

```yaml
niches:
  definition: kidney-niches@2       # name@version; a name alone is the latest
  modalities: [if2d, cyto3d]        # default: every modality
  depth: 2                          # atlas types at this depth (default: the table's)
  window: {diameter_um: 55, slab: whole}
  pairs: [[if2d, cyto3d]]           # concordance pairs (default: concordance.pairs)
```

The run writes:
- `niche_windows.csv`: each window's dataset, donor, modality, position, cells, niche,
  confidence and definition;
- `niches.csv`: per donor × modality × niche, the windows, the total of assigned windows, the
  proportion, the unassigned windows, the cells, and the niche's mean composition there (a
  donor without windows in a modality is NA, never 0);
- columns `<modality>:niche:<niche>:windows` and `:proportion` in the donor table;
- `niche_concordance.csv`: Lin's CCC, Bland–Altman and Pearson's r per niche, as for cell types.

`run.json` records the definition (`name@version`), the window settings, depth and rule.

**In an experiment** (E3.7), a `niche` outcome counts each unit's windows per niche and compares
them with the composition models (propeller by default):

```yaml
outcomes:
  - niche: {definition: kidney-niches@2, level: cell_type, window: {}, niches: [injury, fibrotic]}
```

Every result row cites the definition, and `run.json` records it per outcome. The windows are in
`niche_windows.csv` of the variant.

**Validation** (VV-NBH-05, 06):

| Measure | metaatlas | The ceiling |
|---|---|---|
| Mean absolute error of a donor's niche proportion (worst niche and modality) | 0.054 | 0.062 |
| Mean error beyond the windows' own (worst) | +0.017 | ≤ 0.03 |
| Power for the planted ×1.5 injury niche in AKI (30 donors per group, 1 mm sections) | 0.51 | 0.49 (the cells' true niches) |
| Type I error at α = 0.05, without an effect | 0.062 | [0.003, 0.097] |

- **The ceiling for abundance** is the oracle labelling of the same windows. Windows sample area
  on a lattice and straddle niche borders, so even the oracle's proportions are a little off
  (up to 0.04 on average for healthy cortex in 2D).
- **Concordance:** 2D sections and 3D volumes are different layouts of the same donor
  proportions, with no bias between them, and none is found. Their CCC is low (0.04–0.45),
  as it is for the planted layouts themselves (0.17–0.52): a 1 mm field holds only about 25
  niche patches, so one section says little about a donor.
- **Power** is limited by the same thing. The windows lose no power against the cells' true
  niches.

Niche pseudobulk and niche protein profiles (E3.7's feature outcomes) are `by: niche`
expression and feature outcomes; see [experiments.md](experiments.md).

### Gene programmes in niches (E3.3)

A **programme** is a gene set with weights, kept as a versioned record
(`<store>/programmes/<name>/v<N>.json`):

```python
from metaatlas.integrate.programmes import Programme, ProgrammeRegistry
p = ProgrammeRegistry.of(catalog).register(Programme.read("pt-injury.yaml"))   # "pt-injury@1"
```

```yaml
# pt-injury.yaml
name: pt-injury
genes: [HAVCR1, LCN2, VCAM1]   # or gene: weight
source: curated                # curated, found or imported
min_fraction: 0.5              # the share of the weight a dataset must measure
```

**Using programmes in an integration.** Add them to the integration's niches with
`niches: {programmes: [pt-injury@1]}`. Each Visium spot then carries a `p:<name>` score: log1p of
the weighted mean CP10k of the genes. The score is NA where less than `min_fraction` of the
weight is measured, never 0.

**How they enter the definition** (`define(..., programmes=[...])`):
1. The composition niches are found exactly as without programmes.
2. Each modality's scores are regressed on the windows' type proportions. The coefficients are
   kept, and the residual is the cells' state rather than their number.
3. Each composition niche is split in two if its residual scores are two populations:
   - two Gaussians beat one by BIC;
   - the smaller part holds ≥ 15% (`split_min_share`);
   - the means are ≥ 1.5 sd apart (`split_separation`).

   The high part is named "<niche> (<programme> high)", and `settings["splits"]` records each
   split.
4. **Transfer** (`assign`): windows with scores use them, with a Gaussian per niche in the
   posterior. Windows without scores, such as imaging or a panel without the genes, cannot tell
   the two halves apart. They get the pair's **composition-equivalent group** ("A | B"), with
   `equivalent_group` set. Abundance counts the group as a row of its own.

A joint clustering of composition and scores was tried first. It merged the two niches at equal
weight, and broke the others at higher weights.

**Validation (VV-NBH-12):** half the healthy-cortex patches of tier S3b are an "injured cortex"
with the same composition, whose PT cells express 20 genes ×4.

| Measure | Result |
|---|---|
| Splits found (k = 4 composition niches) | 1: the healthy + injured niche (separation 1.9 sd, high part 28%) |
| Balanced accuracy, pure spots of the pair | 89% (oracle threshold 95%) |
| Composition alone | both in one niche |
| Imaging windows of the pair given the group | 100% of 427 |
| Other niches | unchanged, none grouped |

## Visium spots as neighbourhoods (E3.2, E3.5)

A spot modality, one with a `deconvolution:` entry, takes part in `niches:` through its spots.
Each spot under tissue is a window: a 55 µm disc in a 10 µm section, at its position.

Its composition is the deconvolved one: a **probability**, not counted cells. A spot window
carries **expected counts**, the proportions × `cells` per spot. The niche mixture reads those
as it reads counted cells:
- it weighs a spot by its cells;
- its test of fit uses them.

```yaml
deconvolution:
  visium: {result: rctd@atlas-snrna@1}
niches:
  definition: kidney-niches@2
  spots:
    cells: 8              # expected cells per spot; or "abundance" (the result's per-spot total, e.g. cell2location)
    smooth: 0.0           # 0..1: each spot becomes (1 − s) × its own + s × its neighbours' mean composition
    smooth_um: 150        # neighbours: centres within this distance (Visium's six nearest are 100 µm away)
  correction: if2d        # optional (E3.5): calibrate the deconvolution bias against this modality
  # correction: {Podocyte: 0.5, Macrophage: 1.3}   # or give the factors (e.g. from a larger study)
```

**Cells per spot** sets how much one spot weighs against the niches' prior. Count nuclei in
the H&E of your tissue to choose it; 8 is a common kidney value.

**Smoothing** borrows strength from neighbouring spots against deconvolution noise, at the cost
of blurred niche borders. It is off by default.

**Types.** Deconvolved columns are mapped onto the hierarchy and summed to the niches' depth.
A column mapped to a coarser node (a reference type "Immune" when the niches split immune
cells) cannot be split. Its share is reported per dataset (`unresolved_share` in `run.json`).

**Defining niches with spots** (the joint definition, the plan's default):
`Integrations(catalog).windows(spec)` returns every used dataset's windows by modality, with
spots for spot modalities, for `niches.define`.

### The bias correction (E3.5)

Deconvolution under- or over-recovers some types; fragile podocytes are one example. The
correction divides each spot's proportion of a type by that type's **factor**, then
renormalises the spot.

**Calibrated factors** (`correction: <modality>`) make the corrected spots' mean composition
equal that modality's, over the donors measured in both. They are found by a fixed-point
iteration.

A plain ratio of the two modalities' means is not the bias. Each spot is renormalised after
the bias acts, so a type that clusters in some spots shows a weaker bias in the means than it
has per spot. On tier S3b, a planted ×0.5 for podocytes shows as 0.70 in the means. The ratio
is reported beside the factor.

**What the factors carry.** Calibrated factors measure the deconvolution bias **and the
sections' own differences**: Visium and imaging are different sections, laid out differently.
With few donors, those differences are large for patchy types. On S3b's 10 donors with no bias
planted, the factor for podocytes is 0.43. So each factor has a donor-bootstrap interval (95 %,
100 resamples). It is **supported** only when the interval excludes 1. `run.json` lists the
supported types under `correction.supported`.

Apply a correction only where its factors are supported, or use factors from a study designed
to measure them (`correction: {type: factor}`), such as adjacent sections of many donors.

**Reporting.** Results are always given with and without the correction. The corrected spots
are a modality of their own, `<modality>:corrected`, in:
- `niche_windows.csv`;
- `niches.csv`;
- the donor table;
- niche concordance, where every pair with the spot modality is repeated with the corrected one.

`niche_bias_factors.csv` has, for each type: the factors, their intervals and support, the
spot and target means, and the corrected mean.

### Validation (VV-NBH-13, the Visium half of VV-NBH-05)

This runs on the niche tier and tier S3b in one catalogue. S3b's sections follow the same
donors' niche proportions. The niches are defined on the 2D windows, then transferred to the
spots.

| Measure | Result |
|---|---|
| Spots as windows: positions, expected counts | all 580 spots; 2e-4 µm; exact |
| Mean absolute error of a donor's niche proportion, perfect table (worst niche) | 0.047, against 0.042 for the oracle labelling of the spots' true cells |
| Calibrated factors, noisy table ÷ perfect table, against the planted bias | Podocyte 0.60 (0.54), Macrophage 1.32 (1.40) |
| Factors supported where no bias is planted (10 donors) | none: every interval holds 1 |
| Mean-composition error after correcting with the planted factors | 0.017 → 0.004 |
| Largest niche-abundance shift from the perfect table, after correcting | 0.019 → 0.006 |

The noisy table's deconvolution bias moves niche abundance only a little (0.02). The mixture
assigns niches from the whole composition, and a ×0.5 on one rare type seldom changes the most
likely niche.

### In the GUI (E3.8)

Integration → Results → pick a run with niches → **Neighbourhoods**:

- **Modality**: the niche proportions per donor for each modality, including
  `visium:corrected` when a correction ran.
- **Composition** (niche × type): click a niche to show its concordance.
- **Niches per donor**: click a donor's bar to open their section's niche map.
- **Niche map**: Visium spots at true size over the H&E, or imaging window centres, coloured by
  niche.
- **Concordance**: scatter and Bland–Altman of the niche's proportions between the two
  modalities of a concordance pair.
- **Spot bias factors**: each type's factor, its donor-bootstrap interval, and whether it is
  supported and applied.

Everything comes from `GET /integrations/{name}/runs/{run}/niches` (with `modality`,
`dataset`, `res`), so a web front end shows the same views. VV-NBH-09 checks that the views
show the run's tables unchanged, that drill-down works, and that bad requests are refused.

## Adjacent sections (E3.11)

A Visium section can be compared spot by spot with an **adjacent section** of the same
specimen, imaged (multiplex IF, CODEX, 3D cytometry) or Xenium. This sits beside the
per-donor comparison. The curator links the two in the manifest's `datasets` sheet (see
[catalog.md](catalog.md)):

| Column | Meaning |
|---|---|
| `adjacent` | the other dataset (the same specimen) |
| `adjacent_distance_um` | the distance between the sections, µm (required with `adjacent`) |
| `adjacent_transform` | optional: a JSON file `{"matrix": 2 × 3 or 3 × 3}`, the affine from the Visium µm frame (the H&E's) to the adjacent section's, e.g. from IBIF napari's registration |

The spec turns the mode on for a spot modality:

```yaml
adjacent:
  modality: visium        # a spot modality (in deconvolution:)
  flag_um: 20             # sections further apart: compared, with a warning ("flagged")
  refuse_um: 100          # further apart still: not compared spot by spot ("refused")
  use_transform: true     # use adjacent_transform when given; else register
  raster_um: 10           # registration grid
  sigma_um: 15            # smoothing of both images
  max_rotation_deg: 45
  non_rigid: false        # local Lucas–Kanade shifts on top of the affine
  min_score: 0.3          # a registration scoring less (NCC): flagged
  min_coverage: 0.8       # spots less covered by the adjacent tissue: edge spots, left out
  min_cells: 3            # adjacent cells a spot needs to be compared
```

**The limits are the study's.** The defaults (20 and 100 µm) are provisional until the first
real data. The limits used are recorded in `run.json` (`adjacent.limits`), with the status of
every pair.

**Registration.** When no transform is given, two images of the tissue are made on a grid in
the Visium frame:
- the H&E's darkness, from the hires image;
- the adjacent section's cell density, sampled through the transform being estimated.

Their normalised cross-correlation is then maximised:
1. rotations searched with the centroids matched;
2. a similarity fitted;
3. a full affine fitted.

Only cell positions are used, never their types or the deconvolution, so the comparison is not
circular. Each registered pair reports:
- its `score` (the NCC);
- its `uncertainty_um`: the shift that lowers the NCC by 1 %, from its curvature;
- its rotation and scale.

**Per spot.** The adjacent cells are mapped into the Visium frame and typed at the
integration's depth. Each spot counts the cells within its radius (27.5 µm). Its `coverage`
is the share of the spot's footprint inside the adjacent tissue: where the cells are at least
half as dense as is usual there. Gaps smaller than one spot's footprint count as tissue, because
cells are not evenly spaced and leave small thin places all over a section. The adjacent proportions are
compared with the deconvolution's, at the same depth. Spots with too little coverage, or too
few cells, are left out.

| File | Contents |
|---|---|
| `adjacent_pairs.csv` | per pair: distance, status (ok / flagged / refused), transform (given / registered), score, uncertainty, rotation, scale, the matrix, spots, edge spots, spots compared, mean absolute error, dominant-type agreement and its chance level, why a pair is flagged or refused |
| `adjacent_types.csv` | per pair and type: Lin's concordance (CCC), Pearson r, mean absolute error, and the mean proportion in each section |
| `adjacent_spots.csv` | per spot: position, coverage, adjacent cells, compared, and `deconvolution:<type>` beside `adjacent:<type>` |

Neighbouring sections are different cells, so the per-spot agreement is limited by sampling.
In the quick synthetic atlas a spot holds about 10 cells, and the mean absolute error per
type is about 0.12 even with perfect registration. Read the CCC per type across many spots;
the error of one spot means little.

### Validation (VV-NBH-10, VV-NBH-14)

The test data is the niche tier and tier S3b. Each Visium section has a synthetic adjacent
multiplex-IF section (`vv.synth.adjacent`):
- the same niche layout, sampled anew;
- rotation within ±20°, scale 0.97–1.03 and shift within ±80 µm;
- a 6 µm warp;
- a disc where the niche changes;
- distances of 10, 40 and 150 µm;
- one section in five ships its affine.

| Measure (full atlas) | Result |
|---|---|
| Sections mapped through a given transform | 9, unchanged |
| Registration residual beyond the warp (26 sections) | mean 8.3 µm, worst 11.5 µm (limit: a spot radius / 3, 9.2 µm) |
| Residual ÷ reported uncertainty | at most 0.98 |
| Per-spot error ÷ the error with the cells' true positions | 1.00 (3,131 spots) |
| Niche agreement per spot, away from borders and the change | 100 % (2,364 spots) |
| Error inside the changed disc against outside | 0.253 against 0.117 |
| Spots well inside the tissue flagged as edge spots | 62 of 2,970 (limit 5 %) |
| Statuses at 10 / 40 / 150 µm with limits 20 / 100 µm, and 50 / 200 µm | as set |

The plan asked for a residual within a spot radius / 4 (6.9 µm); 8.3 µm misses it. The
synthetic tissue has uniform density inside, so only its outline and niche borders steer the
fit. The residual does not reach the per-spot comparison, which matches that with the true
positions.

## Plug-ins

Plug-ins do deeper integration, such as MOFA+ factor models or reference transfer, without
changing the core. A plug-in is any object with `name`, `version` and
`run(context, options) -> dict`.
- **Where it is found:** among the built-in plug-ins and the `metaatlas.integrations` entry
  points.
- **What it gets:** the donor table, the long proportions, the missingness, the hierarchy, an
  iterator over the harmonised object tables per modality, and its own output folder
  `plugins/<name>/`.
- **If it fails:** the failure is reported in `run.json`, and the core results are kept.

```toml
[project.entry-points."metaatlas.integrations"]
mofa = "my_package.mofa:MofaPlugin"
```

Built in: `pca`. It is a principal component analysis of the donors' centred log-ratio
proportions, across the modalities, for the donors measured in all of them. Its options are
`modalities`, `components`, `pseudocount` and `scale`.

## Tier S3 of the synthetic atlas

`metaatlas-vv generate truth --omics` (or `metaatlas.vv.synth.omics.add`) gives each snRNA-seq
dataset an AnnData file. Its nuclei are drawn from the donor's true proportions, with planted
biases:
- **Dissociation efficiency:** per type, e.g. podocytes 0.45 and macrophages 1.3.
- **Subtype labels:** `PT-S1`/`PT-S3` and `EC-GC`/`EC-PTC`.
- **Coarse labels:** 25% of immune nuclei are labelled only `Immune`.
- **Artefacts:** 3% doublets and 1% `Unknown`.

`truth/omics.csv` has each donor's expected proportion per node and depth in both modalities.
VV-INT-01 to 04 check the integration against it, and against the raw files read without the
object store. Spot-level spatial transcriptomics mixtures (the `visium` datasets) are not
simulated yet.
