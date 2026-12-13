# Deconvolution: references and method pipelines

Extension E2, tasks E2.10 (references) and E2.5 (deconvolution as a pipeline step). Plan:
[plans/omics-visualization.md](plans/omics-visualization.md). Importing results made
elsewhere, mapping them onto the hierarchy, the spot map and integrations are in
[visium.md](visium.md#deconvolution-results-e25).

A Visium spot (55 µm) holds several cells. Deconvolution estimates each spot's cell types from
its counts and a **single-cell reference**: per-type expression signatures from annotated
single-cell or single-nucleus data. In metaatlas:

1. you **build a reference** from the catalogue's single-cell datasets. It is a versioned
   artefact, such as `atlas-snrna@1`;
2. a **deconvolution pipeline** names a method, its settings and that reference. It runs through
   the pipeline engine on every Visium dataset that fits;
3. each result is **stored** per dataset as `<method>@<reference>`, such as `rctd@atlas-snrna@1`,
   and checked as an imported table is;
4. an **integration** or the spot map uses it by that name.

Four methods are available:

| Method | What it is | Needs |
|---|---|---|
| `nnls` | built in: non-negative least squares of each spot's counts on the signatures. A baseline, and the end-to-end test of the machinery | nothing |
| `rctd` | RCTD, from the spacexr R package (Cable et al. 2022) | R and spacexr: `envs/rctd.yml` |
| `cell2location` | cell2location (Kleshchevnikov et al. 2022): a Bayesian model giving cell abundances | Python and cell2location: `envs/cell2location.yml`; a GPU helps |
| `enigma` | ENIGMA (Wang et al. 2023): its proportion stage, with each spot as a sample | R and ENIGMA: `envs/enigma.yml` |

The external methods run in their own environment, through wrapper scripts shipped with
metaatlas, in `metaatlas/pipelines/deconv_scripts/`. Any other method can use the same file
contract; see [Your own method](#your-own-method).

> **Status.** The machinery is tested: the reference builder (VV-VIZ-08), the engine,
> caching, storage, failures and the external-command contract (VV-VIZ-09), and the built-in
> `nnls` against the synthetic truth. Each wrapper's input and output handling is tested by a
> dry run (`tests/test_deconvolve.py`). **The wrappers have not yet been run against the
> installed RCTD, cell2location and ENIGMA packages.** Those were not installed where this
> was built. Before relying on a wrapper, run it once on a small dataset (step 5 below) and
> compare it with the method's own tutorial output. The ENIGMA wrapper is the least certain:
> ENIGMA's function arguments have changed between releases, and the wrapper passes the
> cell-type column under both names it has used.

## 1. Build a reference

First import and ingest the single-cell datasets, so that each has an object table with its
labels and its counts in the expression store:

```bash
metaatlas import  store manifest/
metaatlas objects ingest store                # every dataset with a table (h5ad, Xenium, Visium …)
```

Then write a reference spec:

```yaml
# atlas-snrna.yaml
name: atlas-snrna                  # registered as atlas-snrna@1, @2, …
release: r1                        # the catalogue release the datasets come from
select: {modality: [snrnaseq], qc: [passed]}      # any selection an experiment accepts
hierarchy: kidney-hierarchy.yaml   # the integration's hierarchy and label mappings (or inline)
depth: null                        # the hierarchy level of the types (default: the deepest)
min_cells: 50                      # a type needs this many cells …
min_donors: 3                      # … from this many donors, else it is coarsened (below)
max_cells_per_type: 2000           # cells per type kept for the methods (sampled, seeded)
seed: 0
```

Build it, then look at what came out:

```bash
metaatlas reference build store atlas-snrna.yaml
metaatlas reference show  store atlas-snrna       # the latest version, or atlas-snrna@1
metaatlas reference list  store
```

The output of `show` looks like this:

```
atlas-snrna@1  release r1  41250 cells  18034 genes  24 datasets
       type  cells  donors  kept
Endothelial   6710      22  2000
 Fibroblast   5910      21  2000
     Immune   1520      19  1520
        ...
coarsened Macrophage -> Immune (because T cell: 131 cells < 140)
coarsened T cell -> Immune (because T cell: 131 cells < 140)
unresolved cells (left out): 0; unmapped cells: 12
```

What the builder does:
- **Types.** Each cell's label is mapped onto the hierarchy, as in an integration, and taken to
  `depth`.
  - Unmapped cells are left out and counted.
  - Cells mapped only to an inner node above the types are **unresolved**, such as a nucleus
    labelled just "Immune". They are left out and counted.
- **Coarsening.** A type with fewer than `min_cells` cells, or with cells from fewer than
  `min_donors` donors, is merged with its siblings into their parent. The types stay a cut of
  the tree, so coarser levels remain exact sums. A parent that becomes a type also takes its
  unresolved cells. Every merge is reported with its reason.
- **Signatures.** The mean count per cell of each type (genes × types), after scaling each
  dataset to one median library size. The scaling is per dataset, not per cell, so a type with
  more RNA per cell keeps its larger signature. That matters to `nnls`: it estimates
  proportions of cells, not of RNA.
- **Genes.** Every gene the reference datasets have in common. A run uses those also measured
  in the spots.
- **Versions** are immutable. If a build has the same content (spec and source files) as an
  existing version, that version is returned. Anything else gets the next number.

A reference is written to `store/references/<name>@<version>/`:

| File | Contents |
|---|---|
| `reference.json` | the spec and its hash, the types (cells, donors, cells kept), coverage of the hierarchy's leaves, merges, unresolved and unmapped cells, the source datasets and their checksums |
| `signatures.parquet` | genes × types: mean counts per cell |
| `cells/` | the kept cells for R tools: `matrix.mtx.gz` (genes × cells), `genes.tsv`, `obs.csv` (cell, type, donor, dataset) |
| `cells.h5ad` | the same cells for Python tools (cells × genes); written when anndata is installed |

**scRNA-seq and snRNA-seq.** Build one reference of each, such as `select: {modality:
[scrnaseq]}`. Whole-cell RNA is closer to what a spot captures, but scRNA-seq can lose fragile
types; `missing_leaves` in `reference.json` lists them. Run a method with each reference, and
compare the results with the concordance view (VV-VIZ-05).

**Telling the nuclear bias apart from noise.** Nuclei hold only part of a cell's RNA, and that
part differs by type. Against an snRNA-seq reference, a type whose nuclei hold a small share
of its RNA has a small signature, so it is **over-estimated**: its proportion is about the true
one divided by its nuclear share, renormalised. `deconvolution.reference_agreement` compares two
results for the same spots, per type. With the scRNA-seq result first and the snRNA-seq result
second, `relative_share` estimates each type's nuclear share relative to the other types:

```python
from metaatlas.deconvolution import DeconvolutionStore, reference_agreement
st = DeconvolutionStore.of(catalog)
a = st.proportions(ds, "rctd@atlas-scrna@1")
b = st.proportions(ds, "rctd@atlas-snrna@1")
reference_agreement(a, b, labels=("sc", "sn"))    # type, mean_sc, mean_sn, ratio, log2_ratio, relative_share, correlation
```

Per spot, the sampling noise of a few cells is as large as the bias. Compare pooled results
(per section or per donor, as the integration's donor table does) to read the bias.

### Trajectory states (E4.7b)

A reference can split one type into the states of a trajectory, from an analysis
(docs/unsupervised.md) of its own single-cell datasets. A deconvolution then places the states
in the tissue: for example, how far each spot's PT cells are along injury, and whether they are
on the failed-repair lineage.

```yaml
# atlas-snrna-states.yaml
name: atlas-snrna-states
release: r1
select: {modality: [snrnaseq], qc: [passed]}
hierarchy: kidney-hierarchy.yaml
states:
  analysis: kidney-rna         # an analysis whose run has the trajectory
  run: null                    # its run id; default the latest
  trajectory: pt
  type: PT                     # the reference type to split
  bins: 4                      # equal bins of pseudotime
  branch: 0.5                  # past this, each bin is split by lineage
```

**Which state each cell gets.**
- A cell of the type gets `PT pt 2/4`, its bin.
- Past the branch, it gets `PT pt 3/4 (PT failed)`: the declared end of its lineage, meaning the
  declared lineage with the largest weight.
- Cells of the type that the run does not hold stay `PT`; `reference.json` counts them under
  `states.outside`.
- A state with fewer than `min_cells` cells, or fewer than `min_donors` donors, is merged into
  the previous bin of its lineage, and the merge is listed.

`reference.json` records:
- the run and the trajectory file's checksum, so a new run makes a new version;
- each state's cells, donors, bin, lineage and mean pseudotime.

A pipeline step against this reference stores the states as columns, mapped to their type. The
integration and the region views therefore see PT as before. To read the states:

```python
from metaatlas.deconvolution import DeconvolutionStore, spot_states
from metaatlas.references import ReferenceRegistry
rec = ReferenceRegistry.of(catalog).get("atlas-snrna-states@1")
s = spot_states(DeconvolutionStore.of(catalog), ds, "rctd@atlas-snrna-states@1", rec)
# barcode, PT (the type's share), one column per state (its share of PT), pseudotime
```

Each spot's `pseudotime` is its states' shares times their mean pseudotime. It is left empty
where the type's share is below 5 %. Read states over neighbourhoods or regions: one spot holds
a few cells of the type (VV-UNS-08).

## 2. Write a deconvolution pipeline

```yaml
# rctd-visium.yaml
metaatlas_pipeline_version: 1
name: rctd-visium
version: 1
adapter: deconvolution
requires: {modality: [visium], qc: [passed]}
steps:
  - method: rctd                       # nnls, rctd, cell2location or enigma
    reference: atlas-snrna@1           # name@version: always pin the version
    result: rctd                       # optional: the stored name (default: the method)
    settings: {doublet_mode: full, max_cores: 8}
    command: [conda, run, --no-capture-output, -n, metaatlas-rctd,
              Rscript, "{scripts}/rctd.R", "{input}", "{output}", "{reference}"]
    timeout: 14400                     # seconds
```

The method, settings, reference and command are all in the pipeline's hash and in each
dataset's cache key, and so are the checksums of the Visium files. Changing any of them is a
new version of the pipeline, or a new cache key. A cached result never comes from another
reference, other settings or other data. To compare methods or references, register one
pipeline per combination. Give each a distinct `result`, or use a distinct reference, so
the stored names differ.

The commands and settings for each method:

**`nnls`** has no command and no settings.

**`rctd`**:

```yaml
command: [conda, run, --no-capture-output, -n, metaatlas-rctd, Rscript, "{scripts}/rctd.R", "{input}", "{output}", "{reference}"]
settings:
  doublet_mode: full         # full: any number of types per spot, the right mode for Visium
  max_cores: 4
  cell_min_instance: 25      # RCTD leaves out reference types with fewer cells
  umi_min: 100               # RCTD leaves out spots with fewer counts (reported as missing at storage)
```

**`cell2location`**:

```yaml
command: [conda, run, --no-capture-output, -n, metaatlas-cell2location, python, "{scripts}/run_cell2location.py", "{input}", "{output}", "{reference}"]
settings:
  n_cells_per_location: 8    # expected cells per spot: count nuclei in the H&E for your tissue
  detection_alpha: 20        # 20 when sensitivity varies within a batch; 200 when it hardly does
  reference_epochs: 250
  spatial_epochs: 30000
  batch_key: dataset         # the reference's batch column, or null
  use_gpu: auto
  signatures: null           # a folder with signatures.csv from an earlier run on the same reference: skips stage 1
  seed: 0
```

The cell2location wrapper writes **abundances** (estimated cells per spot): the posterior mean,
plus the 5 % quantile in `abundances_q05.csv`. metaatlas stores them as abundances and
normalises them per spot for proportions. In an integration, `weight: total` weights spots by
their estimated cells.

**`enigma`**:

```yaml
command: [conda, run, --no-capture-output, -n, metaatlas-enigma, Rscript, "{scripts}/enigma.R", "{input}", "{output}", "{reference}"]
settings:
  proportion_method: RLR     # RLR, CIBERSORT or NNLS (ENIGMA's options)
  batch_correct: true        # ENIGMA's reference-to-spot correction
  cse: false                 # true: also write cell-type-specific expression (cse/<type>.csv); slow
```

Every wrapper also takes `dry_run: true`. It reads and checks all of its inputs, then writes
equal proportions without running the method. This tests the wiring: the environment, R or
Python, and the file paths. A dry run is a setting, so its cache key differs from a real
run's.

## 3. Install the methods' environments

The environment files are in `metaatlas/pipelines/deconv_scripts/envs/` in the installed
package. Find the folder with:

```bash
python -c "from metaatlas.pipelines.deconvolve import SCRIPTS; print(SCRIPTS / 'envs')"
```

Install each environment once, on every machine that will run the step. On a cluster, install
into a shared location the compute nodes can see. Use `conda` or `mamba`; on a cluster this
may need `module load miniforge` or similar first.

**RCTD.** spacexr is installed from GitHub. Pin the commit, and record it with the pipeline,
such as in its `--note`:

```bash
conda env create -f $ENVS/rctd.yml
conda run -n metaatlas-rctd Rscript -e 'remotes::install_github("dmcable/spacexr@<commit>", build_vignettes=FALSE, upgrade="never")'
conda run -n metaatlas-rctd Rscript -e 'library(spacexr); cat(as.character(packageVersion("spacexr")), "\n")'
```

**cell2location.** The environment pins `cell2location==0.1.4`. For a GPU, install the PyTorch
build for your CUDA version first, following the PyTorch instructions, then cell2location:

```bash
conda env create -f $ENVS/cell2location.yml
conda run -n metaatlas-cell2location python -c "import cell2location, torch; print(cell2location.__version__, torch.cuda.is_available())"
```

**ENIGMA.** Installed from GitHub; pin the commit:

```bash
conda env create -f $ENVS/enigma.yml
conda run -n metaatlas-enigma Rscript -e 'remotes::install_github("WWXKenmo/ENIGMA@<commit>", upgrade="never")'
conda run -n metaatlas-enigma Rscript -e 'library(ENIGMA); cat(as.character(packageVersion("ENIGMA")), "\n")'
```

A method's environment needs only R or Python, the method, and the packages in its file;
it does not need metaatlas. metaatlas itself runs in its usual environment and calls the
method through `command`. Without conda, put any command that starts the right interpreter in
`command`, such as `[/opt/R/4.3/bin/Rscript, ...]` or an Apptainer
`[apptainer, exec, rctd.sif, Rscript, ...]`.

Record the versions you installed. The step keeps the method's standard output and error, and
the cache record keeps metaatlas's own versions. The method's version is only recorded if you
put it in the pipeline (`--note`) or in a container's tag.

## 4. Register, check and run

```bash
metaatlas pipeline register store rctd-visium.yaml --note "spacexr 2.2.1 (commit …), env metaatlas-rctd"
metaatlas pipeline check    store rctd-visium@1          # which datasets fit, and why the others do not
metaatlas pipeline try      store rctd-visium@1 V0001-S1-visium      # one dataset, here, now
metaatlas pipeline run      store rctd-visium@1 --executor local --workers 4
metaatlas pipeline run      store rctd-visium@1 --executor slurm --slurm-config cluster.yaml
metaatlas deconvolution list store                        # the stored results
```

- **Which datasets run.** A deconvolution pipeline runs on each dataset whose modality and QC
  fit, and that has a file with `format: visium`. `pipeline check` lists every other dataset
  with its reasons.
- **Storage.** When a dataset's step succeeds, its table is checked and stored, like an
  imported one. Checked means: barcodes of the dataset's spots, numbers ≥ 0, and rows summing
  to 1 for proportions. The stored result records the pipeline, its hash, the step's cache
  key, the method and its settings. A rerun is taken from the cache and stores nothing new.
- **Failures.** A method that fails, writes no table, or returns barcodes that are not spots
  under tissue fails that dataset, with the reason and the last lines of its standard error.
  Nothing is stored for it. Running the pipeline again retries the failed datasets; the ones
  that succeeded come from the cache.
- **SLURM.** Give the step's resources in `cluster.yaml` (see [pipelines.md](pipelines.md)):
  `cpus` for RCTD's `max_cores`, a GPU partition for cell2location. `setup:` lines run on the
  node before the worker, such as `module load miniforge`. The method's environment must be
  reachable from the nodes.

## 5. Check a new installation

On one small dataset:

1. **The wiring.** Run the pipeline with `dry_run: true` added to its settings, as version
   `@1`. The dataset should succeed with equal proportions.
2. **The method.** Run it for real, as version `@2`. Compare it with `nnls` on the same
   reference, as `nnls@<reference>`, on the spot map. The dominant types should broadly agree.
3. **The truth.** For a stronger check, run it on the synthetic tier S3b, whose spots have
   known compositions:

   ```bash
   metaatlas-vv generate truth --visium
   metaatlas import store truth/manifest && metaatlas objects ingest store
   ```

   Then build a reference from its scRNA-seq datasets, run the method, and compare with
   `truth/visium/<dataset>.spots.csv`. The columns `n:<type>` there are each spot's true cell
   counts. VV-VIZ-09 does this for `nnls`. Its mean total-variation distance per spot is
   about 0.2, against about 0.6 for equal proportions; a proper method should do at least as
   well.

## Your own method

Any program can be a deconvolution method. Give it in `command`, with a `method` from the list
above that is closest; the stored name comes from `result`. The placeholders are:
- `{input}`: a folder with the spots;
- `{output}`: an empty folder for the result;
- `{reference}`: the reference's folder (its files are listed above);
- `{scripts}`: the shipped wrappers' folder.

`{input}` holds:

| File | Contents |
|---|---|
| `spots/matrix.mtx.gz`, `spots/genes.tsv`, `spots/barcodes.tsv` | the counts of the spots under tissue (genes × spots), over the genes measured both in the spots and in the reference |
| `spots/positions.csv` | barcode, x_um, y_um: spot centres in µm, in the full-resolution image's frame |
| `spots.h5ad` | the same as AnnData (spots × genes, `obsm["spatial"]` in µm), when anndata is installed |
| `job.json` | method, settings, reference name and folder, the shared genes, the dataset |

The program writes one table to `{output}`:
- `proportions.csv`, whose rows sum to 1; or
- `abundances.csv`, with estimated cells.

Either has a barcode column, then one column per type. Type names that are hierarchy nodes
map onto them directly; for others, give a mapping (see [visium.md](visium.md)). The program
should exit with a non-zero status on failure. Its standard output and error are kept with the
step, in `store/cache/<key>/stdout.txt` and `stderr.txt`, and other files it writes in
`{output}` are kept too.

## Verification

**VV-VIZ-08** ("Deconvolution references are built as specified, and versioned") runs on tier
S3b's matched scRNA-seq datasets, read independently from their `.h5ad` files. It checks:
- types and cell counts;
- unresolved cells;
- the signatures (≤ 1e-5 relative);
- the cells files;
- coarsening by `min_cells` (Macrophage and T cell into Immune, which takes the unresolved
  cells) and by `min_donors` (up to the root);
- versions: a rebuild returns its version, and no version is rewritten;
- the refusal of a selection without single-cell data.

**VV-VIZ-09** ("Deconvolution runs as a pipeline step") runs `nnls` through the engine on every
Visium dataset of S3b. It checks:
- storage, with provenance;
- the cache;
- accuracy: mean total-variation distance per spot ≤ 0.35 in every dataset, and at most half
  that of equal proportions; section means within 0.15;
- the external-command contract, with a stand-in method that records its inputs and returns
  the truth: every spot under tissue, counts equal to the `.h5` matrix over the shared genes,
  positions within 0.01 µm, and the table stored as written;
- that failures store nothing: a non-zero exit, a stray barcode, a missing reference and a
  missing program;
- that abundance tables are stored as abundances.

**VV-VIZ-10** ("snRNA-seq and scRNA-seq references") writes S3b with `visium.NUCLEAR`. The
matched snRNA-seq sets hold, per type, a known share of the whole-cell RNA (PT 0.4, Podocyte
1.0). One reference is built from each set, and every Visium section is deconvolved against
both (`nnls`). Pooled over each section's spots, over 13 sections:

| Measure | Result |
|---|---|
| snRNA-seq: PT's mean error | +0.161 (expected from the shares +0.157); every type within 0.005 of the expected |
| scRNA-seq: largest mean error | 0.009 (3 SE up to 0.03) |
| Relative nuclear share recovered from the two | within 10% for every type (PT 0.57 against 0.54 planted) |
| Per spot, PT's mean error | scRNA-seq −0.02, snRNA-seq +0.07 |
