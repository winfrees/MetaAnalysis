# Comparison experiments

Milestone M4 runs a dataset-level pipeline (or uses ingested object tables) on the datasets of
chosen cohorts, and summarises the objects per donor (or specimen, region or dataset). The
results are ready for the statistics of M5: composition and feature tables, the design (group,
covariates, batch per unit) and a check for batch confounding.

```bash
metaatlas release freeze store kidney-atlas atlas-2026.11      # an experiment refers to a release
metaatlas experiment plan store aki-vs-ref.yaml                 # selection, groups, confounding, cost
metaatlas experiment run store aki-vs-ref.yaml --executor local --workers 8 --retries 2
metaatlas experiment status store
metaatlas experiment diff store aki-vs-ref RUN_A RUN_B
```

## An experiment

```yaml
metaatlas_experiment_version: 1
name: aki-vs-ref
release: atlas-2026.11                  # a frozen release: the experiment reads the catalogue as it was
source: {pipeline: nuclei-cells@1}      # or {objects: ingested}: the tables from `objects ingest`
select:
  cohorts: [REF, AKI, CKD]              # the groups; a selected donor must be in exactly one
  modality: [3d-cytometry, multiplex-if]
  region: [UBERON:0001225]              # this region or anything within it (is_a or part_of)
  qc: [passed]
  where: "donor.sex == 'female'"        # any catalogue condition (docs/catalog.md)
design:
  unit: donor                           # donor (default), specimen, region or dataset
  outcomes:
    - composition: {types: [Macrophage, T cell]}             # proportions among these types
    - feature: {name: "cells: CD68 mean", by: cell_type}      # per type; by: null for all cells
    - expression: {genes: [HAVCR1, LRP2], types: [PT]}       # counts (Xenium, snRNA-seq): pseudobulk
    - niche: {definition: kidney-niches@2}                   # niche proportions (docs/integration.md)
    - expression: {genes: [HAVCR1], by: niche,                                  # niche pseudobulk (E3.7)
                   niches: {integration: kidney-visium}}                         # an integration run's niches
    - feature: {name: "cells: CD68 mean", by: niche, niches: {integration: kidney-imaging}}  # niche profiles
    - spatial: {from: Macrophage, to: PT-injured, radius_um: 30}                 # cells: enrichment z
    - spatial: {from: Podocyte, to: Endothelial, radius_um: 150,                 # Visium spots: enrichment
                source: spots, result: rctd@atlas-snrna@1}                       # of deconvolved types
    - autocorrelation: {genes: [HAVCR1, LRP2], radius_um: 150}                   # Visium: Moran's I per gene
  contrasts: [[AKI, REF], [CKD, REF]]
  covariates: [sex, age_band]           # donor columns (cov.* too)
  batch: [site]                         # donor or dataset columns (batch.* too)
  confounding_limit: 0.5                # Cramér's V at which a batch variable is flagged
sweep:                                  # optional: pipeline variants (a pipeline source only)
  "steps[1].distance": [2.0, 3.0]
  "steps[0].settings.min_size": [15, 25]
seed: 20261114
executor: {kind: local, workers: 8}     # default; the command line overrides it
```

The experiment's hash covers everything except its name, description and executor.

## The plan

`experiment plan` lists every dataset of the release, each with why it is or isn't used (`--csv`
writes this table). A dataset is left out if:
- it doesn't match the selection;
- its donor is in none of the groups, or in more than one;
- it doesn't fit the pipeline's input contract;
- for an ingested-objects experiment, it has no object table, or its table was read from files
  that differ from the release.

The plan also gives:
- **the design:** one row per unit, with its group, covariates and batch (a unit's value is the
  most common value among its datasets);
- **confounding:** Cramér's V between the groups and each batch variable;
- **warnings:** a batch variable with V at or above `confounding_limit`, and any group with fewer
  than 3 units;
- **for a pipeline source:** each variant's engine plan, and the estimated run time. The estimate
  comes from how long the same steps took before, and counts each step the variants share once.

## Sweeps

A sweep gives one pipeline variant per combination of its values, set at the given paths
(`steps[1].distance`, `steps[0].settings.min_size`, `requires.voxel_size_um.z`). Each variant is
the registered pipeline with those values. It is named `<pipeline>--<experiment>-v<N>` and has its
own hash and results. Steps the variants share have the same cache key, so they are computed once:
sweeping the expansion distance does not segment again (VV-EXP-02).

## Results

`<store>/experiments/<name>/<run id>/`:

| File | Contents |
|---|---|
| `experiment.yaml`, `run.json` | the spec; provenance: release and catalogue hash, the atlas data releases of the datasets used (`data_releases`, from their `source_release`), pipeline hashes, engine runs, warnings, seed, versions |
| `datasets.csv`, `design.csv`, `confounding.csv` | the selection, one row per unit, Cramér's V per batch variable |
| `<variant>/composition.csv` | per unit and type: `count`, `total` (over the compared types) and `proportion`; types a unit has no cells of are included with count 0 |
| `<variant>/features.csv` | per unit (and type): `n_cells`, `mean`, `median`, `sd` (over all the unit's cells), `n_datasets` |
| `<variant>/dataset_composition.csv`, `dataset_features.csv` | the same per dataset, for models with datasets nested in donors (M5) |
| `<variant>/failed.csv` | datasets whose pipeline run failed (left out of the summaries) |
| `<variant>/pseudobulk.csv` | expression outcomes: per unit, cell type and gene (all genes), `counts`, `n_cells`, `library_size` and `datasets`; missing where the unit's datasets do not measure the gene |
| `<variant>/expression_coverage.csv` | expression outcomes: for each requested gene, every dataset and whether it measures it |

**Expression outcomes** read counts from the expression store, so they need datasets
ingested with counts (Xenium bundles, or AnnData with counts) and `source: {objects:
ingested}`. A unit with several datasets has a gene only if all of them measure it. Options:
- `genes`: the genes reported (default all; every gene is fitted);
- `by` (default `cell_type`) and `types`;
- `min_cells` (default 10): units with fewer cells of a type are left out;
- `min_count` (default 10): a gene needs this many counts in as many units as the smaller group;
- `normalize`: `TMM` (default) or `none`.

The model is described in [statistics.md](statistics.md).

A unit's gene is missing only when one of its datasets *with cells of that type* does not
measure it. A type, or a niche, that is absent from one of a donor's sections leaves no gap.

**Niche outcomes from an integration** (E3.7): with `by: niche`, an expression outcome sums
counts per unit × niche (**niche pseudobulk**), and a feature outcome gives a column's mean
per unit × niche (**niche protein profiles**). Both are fitted as usual. The niches come
from an integration run's `niche_windows.csv`:
- `niches: {integration, run, modality}`;
- `run`: by default, the integration's latest run with niches;
- `modality`: by default, each dataset's own, not `:corrected`;
- `interior: true`: use only windows whose neighbours all have the same niche (default `false`).

**Spots at a border.** A Visium spot is 55 µm wide, so one at a niche's edge also holds cells of
the niche next to it. A gene that is up in one niche is then truly, but weakly, up in the spots of
its neighbours. In the synthetic atlas, a gene planted at ×3 in the injury niche reads ×1.2 in the
healthy cortex around it. Before you conclude that a gene changes in a neighbouring niche, repeat
the outcome with `interior: true`. It costs spots, most of all in small niches.

How objects get their niche:
- **Visium spots:** a spot takes its own niche (by barcode).
- **Cells of an imaging section:** a cell takes the niche of the nearest window centre, within
  1.5 × the windows' spacing.

Objects without a niche are left out. For an expression outcome, `min_cells` counts spots.
`run.json` records the integration run each outcome used (`niche_runs`).

`outcome` numbers the outcomes in the order they are listed. Objects with no cell type are left
out of compositions unless `unassigned: keep`.

`experiment diff` compares two runs of the same experiment: units added or removed, and every
proportion and feature mean that changed.

## Running

The executors are those of `docs/pipelines.md` (`serial`, `local`, `slurm`). M4 adds three
options to the engine:
- **Retries:** `--retries N` runs failed datasets again, waiting 5 s, then 10 s, ….
- **Priority:** `Engine.run(priority={dataset: n})` runs higher numbers first.
- **Cancellation:** `metaatlas pipeline cancel STORE RUN_ID` stops a run before each dataset's
  next step, and cancels the SLURM job.

## Python

```python
from metaatlas.catalog import Catalog
from metaatlas.experiments import Experiments, load

with Catalog.open("store") as cat:
    ex = Experiments(cat)
    plan = ex.plan(load("aki-vs-ref.yaml"))
    print(plan.summary())
    run = ex.run(plan, executor="local", workers=8)
```
