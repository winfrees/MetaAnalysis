# Web readiness: analyses

Unsupervised analysis runs (E4.12):
- a run's embedding, coloured by cluster, label, donor, cohort, dataset, a batch key, a gene, a
  state or a trajectory's pseudotime;
- its clusters, with stability per resolution, markers, and the clusters flagged as one donor's
  or dataset's;
- its trajectories, with each donor's mean pseudotime by cohort, and a gene along pseudotime per
  cohort with one point per donor and bin.

**View-model:** `metaatlas.gui.viewmodels.AnalysesVM` (no Qt).

## Endpoints

| Method | Path | What |
|---|---|---|
| GET | `/analyses` | Analysis runs (optionally of one analysis): analysis, version, run id, release, cells, finished. |
| GET | `/analyses/{name}/runs/{run}` | A run's record and quality (stability, iLISI, label conservation, flags), cluster sizes and flags, top markers per cluster, state sizes, trajectories, the colour options, and the stability and marker plot specifications. |
| GET | `/analyses/{name}/runs/{run}/embedding` | The cells in the first two integrated (or PCA) dimensions, coloured by `color`. Above `max_points` cells it is binned. |
| GET | `/analyses/{name}/runs/{run}/trajectories/{trajectory}` | Per donor: mean pseudotime and cells, by cohort. Per lineage: cells. With `gene`: per donor and pseudotime bin, and per cohort (the mean over its donors), log1p CP10k. |

## Plot specifications

- `plotspec.embedding`: points or bins (as the datasets' embeddings, E2.1).
- `plotspec.stability`: ARI per resolution, a line and points per kind (across seeds, or with
  donors left out). It selects `resolution`, which recolours the embedding by that clustering.
- `plotspec.markers`: rects at cluster × gene, coloured by log2 fold. It selects `cluster`.
- `plotspec.progression`: one point per donor (mean pseudotime) by cohort. It selects `donor`.
- `plotspec.along_pseudotime`: points per donor and bin, plus one line per cohort (a layer with
  its own data). It selects `donor`.

## Desktop-only

none
