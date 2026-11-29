# Web readiness: results

Forest, composition, volcano and donor plots of an experiment run, with drill-down to donors and datasets.

**View-model:** `metaatlas.gui.viewmodels.ResultsVM` (no Qt).

## Endpoints

| Method | Path | What |
|---|---|---|
| GET | `/experiments` | Experiment runs (newest last): name, run id, release, units, statistics summary. |
| GET | `/experiments/{name}/runs/{run}` | A run's tables: design, composition, features, spatial, statistics, agreement, influence. |
| GET | `/experiments/{name}/diff` | What changed between two runs of an experiment: units, proportions, feature means. |

## Plot specifications

`plotspec.forest`, `plotspec.composition_bars`, `plotspec.volcano`, `plotspec.strip`

## Desktop-only

None. Drill-down uses each spec's `usermeta.select` (in Vega-Lite: a point selection on that field).
