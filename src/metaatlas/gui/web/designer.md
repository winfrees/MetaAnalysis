# Web readiness: designer

The experiment designer: the form edits an experiment spec (`DesignerVM.spec`), Plan and Run.

**View-model:** `metaatlas.gui.viewmodels.DesignerVM` (no Qt).

## Endpoints

| Method | Path | What |
|---|---|---|
| POST | `/experiments/plan` | Plan an experiment (body: the spec): datasets used or not and why, design, confounding, warnings, cost. |
| POST | `/jobs/experiment` | Run an experiment in the background (body: the spec, optional "_executor"); returns a job id. |

## Plot specifications

none

## Desktop-only

Save / Open YAML use local files (in a browser: download and upload).
