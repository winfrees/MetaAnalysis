# Web readiness: runs

Pipeline runs and background jobs, per-dataset progress, cancel.

**View-model:** `metaatlas.gui.viewmodels.RunsVM` (no Qt).

## Endpoints

| Method | Path | What |
|---|---|---|
| GET | `/runs` | Pipeline runs (CLI or GUI): id, pipeline, executor, counts of ok / failed / pending. |
| GET | `/runs/{run_id}` | One pipeline run: per dataset its state, steps (cached or run), error and log. |
| POST | `/runs/{run_id}/cancel` | Ask a running pipeline run to stop before each dataset's next step. |
| GET | `/jobs` | Background jobs of this service: id, kind, name, state, times. |
| GET | `/jobs/{job_id}` | A background job: its state (running, done, failed), error and result. |

## Plot specifications

none

## Desktop-only

The desktop polls every 2 s; a web client polls the same endpoints (server-sent events can come with server mode, M8).
