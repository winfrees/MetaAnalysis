# Web readiness: pipelines

The pipeline registry: versions, specs and contracts, diffs; import.

**View-model:** `metaatlas.gui.viewmodels.PipelinesVM` (no Qt).

## Endpoints

| Method | Path | What |
|---|---|---|
| GET | `/pipelines` | Registered pipelines and versions. |
| POST | `/pipelines` | Register a pipeline version (body: {spec, note}); the same spec again is not a new version. |
| GET | `/pipelines/{ref}` | One pipeline version: its spec, hash and input contract. |
| GET | `/pipelines/diff` | What differs between two pipeline versions (path, value in a, value in b). |

## Plot specifications

none

## Desktop-only

Import reads a local file and sends the spec to `POST /pipelines`; in a browser, an upload field reads the file the same way. "Try on…" uses `metaatlas pipeline try` (CLI) for now.
