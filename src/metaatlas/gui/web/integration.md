# Web readiness: integration

The hierarchy and mapping editor with Cell Ontology lookup; the donor × modality table; concordance plots.

**View-model:** `metaatlas.gui.viewmodels.IntegrationVM` (no Qt).

## Endpoints

| Method | Path | What |
|---|---|---|
| POST | `/jobs/integration` | Run an integration in the background (body: the spec); returns a job id. |
| POST | `/integrations/check` | Check a hierarchy and its mappings (body: {nodes, mappings}): the tree, and problems. |
| GET | `/integrations/labels` | Every (cell type source, label) in the ingested object tables, with object counts (to map). |
| GET | `/ontology/cl` | Cell Ontology terms whose id or label contains the text (for the mapping editor). |
| GET | `/integrations` | Integration runs: name, run id, donors, modalities present. |
| GET | `/integrations/{name}/runs/{run}` | An integration run's tables: donor table, missingness, labels, proportions, concordance. |

## Plot specifications

`plotspec.concordance`, `plotspec.bland_altman`, `plotspec.forest`

## Desktop-only

Open / Save hierarchy use local YAML files (in a browser: upload and download).
