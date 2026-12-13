# Web readiness: integration

The hierarchy and mapping editor with Cell Ontology lookup; the donor × modality table; concordance plots; the Neighbourhoods tab (composition, abundance, niche map, niche concordance, bias factors).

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
| GET | `/integrations/{name}/runs/{run}/niches` | A run's neighbourhoods (E3.8): niche × type composition, niche abundance per donor (`modality`, incl. `visium:corrected`), niche concordance, spot bias factors, datasets with windows; with `dataset` (and `res` for Visium) the niche map: spots over the H&E, or window centres. Includes `specs` and `map_spec`. |

## Plot specifications

`plotspec.concordance`, `plotspec.bland_altman`, `plotspec.forest`, `plotspec.niche_composition` (select `niche`), `plotspec.niche_abundance` (select `donor`: opens that donor's section map), `plotspec.spot_map` / `plotspec.spatial` (niche maps)

## Desktop-only

Open / Save hierarchy use local YAML files (in a browser: upload and download).
