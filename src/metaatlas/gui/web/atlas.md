# Web readiness: atlas

The atlas browser and coverage grid.

**View-model:** `metaatlas.gui.viewmodels.AtlasVM` (no Qt).

## Endpoints

| Method | Path | What |
|---|---|---|
| GET | `/tree` | Atlas, cohorts, donors, specimens, regions and datasets, for the atlas browser. |
| GET | `/coverage` | Donor × modality: datasets, how many passed QC, and the state (present, qc-failed, missing). |

## Plot specifications

`plotspec.coverage_grid`

## Desktop-only

None: the tree is built by `AtlasVM.nodes()` from `/tree`; a web tree view renders the same nodes.
