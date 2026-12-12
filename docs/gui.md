# The GUI and its web path

Milestone M7 adds the desktop application (`metaatlas gui`) and the REST server it can also
work against (`metaatlas serve`). The user guide is
[`src/metaatlas/gui/manual/README.md`](../src/metaatlas/gui/manual/README.md); it is also inside
the application under **?**. This page describes how the GUI is built so that a web
application can reuse it (decision D1).

```bash
pip install -e ".[gui,server]"
metaatlas-vv demo demo                    # a demo store with results
metaatlas gui demo/store                  # in-process
metaatlas serve demo/store --port 8765    # or as a server …
metaatlas gui --server http://127.0.0.1:8765   # … and the desktop against it
```

## Layers

| Layer | Module | Qt? |
|---|---|---|
| Service: everything the GUI asks of the atlas, as JSON | `metaatlas.service` (`LocalService`) | no |
| The same over HTTP | `metaatlas.server` (FastAPI), `metaatlas.service.rest` (`RestService`) | no |
| View-models: each section's state, actions and plots | `metaatlas.gui.viewmodels` | no |
| Plot specifications (a Vega-Lite subset) and their matplotlib renderer | `metaatlas.gui.plotspec`, `metaatlas.gui.mplrender` | no |
| Qt views: panel, sections, widgets, icons, the napari bridge | `metaatlas.gui.panel`, `.sections`, `.widgets`, `.icons`, `.napari_bridge` | yes |

**The service.**
- **Endpoints:** each service method is declared once with `@endpoint(method, path, section)`.
- **One declaration, three uses:** the FastAPI routes and the `RestService` client methods are
  generated from those declarations, and `service/contract.py` holds the contract cases for
  each endpoint. So the in-process and HTTP paths cannot drift apart.
- **Long tasks:** running an experiment or an integration is a *job*. `start_*` returns a job
  id, and `job(id)` reports its state and result.

**The view-models.**
- **No widgets:** a view-model holds the section's state, calls the service and builds plot
  specifications. It knows nothing of widgets.
- **Changes:** views subscribe to its changes.
- **Reuse:** a web front end reuses the view-models' logic (or ports it directly, since they
  only shape JSON).

**The plot specifications.**
- **The format:** every plot is a JSON specification, a subset of Vega-Lite v5 that
  `plotspec.validate` checks.
- **Who draws them:** the desktop draws them with matplotlib; the web application will hand
  them to Vega-Lite.
- **Clicks:** `usermeta.select` names the field a click selects (a donor, a cell type). This is
  how drill-down works on both.

## Sections

| Section | View-model | Shows |
|---|---|---|
| Atlas | `AtlasVM` | tree with counts and filters; coverage grid |
| Cohorts | `CohortsVM` | cohorts; draft by query or list; covariate balance |
| Datasets | `DatasetsVM` | metadata, channels, files, objects, results; for Xenium, QC and a spatial view coloured by cell type or gene (E1.8); for Visium, the spot map at true size over the H&E (E2.4); for single-cell data, the embedding (binned above 50,000 cells, click a bin for its cells) and QC histograms (E2.1, E2.3); Open in IBIF napari |
| Genes | `GenesVM` | genes across datasets (E2.2): dot plot, heat map (per type, or per donor within a type), violin per type and cohort with one point per donor and its pseudobulk test; labels or atlas types through an integration run |
| Analyses | `AnalysesVM` | unsupervised analysis runs (E4.12): the embedding coloured by cluster, donor, batch, gene, state or pseudotime; cluster stability (a resolution recolours the embedding), markers and flagged clusters; lineages with each donor's mean pseudotime by cohort and a gene along pseudotime per cohort with one point per donor and bin |
| Pipelines | `PipelinesVM` | registry, spec and contract, version diff, import (spec or `.vtea.json`) |
| Experiment designer | `DesignerVM` | step-by-step spec, check, plan, YAML, run |
| Runs | `RunsVM` | jobs, pipeline runs, per-dataset progress, cancel |
| Results | `ResultsVM` | forest, composition, volcano, donor plots, tests; drill-down |
| Integration | `IntegrationVM` | hierarchy and mapping editor with CL lookup; donor table; concordance; Neighbourhoods (E3.8): niche composition, niche proportions per donor and modality (with and without the spot correction), niche maps over the H&E or the windows, niche concordance, bias factors |
| Export | `ExportVM` | figures (SVG / PNG / PDF), specifications, report, tables, RO-Crate |

Each section's web-readiness note, with its endpoints, plot specifications and anything
desktop-only, is in [`src/metaatlas/gui/web/`](../src/metaatlas/gui/web/README.md).

## Verification (VV-GUI-*)

| Requirement | Check |
|---|---|
| VV-GUI-01 | Each section's displayed data after an action equals the direct service call (15 actions over 8 sections) |
| VV-GUI-02 | Every bar of the composition plot opens exactly that donor's datasets; a dataset opens in Datasets; Open in IBIF napari shows the objects with their cell types at the dataset's voxel size; the coverage grid filters the tree |
| VV-GUI-03 | Journeys J1 to J7 scripted through the widgets |
| VV-GUI-04 | No Qt in view-models, specifications or service; every endpoint in OpenAPI with contract cases equal in-process and over REST; a real local server; every drawn plot a valid specification; every section's note |
| VV-UX-01 | A usability study with people: planned (M7's exit criterion) |

The checks run the real widgets offscreen (`QT_QPA_PLATFORM=offscreen`) on the demo store. On
Linux, Qt's offscreen platform needs `libegl1 libgl1 libxkbcommon0 libfontconfig1`.

The screenshots in the user guide are generated by `scripts/make_manual_screenshots.py`, and
CI checks that every one can still be made.

## What is not done yet

- **The usability study (VV-UX-01):** M7's exit criterion is test users completing J1 to J7
  without help, and that needs people.
- **Pipeline "Try on…":** this is `metaatlas pipeline try` on the command line for now.
- **Run diff:** it is available through the service (`/experiments/{name}/diff`); the results
  view does not show it yet.
- **Server mode:** accounts, roles and an audit log come with M8.
