# MetaAnalysis: a multimodal tissue atlas workbench

**Status: milestones M1 (catalogue) to M6 (multimodal integration) built; M7 (GUI) built, waiting for its usability study; extensions E1 to E4 (Xenium, Visium and single-cell views, tissue niches, unsupervised analysis) and cell typing built on synthetic data. Real data is the next step.** See [Status](#status).

MetaAnalysis is a desktop and server tool for meta-analysis across many tissue datasets,
in the style of a multimodal tissue atlas. Its levels are:

```
Atlas ─┬─ Cohort ─── Donor ─── Specimen ─── Tissue region ─── Dataset ─── Objects (cells, structures)
       │  (disease,   (participant,  (biopsy,     (compartment,    (one acquisition    (one row per object:
       │   control,    clinical       block,       e.g. cortex,     in one modality:     features, class,
       │   site)       covariates)    section)     glomerulus)      3D cytometry,        position)
       │                                                            multiplex IF,
       │                                                            spatial / sn RNA-seq,
       │                                                            proteomics …)
       └─ Experiments: one dataset-level pipeline × selected cohorts → donor-level comparisons
```

The tool works at two levels:

- **High level.** Browse and query the atlas by cohort, donor, tissue and modality.
  Combine modalities per donor and per cell type, and compare cohorts.
- **Dataset level.** Open any dataset in [IBIF napari](https://github.com/CU-IBIF/Napari_Cellpose)
  (segmentation, secondary objects, measurements, cytometry, classification), which is
  built on [vtea-core](https://github.com/winfrees/vtea-python).

The main function is the **comparison experiment**. You take a dataset-level pipeline
defined once in IBIF napari or vtea-core, apply it to every dataset in a set of cohorts,
collect the results by donor, and compare the cohorts with statistics that treat the
donor, not the cell, as the unit of replication.

## Status

| Milestone | State |
|---|---|
| M0 Foundations | Built: package, CI (Linux / macOS / Windows, Python 3.10–3.12, PostgreSQL), V&V harness, decision records. Open: data inventory and pilot cohorts (M0.3), data governance (M0.5), upstream agreement (M0.6) |
| M1 Catalogue | Built: entities, manifest import and validation, versions, queries and cohorts, releases, file checksums, ontology and reagent checks, identifier checks, CLI |
| M2 Dataset adapters | Built: readers for IBIF napari tables and workspaces, vtea-core exports, AnnData, SpatialData and any table with a column map; one object table format in µm with features named by marker; Parquet object store with DuckDB queries across datasets. V&V gate M2 passes on SQLite and PostgreSQL (15 of 15 requirements) |
| M3 Pipelines | Built: pipeline specs and registry, input contract, IBIF napari / vtea-core / external-command adapters, a step-level content-addressed cache, serial / local / SLURM executors, provenance records and reproduction. V&V gate M3 passes on SQLite and PostgreSQL (24 of 24 requirements) |
| M4 Experiments | Built: experiment specs on frozen releases, selection by cohort / modality / region / QC / condition, groups and design tables, batch-confounding check, sweeps, donor- / specimen- / region- / dataset-level composition and feature summaries (DuckDB), run records and diffs; retries, priority, cancellation and cost estimates in the engine. V&V gate M4 passes on SQLite and PostgreSQL (30 of 30 requirements) |
| M5 Statistics | Built: propeller-style, Dirichlet-multinomial and Bayesian (scCODA-style) composition models with an agreement view; mixed and donor-mean feature models; spatial neighbourhood enrichment; multiple testing; power by simulation; per-run statistics report. Checked against R (limma, lme4, dirmult) and calibrated by simulation. V&V gate M5 (41 requirements) |
| M6 Integration | Built: atlas cell type hierarchy with CL terms and label mappings per source (1:1, subtypes, coarsening, unmapped with reasons); donor × modality table with explicit missingness; Lin's CCC and Bland–Altman concordance with hierarchical bias tests; integration plug-ins (built-in PCA); tier S3 of the synthetic atlas (snRNA-seq with planted dissociation bias). V&V gate M6 (45 requirements) |
| M7 GUI | Built: the desktop application (`metaatlas gui`) with nine sections (atlas, cohorts, datasets, pipelines, experiment designer, runs, results, integration, export), drill-down from plots to donors and datasets, Open in IBIF napari; the REST server (`metaatlas serve`) with the same service, contract-tested; plots as Vega-Lite specifications; user guide with generated screenshots. VV-GUI-01 to 04 pass; the usability study (VV-UX-01) is to come |
| E1 Xenium | Built: bundle reader, expression store, QC, pseudobulk models matched to limma and edgeR, Xenium in integration, RNA against protein per donor, GUI views. Open: post-Xenium registration, a check of the formats on real bundles ([docs/xenium.md](docs/xenium.md)) |
| E2 Single-cell and Visium views | Built: embeddings, dot plots, donor-aware violins, Visium spot maps and tiles, deconvolution import and method pipelines. The method wrappers have not yet run against every installed method ([docs/visium.md](docs/visium.md), [docs/deconvolution.md](docs/deconvolution.md)) |
| E3 Niches | Built: niches from imaging, Xenium and Visium windows, their abundance and expression between cohorts, adjacent sections compared spot by spot ([docs/integration.md](docs/integration.md)) |
| E4 Unsupervised analysis | Built: integration, clustering, trajectories, spatial domains, label transfer, progression across technologies. One known failure, on Visium ([docs/unsupervised.md](docs/unsupervised.md)) |
| Cell typing | Built: types cells that arrive without labels, through [celltype-runner](https://github.com/winfrees/celltype-runner) (CELESTA, TACIT, SingleR, RCTD, or learned from labelled cells). No automated V&V requirement yet, and no method is accurate enough to use unchecked ([docs/cell-typing.md](docs/cell-typing.md)) |
| M8 | Not started |

**Validation.** Every one of the 100 automated checks is in the strict gate, so a green run means
that they all passed, apart from the criteria listed openly as
[known failures](docs/vv/requirements.md#known-failures) (2 at present). The checks use synthetic
data: they do not show how the tool performs on real tissue.

## Quick start

```bash
pip install -e ".[dev,postgres]"
metaatlas-vv generate demo                       # a synthetic atlas to try things on
metaatlas init store && cp demo/rrid_cache.tsv store/
metaatlas import store demo/manifest
metaatlas coverage store
metaatlas datasets store "donor.diagnosis == 'AKI' and qc == 'passed'"
metaatlas release freeze store synthetic-kidney demo-1
metaatlas objects ingest store                   # object tables (the demo atlas has none yet: see docs/objects.md)
metaatlas-vv all vv --strict                     # the V&V suite; open vv/results/report.html
```

The catalogue and manifest format are described in [docs/catalog.md](docs/catalog.md), and the
V&V suite in [docs/vv/README.md](docs/vv/README.md). The [user manual](docs/manual/README.md) walks
through the workflows.

## Documents

| Document | What it covers |
|---|---|
| [docs/manual/README.md](docs/manual/README.md) | **The user manual:** concepts, installing, and nine worked workflows on the demo atlas, with screenshots. Start here |
| [docs/real-data.md](docs/real-data.md) | The real data and people the plan waits on, what each unblocks, and the minimum needed |
| [docs/PLAN.md](docs/PLAN.md) | Goals, architecture, data model, pipeline and experiment engine, GUI, milestones and tasks, risks, decisions |
| [docs/VV_PLAN.md](docs/VV_PLAN.md) | Verification and validation program: requirements with acceptance criteria, the synthetic atlas with planted effects, statistical calibration, test levels, traceability and release gates |
| [docs/DECISIONS.md](docs/DECISIONS.md) | The accepted design decisions and their consequences |
| [docs/catalog.md](docs/catalog.md) | The catalogue: manifest format, checks, queries, versions and releases |
| [docs/objects.md](docs/objects.md) | Object tables: the readers, the table format, units and markers, the object store |
| [docs/xenium.md](docs/xenium.md) | Xenium datasets (E1): gene panels, the bundle reader, the expression store, QC |
| [docs/pipelines.md](docs/pipelines.md) | Pipelines: specs, steps, the input contract, caching, executors (local, SLURM), provenance |
| [docs/cell-typing.md](docs/cell-typing.md) | Cell typing: marker tables and references, CELESTA, TACIT, SingleR and RCTD as pipeline steps |
| [docs/experiments.md](docs/experiments.md) | Comparison experiments: selection, groups, design, confounding, sweeps, unit-level summaries |
| [docs/statistics.md](docs/statistics.md) | Statistics: the composition, feature and spatial models, agreement, multiple testing, power, the report |
| [docs/vv/README.md](docs/vv/README.md), [docs/vv/requirements.md](docs/vv/requirements.md) | Running the V&V suite; the requirements, generated from the code |
| [docs/UPSTREAM.md](docs/UPSTREAM.md) | What IBIF napari and vtea-core need to provide, and in which milestone |
