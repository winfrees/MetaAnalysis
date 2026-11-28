# Decisions

Decisions D1 to D7 from [PLAN.md §11](PLAN.md#11-decisions), accepted on 2026-11-28.
A decision is changed only by adding a new entry that replaces it, never by editing an
accepted one.

| ID | Decision | Outcome |
|---|---|---|
| D1 | GUI technology | Qt desktop app now, with a planned path to a web interface at every finished step |
| D2 | Metadata store | SQLite local, PostgreSQL server (proposed) |
| D3 | Ontologies | CL, UBERON and HGNC, plus reagent and stain resources (proposed, extended) |
| D4 | Composition models | All three built in: propeller-style, Dirichlet-multinomial, Bayesian |
| D5 | Package name | `metaatlas` (proposed) |
| D6 | Pipeline export from IBIF napari | Built in IBIF napari, writing a format MetaAnalysis owns (proposed) |
| D7 | Licence | GPL-2.0 (proposed) |

---

## D1: GUI technology

**Decision.** For now the GUI is a Qt desktop app that runs on its own or docks into
napari. Every GUI section has a clear path to a web interface once it is finished, so a
web front end can be built section by section rather than as a rewrite.

**How the web path is kept open:**

1. **No logic in widgets.** Each section is three layers: a Qt widget, a view-model with no
   Qt imports, and service calls. The view-model talks to the service layer only through
   an interface that has two implementations: in-process (desktop) and REST (FastAPI).
   Widgets never touch the database, the engine or files directly.
2. **REST endpoints with the section.** When a GUI section is finished, its endpoints are
   finished too, with an OpenAPI schema and contract tests. The desktop app can run
   against a local server (`metaatlas gui --server URL`), which proves that the section
   works through the same API a web page would use.
3. **Plots described as data.** Each plot is built from a JSON specification (data, encoding,
   selections and click-through targets) and drawn in Qt with matplotlib or pyqtgraph. A
   web front end can draw the same specification with Vega-Lite or Plotly.
4. **Long tasks as server jobs.** Runs, imports and exports are jobs with an ID that is
   watched by polling or events, never callbacks on the GUI thread. This works the same
   from a browser.
5. **Drill-down to images.** "Open in IBIF napari" stays desktop-only. The web path for it
   is to view OME-Zarr images and labels in the browser (for example with Vizarr or Viv),
   planned for M9.
6. **Web-readiness note per section.** Each finished section gets a short note in
   `docs/web/` listing its endpoints, plot specifications and anything that is
   desktop-only.

**Consequences.** M7 tasks include the view-model, the endpoints and the web-readiness note
for each section. VV-GUI-04 checks the web path (see [VV_PLAN.md](VV_PLAN.md)). M9 becomes
porting finished sections to the web rather than designing a web app from scratch.

## D2: Metadata store

**Decision (proposed).** SQLAlchemy 2 with Alembic migrations, running on SQLite for local,
single-user use and PostgreSQL for a shared server. The code is the same for both, and CI
tests both.

## D3: Ontologies and reagent resources

**Decision.** Use standard terms, with consortium-specific terms added as extensions. Stains
and markers also get the appropriate reagent resources and ontologies, so a channel records
what was actually applied to the tissue, not only the name of the target.

| What | Resource |
|---|---|
| Cell types | Cell Ontology (CL) |
| Anatomy and tissue regions | UBERON |
| Genes | HGNC symbols and IDs |
| Protein targets | UniProt; Protein Ontology (PR) for protein forms |
| Antibodies | Research Resource Identifiers (RRID) from the Antibody Registry, with clone, host species, isotype, vendor, catalogue number, lot and conjugate |
| Small-molecule stains and dyes (e.g. DAPI, Hoechst, phalloidin conjugates) | ChEBI |
| Protein stains such as lectins (e.g. WGA, LTL) | UniProt or Protein Ontology for the protein, and an RRID where the product has one |
| Fluorophores | FPbase for fluorescent proteins and dyes, ChEBI where it has an entry |
| Imaging methods | Biological Imaging Methods Ontology (FBbi) |
| Assays and instruments | Ontology for Biomedical Investigations (OBI), Experimental Factor Ontology (EFO) |
| Atlas reference panels | HuBMAP Organ Mapping Antibody Panels (OMAPs) and ASCT+B tables, for checking panels against community references |

**Consequences.** The data model gains a **Reagent** entity, and each dataset channel links
to the reagent applied, its fluorophore and its target (§4 of the plan). Ontology snapshots
are pinned and stored offline so validation is reproducible. VV-CAT-07 covers reagent IDs.

## D4: Composition models

**Decision.** All three composition models are built in and available for every
composition outcome:

| Model | Output | Notes |
|---|---|---|
| **propeller-style**: logit or arcsine-square-root transformed proportions with a linear model | Estimate, 95% CI, p and q values | The default when an experiment does not name a model |
| **Dirichlet-multinomial regression** | Estimate, 95% CI, p and q values | Models the counts directly and their overdispersion |
| **Bayesian compositional model** (scCODA-style, with a reference cell type) | Posterior mean, 95% credible interval, inclusion probability, and a Bayesian FDR | Optional extra `metaatlas[bayes]` (NumPyro or PyMC), as it is slower and needs a sampler |

An experiment can run one model or all three. When it runs more than one, the report adds a
**model agreement** view: the estimates side by side for each cell type and contrast, with
any cell type where the models disagree on direction or significance flagged.

**Consequences.** Every model meets the VV-STAT calibration requirements. The Bayesian model
is judged on credible-interval coverage and Bayesian FDR instead of p-value type I error,
with fewer simulation reps because it is slower. VV-STAT-09 checks the agreement view.

## D5: Package name

**Decision (proposed).** The package is `metaatlas`, with the commands `metaatlas` and
`metaatlas-vv`.

## D6: Pipeline export from IBIF napari

**Decision (proposed).** The export is built in IBIF napari (upstream change U1). It writes a
`PipelineSpec` in the format MetaAnalysis owns and versions (`metaatlas_pipeline_version`).
vtea-core protocols are still accepted as they are, through the vtea-core adapter.

## D7: Licence

**Decision (proposed).** GPL-2.0, to match vtea-python, which the tool imports. A `LICENSE`
file is added with the M0 scaffold.
