# Decisions

Decisions D1 to D7 from [PLAN.md §11](PLAN.md#11-decisions), accepted on 2026-11-28. D8 and D9
were made while building M1, D10 while building M2, D11 while building M3, D12 while building M4, D13 while building M5.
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
| D8 | How entities are stored | Versioned, append-only records with validated JSON data |
| D9 | Which ontologies are bundled | CL, UBERON and HGNC snapshots; other identifiers format-checked unless a snapshot is loaded |
| D10 | The object table format | Fixed core columns in µm, then features named `<objects>: <marker> <stat>`, with a data dictionary; one Parquet file per dataset |
| D11 | How pipelines run | IBIF napari's own functions, headless; a cache entry per step; one worker for every executor; SLURM through a shared file system |
| D12 | How experiments group and summarise | A frozen release; groups are the selected cohorts, one per donor; summaries per unit with the cell as the weight, plus per-dataset tables |
| D13 | How the composition models are fitted | propeller with non-robust limma moderation; DM effects as expected-proportion ratios; the Bayesian spike-and-slab relaxed to sigmoid(10 r) |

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

## D8: How entities are stored

**Decision.** Every entity is a row in one `records` table: atlas, kind, key, version, its
data as JSON (validated by the pydantic models in `catalog/models.py`), the SHA-256 of the
canonical JSON, and an `is_current` flag. Records are append-only: a change adds a version,
and old versions are never edited or deleted (enforced by database triggers on SQLite and
PostgreSQL, and in the code). Releases list record versions.

**Why.** Versioning, idempotent import and immutable releases fall out of one rule, and
free-form covariates and batch keys need no schema change. At atlas scale (thousands of
datasets) the catalogue tables are small, so they are queried as data frames. Object tables
(10⁸ rows) are separate Parquet files (M2), not catalogue records.

**Consequences.** A field used in heavy queries may later get its own indexed column; that
is a migration, not a redesign. A file that moves gets a new version, since its location is
part of its record.

## D9: Which ontologies are bundled

**Decision.** CL, UBERON and HGNC are bundled as pinned, gzipped TSV snapshots (about 850 KB
in total), built by `scripts/build_ontology_snapshots.py` from the projects' release files.
Each release of the catalogue records the snapshot versions it was validated against. ChEBI,
FBbi, OBI, EFO, PR, UniProt and FPbase identifiers are format-checked and reported as
*unverified* unless a snapshot is loaded (`Ontologies.load`). Antibody RRIDs are checked
against a resolved-RRID cache in the store folder.

**Why.** CL, UBERON and HGNC are what the catalogue needs most often (cell types, regions,
marker targets) and are small. ChEBI and UniProt are hundreds of MB, and RRIDs need an online
service with a key, so they are loaded or resolved where needed rather than shipped.

## D10: The object table format

**Decision.** Every adapter's output is normalised to one table per dataset. It starts with
fixed core columns (IDs, time point, position, region, centroid in µm, volume or area, cell
type with its CL term and source, confidence). The features follow, sorted by name:
`<objects>: <marker> <stat>` for intensities and `<objects>: <measure> (<unit>)` for geometry.
A data dictionary records each column's meaning, unit, channel, HGNC target, reagent and
source column. Tables are stored as Parquet, one folder per dataset, and queried together with
DuckDB.

**Why.** Cross-dataset statistics (M4, M5) need the same column to mean the same thing in every
dataset. Naming by marker rather than channel index or layer name is what makes that true
(VV-IO-04). Keeping the raw column in the dictionary keeps every value traceable to the file it
came from. Parquet per dataset lets one dataset be re-ingested without rewriting the others.

**Consequences.** Readers never convert units themselves; they describe what they found, and
the normaliser applies one set of rules. A length that cannot be converted (px on anisotropic
voxels) stays in px, labelled, rather than being converted wrongly.

## D11: How pipelines run

**Decision.**
- **IBIF napari steps:** these call IBIF napari's processing functions directly (`_classic`,
  `_cellpose`, `_secondary`, `_measure`). They are installed with `--no-deps`, so napari itself
  is not needed.
- **Caching:** each step of each dataset is cached under a key made of its spec, the keys of the
  steps it reads, the dataset's inputs and the tool versions.
- **One worker:** a single worker function runs a dataset's task from a task file. The serial,
  local-pool and SLURM executors all call it, so where a step ran cannot change its result.
- **SLURM:** submitted as an array job, with the task files, cache and results on a file system
  the nodes share, so the nodes never touch the database.

**Why.**
- **IBIF napari's functions:** they are what its panels call, so the same settings give the same
  labels and tables as in IBIF napari (VV-PIPE-01). This works now, before IBIF napari's own
  pipeline export (U1) exists.
- **A cache entry per step:** changing a late step (cells, measurement) re-runs only that step,
  not the segmentation (VV-EXEC-01).
- **Tool versions in the key:** a new scikit-image or Cellpose version is treated as a change.
  That is conservative, and it keeps a cached result from silently standing in for one the new
  version would compute differently.
- **Deterministic outputs:** labels are written to a zip with a fixed timestamp, so identical
  results are byte-identical and can be compared by checksum (VV-EXEC-04).

**Consequences.**
- **Installs:** a pipeline environment needs IBIF napari's code at a known commit and, for
  protocols, vtea-core. CI pins both.
- **Reproduction:** a result can be re-created from its provenance record alone (VV-EXEC-05).
- **SLURM:** needs a shared file system. Submitting over SSH from a laptop, and the IBIF GPU
  server, are later work.

## D12: How experiments group and summarise

**Decision.**
- **Releases:** an experiment always reads a frozen release.
- **Groups:** the groups are the selected cohorts, and a donor in none or in more than one is left
  out, with the reason.
- **Units:** objects are summarised per unit (donor by default; specimen, region or dataset).
  Compositions have explicit zero counts. Feature statistics are over all of a unit's cells, so a
  dataset with more cells counts for more. Each summary is also kept per dataset.
- **Confounding:** checked with Cramér's V between the groups and each batch variable, flagged at
  0.5 by default.
- **Regions:** selected with everything within them, by `is_a` or `part_of`.

**Why.**
- **Releases:** results can be traced to the catalogue as it was, and re-runs compare like with like.
- **Groups:** a donor in two groups would be counted twice, or fall between two contrasts, so it is
  excluded with a clear reason rather than assigned silently.
- **The donor as the unit:** this guards against pseudo-replication (PLAN §6). The per-dataset
  tables keep what the mixed models of M5 need for datasets nested in donors.
- **`part_of` for regions:** anatomy is mostly `part_of`; following only `is_a` would miss the
  glomeruli of a cortex selection.

**Consequences.**
- **Fixed with the design:** the summaries are fixed by the design, so statistics in M5 read files
  rather than re-running aggregation.
- **VV-AGG-03's criterion:** this is an exact binomial test rather than a fixed share. A fixed 98%
  would fail by chance on some seeds, as VV_PLAN now records.

## D13: How the composition models are fitted

**Decision.**
- **propeller:** follows speckle's transformation and limma's `lmFit` and `eBayes` with
  `robust = FALSE`. speckle's default is the robust version.
- **Dirichlet-multinomial:** reports the log ratio of each type's *expected proportion* between
  groups, with a delta-method interval, rather than the raw coefficient of log α.
- **Bayesian:** keeps scCODA's structure (a reference type, a spike-and-slab prior, inclusion
  probabilities, Bayesian FDR). Its relaxation is sigmoid(10 r) instead of sigmoid(50 r), with
  NUTS at a target acceptance of 0.95, and a divergence warning above 1% of draws.

**Why.**
- **Non-robust moderation:** it is what the reference comparison (VV-STAT-07) can check exactly
  against limma.
- **Expected proportions:** the raw coefficient also moves when only the overall precision
  changes, so it does not, by itself, say whether a type's share changed. In a test with one
  planted change, every type's raw coefficient moved by about −0.26.
- **The softer relaxation:** with sigmoid(50 r), NUTS had about 13% divergent transitions on a
  30-donor study; with sigmoid(10 r) about 0.2%, at a similar cost per fit.

**Consequences.**
- **Not a drop-in for scCODA:** the Bayesian model's inclusion probabilities are not numerically
  scCODA's. Its calibration (VV-STAT-01 and 03) is checked on its own terms.
- **Robust moderation:** can be added later as an option.

## D15: Calibrated defaults for propeller and the mixed model

**Decision.**
- **propeller:** limma-style variance moderation is off by default (`moderate: false`) and
  available as an option.
- **The feature mixed model:** its Wald statistic is referred to a t distribution with
  (donors − fixed effects) degrees of freedom, not to the normal.

**Why.** The full-size calibration of VV-STAT-01 (R = 1000 studies per setting) found both too
liberal at α = 0.05. With the smaller PR-sized runs this was hidden in the wider bands.

| Test | n per group | Before | After |
|---|---|---|---|
| propeller, moderated | 8 | 0.070 to 0.082 (5 seeds) | (option only) |
| propeller, moderated | 15 | 0.056 to 0.069 | (option only) |
| propeller, unmoderated | 8, 15, 30 | — | 0.033 to 0.063 (3 seeds), mean 0.049 |
| mixed model, normal reference | 15 | 0.055 to 0.074 | — |
| mixed model, t (donors − p) | 15 | — | 0.048, 0.053 |

- **Why moderation is too liberal here:** moderation borrows a variance prior from the other
  types. limma does this across thousands of genes; a composition has five to thirty types. The
  most variable type, often the rare immune type that is the target, has its variance shrunk
  towards the others', so its test is too liberal.
- **Why the normal reference is too liberal:** the group effect is a donor-level term. Its
  uncertainty is that of about (donors − p) residual degrees of freedom.

**Consequences.**
- **Matching speckle:** for numerical agreement with speckle/limma results, set
  `moderate: true`. VV-STAT-07 still checks that option against limma, and VV-STAT-01 reports
  its null rate (not gated).
- **The comparison with lme4:** VV-STAT-07 now compares the estimate and its standard error
  (lme4 gives no p-value; the fixture's p used the normal reference).
- **Open: the Bayesian model's interval coverage.** The full-size VV-STAT-03 gives 0.88 against
  the band [0.91, 0.98] for a planted log-α effect of 0.4. The posterior means are about 0.05
  low. The cause is the scCODA-style prior: one slab scale σ is shared by all types, so the
  null types shrink the real effect. The relaxation is not the cause; sigmoid(10 r), (20 r) and
  (30 r) give the same bias. A slab scale per type reduced the bias (mean 0.37) in a small trial
  of 60 fits, with more divergences. Changing the prior, or accepting a shrinkage criterion, is
  for the project to decide; the check is left failing until then.

## D14: How modalities are put together

**Decision.**
- **Totals:** unmapped objects (labels mapped to nothing, or with no mapping) are left out of a
  donor's totals, and are counted in `labels.csv`.
- **Unresolved labels:** an object mapped to an inner node (a coarse label such as "Immune") stays
  at that node at deeper levels, marked unresolved. It is never split among the children.
- **Missing and zero:** a modality a donor lacks is NA. A cell type a donor's measured modality
  has no cells of is 0. `missingness.csv` gives the reason for each NA (no dataset, excluded by
  QC, no mapped objects).
- **The source:** for AnnData and SpatialData, `cell_type_source` names the obs column
  (`anndata:cell_type`), so two annotations of one dataset map separately. The adapters' version
  is 2.
- **VV-INT-03's expected CCC:** this is Lin's CCC computed from the truth's expected proportions,
  with each donor's multinomial sampling variance added. It is checked against the mean CCC over
  replicate draws, since a single atlas's CCC has a sampling error larger than 0.05 for rare
  types.

**Why.**
- **Unmapped objects:** a doublet is not a cell type; counting it would bias every proportion.
- **No splitting:** splitting coarse labels by the other children's shares would invent
  information. Unresolved nodes keep parent-level comparisons exact.
- **Missing is not zero:** a 0 for "not measured" is the commonest error in merged atlas tables.

**Consequences.**
- **Leaf comparisons:** for a modality with coarse labels they are biased, by design, and the
  report shows it (the "Immune" row at depth 2). Compare such types at the parent level.
- **Old object tables:** AnnData tables ingested before this change are read again on the next
  ingest.

## D16: How the GUI keeps its web path

**Decision.**
- **One service:** the GUI talks only to a service whose methods are declared once
  (`@endpoint`). The FastAPI server, the HTTP client (`RestService`) and the contract cases
  come from those declarations.
- **No Qt below the views:** view-models, plot specifications and the service import no Qt.
- **Plots:** every plot is a Vega-Lite v5 subset specification; the desktop draws it with
  matplotlib. Click targets are named in `usermeta.select`.
- **Qt:** through qtpy, as IBIF napari does; PySide6 is the default binding.
- **Long tasks:** experiment and integration runs are background jobs with ids. Each job opens
  its own catalogue connection.

**Why.**
- **D1:** the web application should reuse the GUI's logic and plots, not rebuild them.
- **Drift:** generating the server and client from one declaration means the in-process and
  HTTP paths cannot drift. VV-GUI-04 checks it with 40 contract cases.
- **Vega-Lite:** it is what a browser would use anyway, and a subset keeps the matplotlib
  renderer small.

**Consequences.**
- **A new endpoint:** adding one to the service adds it to the server and the client.
  VV-GUI-04 fails until it has a contract case.
- **Migrations:** catalogue migrations now take a lock. Alembic's environment is a module
  global, and two jobs opening catalogues at once corrupted each other's upgrade.

## D17: Where counts live, and missing genes (E1)

**Decision.**
- **Counts outside the object table:** count matrices (Xenium; AnnData and SpatialData with
  counts) go to an expression store beside the object tables: one sparse CSC Zarr matrix per
  dataset, with its features and the object table's cell order. Object tables keep only
  chosen genes (`rna: <gene> counts`).
- **Missing, never 0:** a gene that a dataset does not measure is missing (NA), never 0, in
  gene queries and pseudobulk sums. A pooled sum uses only the datasets that measure the gene.
- **Panels are records:** a gene panel is a catalogue record of its own (kind `panel`), with
  its genes, their HGNC ids and a checksum. Datasets name their panel. A bundle whose genes are
  not on its panel is refused at ingest.
- **Releases:** each dataset may record the atlas data release it came from
  (`source_release`). New dataset fields are left out of a record when they are empty, so
  existing records keep their checksums.

**Why.**
- **Size:** a 5K-panel section has 5,000 genes for up to 10⁶ cells. As object-table columns,
  every query and plot would carry them. CSC by gene reads a few genes without the rest.
- **Mixed panels:** v1 and 5K panels differ by thousands of genes. Writing 0 for an unmeasured
  gene would bias every pooled mean and every test towards no expression.
- **Panels as records:** many datasets share a panel, and a wrong panel is a curation error
  that the catalogue can catch.

**Consequences.**
- **Every model of counts** (E1.6 and later) must handle NA per gene and dataset, and state
  the datasets it left out.
- **AnnData and SpatialData readers** now also write counts (adapter version 3), so those
  datasets are read again at their next ingest.
- **The bundle formats are provisional** until E1.0 checks them against the atlas's bundles.

## D18: The model for counts (E1.6)

**Decision.**
- **Pseudobulk:** counts are summed per unit × cell type, and the unit is the replicate, as for
  every other model (PLAN §6). Each cell type is fitted on its own, over all its genes.
- **Two methods, each matched to R:**
  - `voom` (default): limma's voom → lmFit → eBayes;
  - `nb-ql`: edgeR's quasi-likelihood test in its legacy form (`glmQLFit(legacy = TRUE)`, the
    default of edgeR 4.0), with a common Cox–Reid dispersion and no abundance trend.
- **TMM by default:** library sizes are scaled by edgeR's TMM factors.
- **Estimates:** natural-log fold changes. nb-ql reports the unshrunk coefficient.

**Why.**
- **The two methods:** voom and edgeR's QL test are the two methods recommended for
  pseudobulk, and both are standard in single-cell and spatial studies.
- **Matched to R:** an exact match lets VV-XEN-05 check every number against R, as VV-STAT-07
  does for the other models.
- **The simplified nb-ql:** the trended dispersion and edgeR 4's newer QL method use internal
  C++ code, which could only be approximated. A common dispersion with QL moderation is still
  calibrated (VV-XEN-05) and matches edgeR exactly.
- **TMM:** without it, a planted increase of a highly expressed marker on tier S4 made two null
  genes significant.

**Consequences.**
- **Not yet available:** edgeR's trended or tagwise dispersions and its abundance trend.
- **TMM's limit:** when many genes all move the same way, TMM under-corrects and type I error
  rises a little (6–7% at 10% of genes up more than two-fold). VV-XEN-05 reports this.
- **Infinite fold changes:** a gene with no counts in one group gets an infinite estimate and a
  warning. Its test is still valid.
- **Refreshing the fixtures:** `scripts/make_pseudobulk_fixtures.py` needs R with limma and
  edgeR. The outputs are committed.
