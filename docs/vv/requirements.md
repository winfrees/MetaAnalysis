# MetaAnalysis: V&V requirements

Generated from `src/metaatlas/vv/requirements.py` (`metaatlas-vv requirements > docs/vv/requirements.md`). Do not edit by hand.

*Verification* compares the tool with an independent calculation of the same thing; *validation* compares it with the synthetic truth or a real-world reference. Risk classes are defined in [VV_PLAN.md](../VV_PLAN.md#1-organisation).

The strict gate covers all 100 requirements that have a check. The other 6 are *planned*: listed for traceability, checked when their milestone is built.

## Known failures

These criteria are known to fail. The gate lets them fail, and nothing else: any other failure turns the run red. Every report and CI run lists them.

| Requirement | Criterion | Known since | Why | What would settle it |
|---|---|---|---|---|
| VV-UNS-09 | Visium's share of PT past the branch point on the failed-repair lineage … | 2026-12-24 | Visium spot states give each section's failed-repair share with r 0.53 on the full atlas (limit 0.60). | A less noisy estimate of the share from spot state fractions. |
| VV-STAT-03 | Bayesian 95% credible intervals contain the true effect … | 2026-11-29 | The full-size weekly calibration gives 0.88 against [0.91, 0.98]: the scCODA-style prior shares one slab scale between all types and shrinks a real effect. The smaller runs on pull requests pass, because their band is wider. | A project decision: change the prior, or accept a shrinkage criterion (decision D15). |

## All requirements

| ID | Area | Requirement | Kind | Risk | Milestone | Goals | Status |
|---|---|---|---|---|---|---|---|
| VV-H-01 | Harness | The synthetic atlas generator produces what its parameters say | verification | A | M1 | G7 | checked |
| VV-CAT-01 | Catalogue | A valid manifest imports completely and correctly | verification | A | M1 | G1 | checked |
| VV-CAT-02 | Catalogue | Invalid manifests are rejected with the right reason | verification | A | M1 | G1 | checked |
| VV-CAT-03 | Catalogue | Import is idempotent and versioned | verification | B | M1 | G1, G6 | checked |
| VV-CAT-04 | Catalogue | File checksums detect corruption | verification | A | M1 | G1, G6 | checked |
| VV-CAT-05 | Catalogue | Queries and cohorts return exactly the right donors and datasets | verification | A | M1 | G1, G2 | checked |
| VV-CAT-06 | Catalogue | Releases are immutable | verification | A | M1 | G1, G6 | checked |
| VV-CAT-07 | Catalogue | Ontology terms and reagent IDs are valid | verification | B | M1 | G5 | checked |
| VV-CAT-08 | Catalogue | Channels link to the right reagent and target | verification | A | M1 | G5 | checked |
| VV-SEC-01 | Security | No direct identifiers are stored | verification | A | M1 | G6 | checked |
| VV-IO-01 | Adapters | IBIF napari workspaces and measurement tables are read correctly | verification | A | M2 | G2 | checked |
| VV-IO-02 | Adapters | vtea-core exports are read correctly | verification | A | M2 | G2 | checked |
| VV-IO-03 | Adapters | AnnData and SpatialData are read correctly | verification | A | M2 | G5 | checked |
| VV-IO-04 | Adapters | Features are matched by marker, not by position | verification | A | M2 | G5 | checked |
| VV-IO-05 | Adapters | Units are normalised | verification | A | M2 | G2 | checked |
| VV-PIPE-01 | Pipelines | A pipeline gives the same result in MetaAnalysis as in IBIF napari | verification | A | M3 | G3 | checked |
| VV-PIPE-02 | Pipelines | A pipeline gives the same result in MetaAnalysis as in vtea-core | verification | A | M3 | G3 | checked |
| VV-PIPE-04 | Pipelines | The input contract excludes datasets that do not fit | verification | A | M3 | G3 | checked |
| VV-PIPE-05 | Pipelines | Pipeline hashing is canonical | verification | A | M3 | G3, G6 | checked |
| VV-EXEC-01 | Execution | The cache re-runs exactly what changed | verification | A | M3 | G3 | checked |
| VV-EXEC-02 | Execution | Killed runs resume correctly | verification | B | M3 | G3 | checked |
| VV-EXEC-03 | Execution | Executors give the same results | verification | A | M3 | G3 | checked |
| VV-EXEC-04 | Execution | Runs are reproducible | verification | A | M3 | G6 | checked |
| VV-EXEC-05 | Execution | Provenance is complete | verification | A | M3 | G6 | checked |
| VV-EXP-01 | Experiments | The plan selects exactly the right datasets | verification | A | M4 | G3 | checked |
| VV-EXP-02 | Experiments | Sweeps expand correctly | verification | B | M4 | G3 | checked |
| VV-EXP-03 | Experiments | Batch confounding is detected | verification | A | M4 | G4 | checked |
| VV-AGG-01 | Aggregation | Donor-level aggregation is exact | verification | A | M4 | G4 | checked |
| VV-AGG-02 | Aggregation | Each object is attributed to the right donor, specimen and region | verification | A | M4 | G2, G4 | checked |
| VV-AGG-03 | Aggregation | Aggregation recovers the truth | validation | A | M4 | G4 | checked |
| VV-H-02 | Harness | The suite's statistical metrics are correct | verification | A | M5 | G7 | checked |
| VV-STAT-01 | Statistics | Type I error is controlled under the null | validation | A | M5 | G4 | checked |
| VV-STAT-02 | Statistics | No pseudo-replication | validation | A | M5 | G4 | checked |
| VV-STAT-03 | Statistics | Confidence and credible intervals have nominal coverage | validation | A | M5 | G4 | checked, known failure |
| VV-STAT-04 | Statistics | Planted effects are detected with the expected power | validation | A | M5 | G4 | checked |
| VV-STAT-05 | Statistics | Batch adjustment works | validation | A | M5 | G4 | checked |
| VV-STAT-06 | Statistics | FDR is controlled | validation | A | M5 | G4 | checked |
| VV-STAT-07 | Statistics | Models agree with reference implementations | verification | A | M5 | G4 | checked |
| VV-STAT-08 | Statistics | Model problems are reported | verification | B | M5 | G4 | checked |
| VV-STAT-09 | Statistics | The composition models are compared correctly | verification | B | M5 | G4 | checked |
| VV-PIPE-03 | Pipelines | The full chain recovers the truth | validation | A | M5 | G3, G4 | checked |
| VV-INT-01 | Integration | Cell type mapping is applied exactly | verification | A | M6 | G5 | checked |
| VV-INT-02 | Integration | The donor × modality table is correct | verification | A | M6 | G5 | checked |
| VV-INT-03 | Integration | Concordance recovers planted agreement and bias | validation | A | M6 | G5 | checked |
| VV-INT-04 | Integration | Hierarchy coarsening is consistent | verification | A | M6 | G5 | checked |
| VV-GUI-01 | GUI | Each GUI section calls the same API as the CLI | verification | B | M7 | G2 | checked |
| VV-GUI-02 | GUI | Drill-down opens the right data | verification | A | M7 | G2 | checked |
| VV-GUI-03 | GUI | Journeys J1 to J7 work end to end | validation | B | M7 | G2 | checked |
| VV-GUI-04 | GUI | Every finished GUI section keeps its web path (D1) | verification | B | M7 | G2 | checked |
| VV-XEN-01 | Xenium | Xenium bundles are read exactly | verification | A | E1 | G1, G5 | checked |
| VV-XEN-02 | Xenium | The expression store gives exact gene counts and pseudobulk | verification | A | E1 | G4, G5 | checked |
| VV-XEN-03 | Xenium | Panels and releases are catalogued, and their errors caught | verification | A | E1 | G1, G7 | checked |
| VV-XEN-04 | Xenium | Xenium QC flags poor sections | validation | B | E1 | G4, G7 | checked |
| VV-XEN-05 | Xenium | The pseudobulk model is exact, calibrated and finds planted effects | validation | A | E1 | G4, G5 | checked |
| VV-XEN-06 | Xenium | Xenium composition and concordance recover the truth | validation | A | E1 | G5 | checked |
| VV-XEN-08 | Xenium | Data releases are tracked: re-processed and dropped runs | verification | A | E1 | G1, G6 | checked |
| VV-XEN-11 | Xenium | RNA and protein of the same gene agree across donors | validation | B | E1 | G5 | checked |
| VV-XEN-12 | Xenium | The GUI's Xenium views show exactly the data | verification | B | E1 | G2 | checked |
| VV-XEN-10 | Xenium | Mixed panels give missing values, never zeros | verification | A | E1 | G4, G5 | checked |
| VV-VIZ-01 | Views | Every single-cell view's data equal an independent calculation | verification | A | E2 | G2 | checked |
| VV-VIZ-02 | Views | Binning keeps every point | verification | A | E2 | G2 | checked |
| VV-VIZ-03 | Views | Spots are drawn at the right place and size over the image | verification | A | E2 | G2 | checked |
| VV-VIZ-04 | Views | Deconvolution results are imported and mapped exactly | verification | A | E2 | G2, G4 | checked |
| VV-VIZ-05 | Views | Spot-based proportions recover the truth | validation | A | E2 | G2, G4 | checked |
| VV-VIZ-11 | Views | Spatial statistics over spots are exact, calibrated, and find planted structure | validation | A | E2 | G2, G4 | checked |
| VV-VIZ-08 | Views | Deconvolution references are built as specified, and versioned | verification | A | E2 | G2, G4 | checked |
| VV-VIZ-09 | Views | Deconvolution runs as a pipeline step | verification | A | E2 | G2, G4 | checked |
| VV-VIZ-10 | Views | snRNA-seq and scRNA-seq references | validation | A | E2 | G2 | checked |
| VV-VIZ-12 | Views | Region summary | verification | B | E2 | G2 | checked |
| VV-VIZ-06 | Views | Every new view keeps its web path | verification | B | E2 | G2 | checked |
| VV-VIZ-07 | Views | Large data stay usable | verification | B | E2 | G2 | checked |
| VV-NBH-01 | Neighbourhoods | Window compositions are exact | verification | A | E3 | G5 | checked |
| VV-NBH-02 | Neighbourhoods | Virtual spots match the Visium geometry | verification | A | E3 | G5 | checked |
| VV-NBH-03 | Neighbourhoods | Niche types are recovered from windows | validation | A | E3 | G5 | checked |
| VV-NBH-04 | Neighbourhoods | Niches transfer to other modalities | validation | A | E3 | G5 | checked |
| VV-NBH-05 | Neighbourhoods | Niche abundance agrees across modalities | validation | A | E3 | G5 | checked |
| VV-NBH-13 | Neighbourhoods | Visium spots are neighbourhoods, and their deconvolution bias can be corrected | validation | A | E3 | G5 | checked |
| VV-NBH-07 | Neighbourhoods | Niche-level expression | validation | A | E3 | G5 | checked |
| VV-NBH-12 | Neighbourhoods | Gene programmes in niches | validation | A | E3 | G5 | checked |
| VV-NBH-10 | Neighbourhoods | Adjacent sections are registered and compared spot by spot | validation | A | E3 | G5 | checked |
| VV-NBH-14 | Neighbourhoods | User-defined distance limits for adjacent sections | verification | A | E3 | G5 | checked |
| VV-NBH-09 | Neighbourhoods | The Neighbourhoods views keep their web path | verification | B | E3 | G2 | checked |
| VV-NBH-06 | Neighbourhoods | Cohort differences in niches are found and calibrated | validation | A | E3 | G4 | checked |
| VV-NBH-08 | Neighbourhoods | Niche versions and provenance | verification | A | E3 | G6 | checked |
| VV-NBH-11 | Neighbourhoods | Slab thickness | validation | B | E3 | G5 | checked |
| VV-UNS-01 | Unsupervised | Reduction, integration and clustering are computed exactly | verification | A | E4 | G6 | checked |
| VV-UNS-02 | Unsupervised | Integration removes batch and keeps biology | validation | A | E4 | G5 | checked |
| VV-UNS-03 | Unsupervised | Clusters recover the planted types and states | validation | A | E4 | G5 | checked |
| VV-UNS-04 | Unsupervised | Artefact and unstable clusters are flagged | validation | A | E4 | G4 | checked |
| VV-UNS-05 | Unsupervised | Trajectories recover pseudotime and branches | validation | A | E4 | G5 | checked |
| VV-UNS-06 | Unsupervised | Cohort tests along trajectories are calibrated and powered | validation | A | E4 | G4 | checked |
| VV-UNS-08 | Unsupervised | Spatial domains, gradients and spot states are recovered | validation | A | E4 | G4, G5 | checked |
| VV-UNS-09 | Unsupervised | Technologies agree on donor progression | validation | A | E4 | G4, G5 | checked, known failure |
| VV-UNS-10 | Unsupervised | Analyses are reproducible and traceable, and scale | verification | A | E4 | G4, G5 | checked |
| VV-UNS-12 | Unsupervised | Trajectories work between any user-defined states | validation | A | E4 | G4, G5 | checked |
| VV-UNS-13 | Unsupervised | Clusters propose the right new nodes | validation | A | E4 | G4, G5 | checked |
| VV-UNS-14 | Unsupervised | Only adjudicated markers are pooled | verification | A | E4 | G4, G5 | checked |
| VV-UNS-07 | Unsupervised | RNA and protein clusters are matched | validation | A | E4 | G4, G5 | checked |
| VV-UNS-15 | Unsupervised | An atlas RNA reference labels Xenium cells by transfer | validation | A | E4 | G4, G5 | checked |
| VV-UNS-11 | Unsupervised | The Analyses views keep their web path | verification | B | E4 | G2 | checked |
| VV-UX-01 | GUI | Users can do the main tasks | validation | B | M7 | G2 | planned |
| VV-PERF-01 | Performance | The catalogue is fast at atlas scale | verification | B | M8 | G1 | planned |
| VV-PERF-02 | Performance | Aggregation scales | verification | B | M8 | G4 | planned |
| VV-PERF-03 | Performance | Planning is fast | verification | B | M8 | G3 | planned |
| VV-SEC-02 | Security | Access control works (server mode) | verification | A | M8 | G6 | planned |
| VV-PUB-01 | Publication | A publication bundle is complete and re-runnable | verification | A | M8 | G6 | planned |

## Goals → requirements

| Goal | Requirements |
|---|---|
| G1 One catalogue for the whole atlas | VV-CAT-01, VV-CAT-02, VV-CAT-03, VV-CAT-04, VV-CAT-05, VV-CAT-06, VV-XEN-01, VV-XEN-03, VV-XEN-08, VV-PERF-01 |
| G2 Two linked levels | VV-CAT-05, VV-IO-01, VV-IO-02, VV-IO-05, VV-AGG-02, VV-GUI-01, VV-GUI-02, VV-GUI-03, VV-GUI-04, VV-XEN-12, VV-VIZ-01, VV-VIZ-02, VV-VIZ-03, VV-VIZ-04, VV-VIZ-05, VV-VIZ-11, VV-VIZ-08, VV-VIZ-09, VV-VIZ-10, VV-VIZ-12, VV-VIZ-06, VV-VIZ-07, VV-NBH-09, VV-UNS-11, VV-UX-01 |
| G3 Pipelines apply across cohorts | VV-PIPE-01, VV-PIPE-02, VV-PIPE-04, VV-PIPE-05, VV-EXEC-01, VV-EXEC-02, VV-EXEC-03, VV-EXP-01, VV-EXP-02, VV-PIPE-03, VV-PERF-03 |
| G4 Sound comparisons | VV-EXP-03, VV-AGG-01, VV-AGG-02, VV-AGG-03, VV-STAT-01, VV-STAT-02, VV-STAT-03, VV-STAT-04, VV-STAT-05, VV-STAT-06, VV-STAT-07, VV-STAT-08, VV-STAT-09, VV-PIPE-03, VV-XEN-02, VV-XEN-04, VV-XEN-05, VV-XEN-10, VV-VIZ-04, VV-VIZ-05, VV-VIZ-11, VV-VIZ-08, VV-VIZ-09, VV-NBH-06, VV-UNS-04, VV-UNS-06, VV-UNS-08, VV-UNS-09, VV-UNS-10, VV-UNS-12, VV-UNS-13, VV-UNS-14, VV-UNS-07, VV-UNS-15, VV-PERF-02 |
| G5 Multimodal integration | VV-CAT-07, VV-CAT-08, VV-IO-03, VV-IO-04, VV-INT-01, VV-INT-02, VV-INT-03, VV-INT-04, VV-XEN-01, VV-XEN-02, VV-XEN-05, VV-XEN-06, VV-XEN-11, VV-XEN-10, VV-NBH-01, VV-NBH-02, VV-NBH-03, VV-NBH-04, VV-NBH-05, VV-NBH-13, VV-NBH-07, VV-NBH-12, VV-NBH-10, VV-NBH-14, VV-NBH-11, VV-UNS-02, VV-UNS-03, VV-UNS-05, VV-UNS-08, VV-UNS-09, VV-UNS-10, VV-UNS-12, VV-UNS-13, VV-UNS-14, VV-UNS-07, VV-UNS-15 |
| G6 Reproducible and citable | VV-CAT-03, VV-CAT-04, VV-CAT-06, VV-SEC-01, VV-PIPE-05, VV-EXEC-04, VV-EXEC-05, VV-XEN-08, VV-NBH-08, VV-UNS-01, VV-SEC-02, VV-PUB-01 |
| G7 Trusted with evidence | VV-H-01, VV-H-02, VV-XEN-03, VV-XEN-04 |

## VV-H-01: The synthetic atlas generator produces what its parameters say

**Requirement.** The synthetic atlas shall have exactly the specified cohorts and donors, donor cell type proportions drawn from the specified distributions, valid ontology terms, and identical output for the same seed.

**Feature.** V&V suite (synthetic atlas, tier S1)

**Method.** Test: generate the atlas twice with the same seed and once with another; compare with the specification.

**Acceptance criteria.**

- cohort sizes equal the specification
- mean donor proportion of every cell type within h01_mean_se standard errors of the cohort mean
- every CL and UBERON term used exists in the snapshot
- same seed gives byte-identical files (SHA-256); another seed does not

*kind: verification; risk class A; milestone M1; goals G7*

## VV-CAT-01: A valid manifest imports completely and correctly

**Requirement.** Importing a valid manifest shall store every entity and every field exactly as given.

**Feature.** metaatlas import; Catalog.import_manifest

**Method.** Test: import the synthetic manifest and compare every stored field with the CSV files, read independently with the csv module.

**Acceptance criteria.**

- no errors
- entity counts equal the manifest's rows
- every non-empty manifest cell equals the stored value (100%)

*kind: verification; risk class A; milestone M1; goals G1*

## VV-CAT-02: Invalid manifests are rejected with the right reason

**Requirement.** Validation shall report each planted error with the correct sheet, row, column and error type, report no other error, and write nothing.

**Feature.** metaatlas check / import; manifest validation

**Method.** Test: one manifest per planted error (missing reference, duplicate ID, invalid value, unknown modality and column, checksum mismatch, missing file, inconsistent region, bad cohort query).

**Acceptance criteria.**

- each planted error detected at the right sheet, row, column and code (100%)
- no other error reported (no valid row rejected)
- nothing written to the catalogue

*kind: verification; risk class A; milestone M1; goals G1*

## VV-CAT-03: Import is idempotent and versioned

**Requirement.** Importing the same manifest again shall change nothing; changing k rows shall create exactly k new versions and keep the old ones.

**Feature.** Catalog.import_manifest; Catalog.history

**Method.** Test: import twice; then change cat03_changed_rows donor rows and import again.

**Acceptance criteria.**

- second import changes 0 records
- exactly k records get version 2; all others stay at version 1
- the old versions are kept unchanged

*kind: verification; risk class B; milestone M1; goals G1, G6*

## VV-CAT-04: File checksums detect corruption

**Requirement.** Re-checking registered files shall report every changed or missing file and no unchanged one.

**Feature.** metaatlas verify-files; Catalog.verify_files

**Method.** Test: change one byte of one file at a time (cat04_files files), then delete one.

**Acceptance criteria.**

- unchanged files: 0 reported
- each single-byte change reported as checksum_changed, for that file only (100%)
- a deleted file reported as missing

*kind: verification; risk class A; milestone M1; goals G1, G6*

## VV-CAT-05: Queries and cohorts return exactly the right donors and datasets

**Requirement.** Catalogue queries and query-defined cohorts shall return exactly the matching records.

**Feature.** metaatlas query / datasets / cohort; Catalog.query, datasets, cohort_donors

**Method.** Test: cat05_queries random filter expressions over donors and joined datasets, each compared with an independent row-by-row Python evaluation; cohort membership compared with the manifest.

**Acceptance criteria.**

- every query returns the same IDs as the independent evaluation (100%)
- every cohort's donors equal the independently computed members

*kind: verification; risk class A; milestone M1; goals G1, G2*

## VV-CAT-06: Releases are immutable

**Requirement.** A frozen release shall never change: writes are refused and its content and hash stay the same after later imports.

**Feature.** metaatlas release freeze / verify / diff

**Method.** Test: freeze; try to change the release and its records through the ORM and with raw SQL; import a changed manifest; compare.

**Acceptance criteria.**

- ORM and SQL writes to releases and record versions are refused (100%)
- release hash and content unchanged after a later import; verify passes
- release diff lists exactly the changed entities

*kind: verification; risk class A; milestone M1; goals G1, G6*

## VV-CAT-07: Ontology terms and reagent IDs are valid

**Requirement.** Every stored ontology term and reagent identifier shall exist in its pinned snapshot or cache; unknown, obsolete or malformed identifiers shall be rejected.

**Feature.** Ontology module; manifest validation (D3)

**Method.** Test: every stored term looked up independently in the snapshot files; planted unknown, obsolete and malformed terms and RRIDs.

**Acceptance criteria.**

- every stored CL / UBERON / HGNC term exists and is not obsolete
- every stored RRID is in the resolved-RRID cache
- each planted unknown, obsolete or malformed identifier rejected at the right cell (100%)

*kind: verification; risk class B; milestone M1; goals G5*

## VV-CAT-08: Channels link to the right reagent and target

**Requirement.** Each channel shall link to the reagent applied and its gene target, with the canonical marker name; two clones for the same target shall stay distinct.

**Feature.** Reagent and Channel entities (D3)

**Method.** Test: compare stored channels with the panel; look up each HGNC ID's symbol independently.

**Acceptance criteria.**

- every channel's reagent and HGNC target equal the panel (100%)
- marker equals the approved HGNC symbol of the target
- the two anti-CD3 clones are distinct reagents with the same target

*kind: verification; risk class A; milestone M1; goals G5*

## VV-SEC-01: No direct identifiers are stored

**Requirement.** Manifests containing anything that looks like a direct identifier shall be rejected, and the stored donor data shall hold only pseudonymous IDs and coarse covariates.

**Feature.** Identifier checks (catalog/phi.py)

**Method.** Test: planted identifier columns (names, dates of birth) and values (e-mail, phone, SSN, exact date, age over 89); inspect the stored donor table.

**Acceptance criteria.**

- each planted identifier rejected at the right cell (100%)
- stored donor IDs are pseudonymous codes; no identifier-like column is stored

*kind: verification; risk class A; milestone M1; goals G6*

## VV-IO-01: IBIF napari workspaces and measurement tables are read correctly

**Requirement.** Tables and workspaces written by IBIF napari shall be read with every object's size, centroid and intensity statistics in µm and named by marker, and typed tables' phenotypes as cell types.

**Feature.** ibif-table and ibif-workspace adapters; object store

**Method.** Test: tables written by IBIF napari's own measurement code (fixtures from scripts/make_adapter_fixtures.py) for a synthetic scene of known truth: a layer table with two time points, a joined nuclei + cells table, a typed table and a workspace; compared with the truth computed with NumPy from the scene's labels and image.

**Acceptance criteria.**

- sizes, centroids and every intensity statistic equal the truth (rel. 1e-9)
- the typed table's phenotypes become cell types; levels and gates are kept
- a workspace gives the same table as its exported joined table, and records itself for napari
- every channel is matched to its channel record and named by marker
- every IBIF fixture ingests

*kind: verification; risk class A; milestone M2; goals G2*

## VV-IO-02: vtea-core exports are read correctly

**Requirement.** Tables exported by vtea-core shall be read with centroids and volumes in µm, intensities named by marker through their channel index, and every column traced in the data dictionary.

**Feature.** vtea-table adapter

**Method.** Test: vtea-core's extract_measurements_by_channel and export_table on the synthetic scene (CSV with dictionary, and Parquet); compared with the NumPy truth.

**Acceptance criteria.**

- centroids, volume and intensities equal the truth (rel. 1e-9)
- every vtea-core column is traced in the dictionary, with its channel index
- CSV and Parquet exports give the same table

*kind: verification; risk class A; milestone M2; goals G2*

## VV-IO-03: AnnData and SpatialData are read correctly

**Requirement.** Cell types, CL terms, QC values, coordinates and selected genes shall be read from AnnData files and SpatialData tables exactly as stored.

**Feature.** anndata and spatialdata adapters

**Method.** Test: an AnnData file and a SpatialData store with known obs, obsm['spatial'] and X.

**Acceptance criteria.**

- both omics datasets ingest
- AnnData: cell type, CL term, QC, coordinates and genes identical to the source
- SpatialData: cell type, CL term, QC, coordinates and instance IDs identical to the source

*kind: verification; risk class A; milestone M2; goals G5*

## VV-IO-04: Features are matched by marker, not by position

**Requirement.** Two datasets with the same markers in a different channel order, or with different channel names, shall give identical harmonised tables.

**Feature.** Normaliser: channel records and markers

**Method.** Test: the IBIF and vtea-core fixtures with their channels permuted and renamed, and channel records to match.

**Acceptance criteria.**

- IBIF tables with channels in another order give identical tables
- vtea-core tables with channels in another order give identical tables

*kind: verification; risk class A; milestone M2; goals G5*

## VV-IO-05: Units are normalised

**Requirement.** Lengths and sizes in px, nm, mm or µm shall give the same µm values; a table in px from a dataset with no voxel size shall be refused.

**Feature.** Normaliser: units

**Method.** Test: the same objects in µm and px (IBIF), and in nm and mm (generic table).

**Acceptance criteria.**

- an IBIF table in px gives the same µm values as one in µm
- a px length on anisotropic voxels stays in px; the µm one matches the object's volume
- tables in nm and mm give the same µm values
- a table in px from a dataset with no voxel size is refused

*kind: verification; risk class A; milestone M2; goals G2*

## VV-PIPE-01: A pipeline gives the same result in MetaAnalysis as in IBIF napari

**Requirement.** An IBIF napari pipeline run by MetaAnalysis shall give exactly the labels and measurement tables that IBIF napari's own functions give on the same image and settings.

**Feature.** ibif-napari pipeline adapter; engine

**Method.** Test: threshold + watershed nuclei, expanded into cells, measured, on six synthetic datasets; the same IBIF napari functions called directly on the same images.

**Acceptance criteria.**

- the pipeline runs on every fitting dataset
- nuclei and cell labels identical to IBIF napari's functions run directly
- measurement tables identical to IBIF napari's measure_block + combine
- every object of the table reaches the atlas object table

*kind: verification; risk class A; milestone M3; goals G3*

## VV-PIPE-02: A pipeline gives the same result in MetaAnalysis as in vtea-core

**Requirement.** A vtea-core protocol run by MetaAnalysis shall give exactly the table vtea-core's own run of the protocol gives, with the dataset's voxel size.

**Feature.** vtea-core pipeline adapter

**Method.** Test: a threshold + label + measure protocol built with vtea-core, run by both on three datasets.

**Acceptance criteria.**

- the protocol runs on every selected dataset
- measurement tables identical to vtea-core's own run of the protocol
- the object tables have centroids in µm (the dataset's voxel size) and features by marker

*kind: verification; risk class A; milestone M3; goals G3*

## VV-PIPE-04: The input contract excludes datasets that do not fit

**Requirement.** Datasets without a required marker, with a voxel size out of range, with failed QC, of another modality or without an image shall be excluded with the reason; fitting datasets shall be kept.

**Feature.** Input contract (pipelines/contract.py)

**Method.** Test: five datasets that each break the contract one way, six that fit.

**Acceptance criteria.**

- each unfit dataset is excluded with the right reason(s) and no other
- every fitting dataset is kept, with its nuclei channel mapped

*kind: verification; risk class A; milestone M3; goals G3*

## VV-PIPE-05: Pipeline hashing is canonical

**Requirement.** Equivalent pipeline specs shall have the same hash, and any change to a parameter a different one.

**Feature.** PipelineSpec.hash

**Method.** Test: keys reordered, integral floats, YAML vs JSON, relabelling; every parameter changed in turn.

**Acceptance criteria.**

- equivalent specs give the same hash
- changing any single parameter changes the hash

*kind: verification; risk class A; milestone M3; goals G3, G6*

## VV-EXEC-01: The cache re-runs exactly what changed

**Requirement.** After a change, exactly the steps it affects shall run again, and nothing else.

**Feature.** Content-addressed cache; planner

**Method.** Test: no change; a change to step 2; to step 1; to labels only; one dataset's channel record; one dataset's image. The planned steps are compared with the expected list.

**Acceptance criteria.**

- each change re-runs exactly the steps it affects

*kind: verification; risk class A; milestone M3; goals G3*

## VV-EXEC-02: Killed runs resume correctly

**Requirement.** A run killed at any moment shall resume to results identical to an uninterrupted run, and no partial result shall ever be used.

**Feature.** Atomic cache entries; resume

**Method.** Test: runs on a local process pool, each killed (SIGKILL, whole process group) once a random number of its steps were cached, plus a random pause of up to 20 ms, then resumed; trials continue until exec02_trials kills have landed part-way through a run (at most three times as many trials).

**Acceptance criteria.**

- resumed runs give results identical to an uninterrupted run
- no partial cache entry is ever read (every entry matches its checksums)
- enough trials were killed part-way through the run

*kind: verification; risk class B; milestone M3; goals G3*

## VV-EXEC-03: Executors give the same results

**Requirement.** Serial, local-pool and SLURM execution shall give identical results.

**Feature.** Executors (engine/executors.py)

**Method.** Test: the same run in three fresh stores, serial, on a 2-worker pool, and as a SLURM array job through a stand-in sbatch / squeue.

**Acceptance criteria.**

- every executor runs every dataset
- serial, local and SLURM (fake) give identical outputs

*kind: verification; risk class A; milestone M3; goals G3*

## VV-EXEC-04: Runs are reproducible

**Requirement.** The same pipeline on the same data shall give byte-identical outputs.

**Feature.** Engine; deterministic output files

**Method.** Test: two runs in two fresh stores; every output's SHA-256 compared.

**Acceptance criteria.**

- every step's outputs are byte-identical (SHA-256)
- object tables are identical, down to the Parquet bytes
- run results are identical apart from times and host

*kind: verification; risk class A; milestone M3; goals G6*

## VV-EXEC-05: Provenance is complete

**Requirement.** Every result shall record its inputs with checksums, parameters, tool versions, host, seed and time, and be re-creatable from that record alone.

**Feature.** Provenance records; reproduce

**Method.** Test: every record of a run inspected; every step re-run from its record into a scratch cache.

**Acceptance criteria.**

- every result records its inputs (with checksums), parameters, versions, host, seed and time
- every result is re-created exactly from its provenance record alone

*kind: verification; risk class A; milestone M3; goals G6*

## VV-EXP-01: The plan selects exactly the right datasets

**Requirement.** An experiment shall use exactly the datasets its selection describes (cohorts, modality, region with everything under it, QC, condition), and leave out donors in several groups and datasets without an object table, with the reason.

**Feature.** Experiment selection (experiments/select.py)

**Method.** Test: exp01_selections random selections over the synthetic atlas compared with an independent evaluation from the manifest, the generator's truth and the UBERON snapshot file.

**Acceptance criteria.**

- every selection gives exactly the independently computed datasets
- datasets of a donor in two of the groups are left out, with the reason
- datasets without an object table are left out of an ingested-objects experiment, with the reason

*kind: verification; risk class A; milestone M4; goals G3*

## VV-EXP-02: Sweeps expand correctly

**Requirement.** A sweep shall give one pipeline variant per combination of its values, differing from the pipeline exactly there; shared steps shall be computed once.

**Feature.** Experiment sweeps

**Method.** Test: 3 expansion distances × 2 minimum sizes on the pipeline atlas; invalid sweep paths.

**Acceptance criteria.**

- one variant per combination of the swept values
- each variant differs from the pipeline exactly at the swept values, with its own hash
- sweep paths that do not exist or are not computational are refused
- steps the variants share are computed once (segmentation: datasets × min_size values)
- the plan counts a shared step once
- every variant ran, and larger expansions give larger cells

*kind: verification; risk class B; milestone M4; goals G3*

## VV-EXP-03: Batch confounding is detected

**Requirement.** The plan shall warn when a batch variable is confounded with the groups (Cramér's V ≥ 0.5) and not when it is not (V ≤ 0.1).

**Feature.** Confounding check (experiments/select.py)

**Method.** Test: Cramér's V against an independent calculation; planted designs with V = 1, 0.5, 0.1 and 0; a synthetic atlas with every cohort at its own site.

**Acceptance criteria.**

- Cramér's V equals an independent calculation (100 random designs)
- confounding is flagged at V ≥ 0.5 and not at V ≤ 0.1
- an atlas with every cohort at its own site gets a confounding warning in the plan

*kind: verification; risk class A; milestone M4; goals G4*

## VV-AGG-01: Donor-level aggregation is exact

**Requirement.** Counts, proportions and feature statistics per donor and type shall equal an independent calculation from the object tables.

**Feature.** Aggregation (experiments/aggregate.py, DuckDB)

**Method.** Test: the synthetic atlas's 23 000 objects read with the csv module and summed in plain Python.

**Acceptance criteria.**

- composition: every value equals the independent calculation (counts exact, rel. 1e-12)
- feature by type: every value equals the independent calculation (counts exact, rel. 1e-12)
- feature, all cells: every value equals the independent calculation (counts exact, rel. 1e-12)
- one design row per donor, with its group

*kind: verification; risk class A; milestone M4; goals G4*

## VV-AGG-02: Each object is attributed to the right donor, specimen and region

**Requirement.** Every object shall be counted once, in its own donor, specimen, region and dataset.

**Feature.** Aggregation units

**Method.** Test: totals per unit at each level against the generator's dataset → donor / specimen / region mapping; object IDs repeat across datasets.

**Acceptance criteria.**

- every object is counted in the right donor, specimen, region and dataset
- each object is counted exactly once at every level

*kind: verification; risk class A; milestone M4; goals G2, G4*

## VV-AGG-03: Aggregation recovers the truth

**Requirement.** Donor-level proportions shall agree with the donors' true proportions within sampling error.

**Feature.** Aggregation; the synthetic atlas's planted composition

**Method.** Test: each donor × type proportion against the true (Dirichlet-drawn) proportion and its 99% binomial sampling interval; the number outside is compared with the 1% expected by chance (exact binomial tail; a fixed share such as 98% would fail by chance on some seeds).

**Acceptance criteria.**

- no more donor × type proportions outside their 99% sampling interval than chance allows

*kind: validation; risk class A; milestone M4; goals G4*

## VV-H-02: The suite's statistical metrics are correct

**Requirement.** The calibration bands, false discovery proportion, binomial tail, multiple-testing adjustments and analytic power used by the checks shall give hand-worked values.

**Feature.** V&V suite (checks/statistics.py)

**Method.** Test: known-answer cases.

**Acceptance criteria.**

- the rate band at R = 1000 is the plan's [0.035, 0.065]
- false discovery proportion: 1 false of 4 rejected = 0.25
- binomial tail P(X ≥ 2), X ~ Bin(3, 0.5) = 0.5
- Benjamini–Hochberg and Holm adjust a hand-worked example correctly
- analytic power at no effect equals alpha

*kind: verification; risk class A; milestone M5; goals G7*

## VV-STAT-01: Type I error is controlled under the null

**Requirement.** Without a group effect, every model shall reject at about its nominal rate.

**Feature.** Composition (propeller, Dirichlet-multinomial, Bayesian), feature (donor-mean, mixed) and spatial models

**Method.** Test: stat_reps simulated studies per model and design size (8, 15, 30 donors per group for propeller and donor-mean; 15 for the others; stat_spatial_reps for spatial; stat_bayes_reps for the Bayesian model).

**Acceptance criteria.**

- type I error at α = 0.05 within the band for every frequentist model and design size
- Bayesian model: rate of credible effects under the null

*kind: validation; risk class A; milestone M5; goals G4*

## VV-STAT-02: No pseudo-replication

**Requirement.** With many cells per donor and donor-to-donor variation, the donor-level model shall keep its type I error, where treating cells as replicates does not.

**Feature.** Feature models (the donor is the unit)

**Method.** Test: stat_reps null studies; a Welch test on pooled cells as control.

**Acceptance criteria.**

- the donor-level model keeps type I error within the band
- a test on pooled cells (the naive control) has an inflated type I error

*kind: validation; risk class A; milestone M5; goals G4*

## VV-STAT-03: Confidence and credible intervals have nominal coverage

**Requirement.** 95% intervals shall contain the true effect in about 95% of studies.

**Feature.** All models

**Method.** Test: studies with planted effects of known size (stat_reps; stat_bayes_reps for the Bayesian model).

**Acceptance criteria.**

- 95% confidence intervals contain the true effect at the nominal rate
- Bayesian 95% credible intervals contain the true effect at about the nominal rate

*kind: validation; risk class A; milestone M5; goals G4*

## VV-STAT-04: Planted effects are detected with the expected power

**Requirement.** The donor-level feature model shall have the power the design predicts, and unbiased estimates.

**Feature.** Feature model; stats/power.py

**Method.** Test: three design sizes against the analytic power of the t-test.

**Acceptance criteria.**

- power within ±0.07 of the analytic power of the design
- effect estimates unbiased (bias < 10% of the effect)

*kind: validation; risk class A; milestone M5; goals G4*

## VV-STAT-05: Batch adjustment works

**Requirement.** With a site effect partly confounded with the groups, the site-adjusted estimate shall be unbiased and the unadjusted one shall show the planted bias.

**Feature.** Design matrices with batch terms

**Method.** Test: site effect 0.3, confounding 0.6, effect 0.2; stat_reps studies.

**Acceptance criteria.**

- adjusted for site, the estimate is unbiased (bias < 10% of the effect)
- unadjusted, the estimate shows the planted confounding bias

*kind: validation; risk class A; milestone M5; goals G4*

## VV-STAT-06: FDR is controlled

**Requirement.** Benjamini–Hochberg shall keep the false discovery rate at its level.

**Feature.** Multiple testing (stats/multiple.py)

**Method.** Test: stat_fdr_reps studies of 50 tests, 10 non-null.

**Acceptance criteria.**

- Benjamini–Hochberg at q = 0.05 keeps the false discovery rate

*kind: validation; risk class A; milestone M5; goals G4*

## VV-STAT-07: Models agree with reference implementations

**Requirement.** The models shall give the same results as the standard R implementations.

**Feature.** propeller vs limma; mixed model vs lme4; Dirichlet-multinomial vs dirmult

**Method.** Test: fixtures fitted by R 4.3 (scripts/make_stats_fixtures.py). The Bayesian model, which has no same-prior reference available, is checked for agreement between independent chains.

**Acceptance criteria.**

- propeller agrees with limma (lmFit, eBayes): estimates, p-values and the variance prior
- the mixed model agrees with lme4 (REML): fixed effect and its standard error
- the Dirichlet-multinomial fit agrees with dirmult (α, log-likelihood)
- Bayesian posterior means from independent chains agree within Monte Carlo error

*kind: verification; risk class A; milestone M5; goals G4*

## VV-STAT-08: Model problems are reported

**Requirement.** Singular fits, non-convergence, sampler problems and too few units shall produce warnings.

**Feature.** Warnings in the models and the analysis

**Method.** Test: one planted case of each.

**Acceptance criteria.**

- every planted model problem produces a warning

*kind: verification; risk class B; milestone M5; goals G4*

## VV-STAT-09: The composition models are compared correctly

**Requirement.** The agreement view shall show each model's estimate as fitted and flag exactly the cell types where the models disagree on direction or significance.

**Feature.** Model agreement view (stats/agreement.py)

**Method.** Test: the three models on one study; planted disagreements.

**Acceptance criteria.**

- the agreement view shows each model's estimate exactly as fitted
- exactly the planted disagreements are flagged (direction: B; significance: C)

*kind: verification; risk class B; milestone M5; goals G4*

## VV-PIPE-03: The full chain recovers the truth

**Requirement.** From images to cell types, the pipeline shall find the objects and type them accurately.

**Feature.** ibif-napari adapter with a vtea-core phenotype tree; engine

**Method.** Test: rendered multiplex images (cell types drawn from donor proportions) through threshold + watershed, cells, measurements and phenotype rules.

**Acceptance criteria.**

- objects found per dataset within 10% of the truth
- every cell type's proportion within 0.05 of the truth

*kind: validation; risk class A; milestone M5; goals G3, G4*

## VV-INT-01: Cell type mapping is applied exactly

**Requirement.** Every object's label shall be mapped to the atlas hierarchy exactly as the mapping table says, and every unmapped label shall be listed with its reason.

**Feature.** integrate.hierarchy (Hierarchy, build_mappings, apply); labels.csv

**Method.** Test: tier S3 of the synthetic atlas (snRNA-seq subtype, coarse and artefact labels; imaging phenotypes); each object's label read from the raw files and mapped with a plain dictionary.

**Acceptance criteria.**

- every object's atlas type equals the mapping table (100%)
- labels.csv counts every (source, label) of every dataset exactly
- unmapped labels are listed with their reasons
- a coarse label maps to the parent node, and subtypes to one atlas type
- a node without a valid CL term, and an unmapped label without a reason, are refused

*kind: verification; risk class A; milestone M6; goals G5*

## VV-INT-02: The donor × modality table is correct

**Requirement.** Every value of the donor × modality table shall equal an independent calculation, and a missing modality shall be NA, never 0.

**Feature.** integrate.run (Integrations.tables): donor_table.csv, missingness.csv

**Method.** Test: the table recomputed from the raw object files (csv module, anndata) and the truth's dataset list.

**Acceptance criteria.**

- every cell equals the independent calculation
- a missing modality is NA, never 0
- missingness.csv says why: no dataset, or excluded (QC)

*kind: verification; risk class A; milestone M6; goals G5*

## VV-INT-03: Concordance recovers planted agreement and bias

**Requirement.** Cross-modal concordance shall recover the planted dissociation bias and the expected agreement.

**Feature.** integrate.concordance (Lin's CCC, Bland–Altman)

**Method.** Test: tier S3 with planted per-type dissociation efficiencies; the planted bias per node from the truth's expected proportions; the expected CCC from the truth with each donor's sampling variance, checked against the mean CCC over replicate draws.

**Acceptance criteria.**

- estimated Bland–Altman bias within 0.02 of the planted dissociation bias, every node
- the direction of every planted bias of at least 0.01 is recovered
- CCC within 0.05 of its expected value (mean over replicate draws), every node

*kind: validation; risk class A; milestone M6; goals G5*

## VV-INT-04: Hierarchy coarsening is consistent

**Requirement.** Proportions at a parent node shall equal the sum of its children's, for every donor and modality.

**Feature.** integrate.run (proportions at every depth)

**Method.** Test: proportions.csv summed over children at every depth; the truth's expected proportions likewise.

**Acceptance criteria.**

- proportions (and counts) at a parent equal the sums of its children's, for every donor and modality
- the truth's expected snRNA-seq proportions coarsen the same way

*kind: verification; risk class A; milestone M6; goals G5*

## VV-GUI-01: Each GUI section calls the same API as the CLI

**Requirement.** What each GUI section shows after an action shall be what the corresponding service call returns.

**Feature.** gui.sections and gui.viewmodels on service.LocalService

**Method.** Test: the Qt widgets offscreen on the demo store (metaatlas-vv demo); each action's displayed data compared with a direct service call.

**Acceptance criteria.**

- every GUI action shows what the corresponding service call returns
- every section was exercised

*kind: verification; risk class B; milestone M7; goals G2*

## VV-GUI-02: Drill-down opens the right data

**Requirement.** Clicking a donor point shall open exactly that donor's datasets; Open in IBIF napari shows the dataset with its objects and cell types at the right voxel size.

**Feature.** gui.widgets.PlotView picks; ResultsVM.drill_down; gui.napari_bridge

**Method.** Test: every bar of the composition plot clicked; a dataset opened from the drill-down; the napari bridge on a recording viewer; the coverage grid clicked.

**Acceptance criteria.**

- clicking a donor's point lists exactly that donor's datasets in the run
- double-clicking a dataset opens it in Datasets
- Open in IBIF napari shows the dataset's objects with their cell types, at the right voxel size
- clicking a donor on the coverage grid shows that donor's datasets in the tree

*kind: verification; risk class A; milestone M7; goals G2*

## VV-GUI-03: Journeys J1 to J7 work end to end

**Requirement.** The user journeys of PLAN §2 shall be possible through the GUI.

**Feature.** the GUI sections

**Method.** Test: J1 to J7 scripted through the widgets on the demo store (explore, cohort, import a pipeline, design and run an experiment, inspect, integrate, export).

**Acceptance criteria.**

- journeys J1 to J7 complete with the expected outputs

*kind: validation; risk class B; milestone M7; goals G2*

## VV-GUI-04: Every finished GUI section keeps its web path (D1)

**Requirement.** Each finished section shall work through the REST API as in-process, draw its plots from plot specifications, keep its view-models free of Qt, and have a web-readiness note.

**Feature.** service (endpoints, LocalService, RestService), server (FastAPI), gui.plotspec, gui/web/*.md

**Method.** Test: contract cases for every endpoint (in-process vs REST); a real local server; an import check in a fresh interpreter; every plot drawn by the GUI validated.

**Acceptance criteria.**

- view-models, plot specifications and the service import no Qt module
- every endpoint is in the OpenAPI schema
- every endpoint has a contract test
- each action gives identical results in-process and through the REST API
- the desktop service works against a local server (metaatlas serve)
- every plot is drawn from a valid plot specification (Vega-Lite subset)
- every finished section has its web-readiness note

*kind: verification; risk class B; milestone M7; goals G2*

## VV-XEN-01: Xenium bundles are read exactly

**Requirement.** The Xenium adapter shall read every cell, centroid, area, QC count, cell type and count of a standard Xenium Onboard Analysis bundle, in both the older (CSV, Matrix Market) and newer (parquet, HDF5) layouts.

**Feature.** io.xenium (Bundle, XeniumAdapter); expression.ExpressionStore

**Method.** Test: tier S4 of the synthetic atlas (Xenium v1 and 5K panels, both layouts); each bundle read again with pyarrow, h5py, gzip and scipy only.

**Acceptance criteria.**

- every cell, position, area, QC count and cell type equals an independent read of the bundle
- the expression store holds exactly the bundle's matrix and features, in the object table's order
- both layouts and both panel families are read

*kind: verification; risk class A; milestone E1; goals G1, G5*

## VV-XEN-02: The expression store gives exact gene counts and pseudobulk

**Requirement.** Gene queries and pseudobulk sums from the expression store shall equal sums of the raw matrices.

**Feature.** expression.ExpressionStore (genes, pseudobulk)

**Method.** Test: tier S4; five random genes per dataset, and donor × cell type pseudobulk of shared genes, against NumPy on an independent read.

**Acceptance criteria.**

- gene queries equal the bundle's columns exactly
- pseudobulk counts, cell numbers and library sizes equal NumPy sums of the bundles

*kind: verification; risk class A; milestone E1; goals G4, G5*

## VV-XEN-03: Panels and releases are catalogued, and their errors caught

**Requirement.** The catalogue shall record each Xenium dataset's gene panel and atlas release, check panel genes against HGNC, and refuse a bundle that does not match its catalogue record.

**Feature.** catalog (Panel; dataset.panel, source_release); io.read_dataset (panel and pixel-size checks)

**Method.** Test: tier S4 with planted errors: an unknown gene symbol, a missing panel file, an unknown panel, the wrong panel, the wrong pixel size, and a folder that is not a bundle.

**Acceptance criteria.**

- each Xenium dataset records its panel and atlas release
- panels hold their genes with HGNC ids
- planted catalogue and bundle errors are each reported as the right issue

*kind: verification; risk class A; milestone E1; goals G1, G7*

## VV-XEN-04: Xenium QC flags poor sections

**Requirement.** Xenium QC shall fail sections with too few transcripts, too many control-probe or codeword counts, too few assigned or high-quality transcripts, and pass sections without these faults.

**Feature.** io.xenium.qc; metaatlas xenium qc

**Method.** Test: tier S4, one section planted poor (20× controls, 5× fewer counts, low quality, 60% unassigned).

**Acceptance criteria.**

- planted poor sections fail Xenium QC, with reasons
- clean sections pass

*kind: validation; risk class B; milestone E1; goals G4, G7*

## VV-XEN-05: The pseudobulk model is exact, calibrated and finds planted effects

**Requirement.** The pseudobulk models for counts (voom and nb-ql) shall agree with limma and edgeR, hold their type I error, and find a planted effect in an experiment on tier S4.

**Feature.** stats.pseudobulk (tmm, voom_limma, nb_ql, fit); experiment outcome `expression`

**Method.** Test: three fixtures fitted by R (scripts/make_pseudobulk_fixtures.py: two groups with a covariate, a contrast of two non-reference groups, sparse counts with zeros and Poisson genes); simulated studies (stats.simulate.pseudobulk) with no, balanced and one-sided effects at 4 and 8 units per group; an AKI vs REF experiment on tier S4 with both methods.

**Acceptance criteria.**

- TMM normalisation factors agree with edgeR's calcNormFactors
- voom agrees with limma (voom, lmFit, eBayes): fold changes, t, p-values and the variance prior
- nb-ql agrees with edgeR (glmQLFit legacy, glmQLFTest): coefficients, p-values, prior, Poisson bound and infinite fold changes
- the common dispersion agrees with edgeR's estimateGLMCommonDisp (Cox–Reid)
- type I error at α = 0.05 is calibrated (null genes; no effects, or balanced effects)
- power for a log fold change of 1 with 8 units per group
- the planted HAVCR1 ×3 in PT (AKI) is found (q < 0.05) and its 95% interval covers the truth, by both methods
- on tier S4 the other genes (all null) are rejected at the nominal rate

*kind: validation; risk class A; milestone E1; goals G4, G5*

## VV-XEN-06: Xenium composition and concordance recover the truth

**Requirement.** Xenium datasets shall enter the integration like any modality: their donor proportions recover the truth, they are compared with snRNA-seq and imaging on the donors both have, their known biases are stated, and the panel family is available as a batch key.

**Feature.** integrate (Xenium labels via mappings; concordance; modality notes); catalog.datasets (`panel.*`)

**Method.** Test: tiers S3 and S4 integrated with imaging; Xenium proportions against truth/donors.csv; an experiment with batch panel.family.

**Acceptance criteria.**

- Xenium cell type proportions per donor recover the truth within sampling error
- Xenium proportions agree with the truth (Lin's CCC over donors and types)
- Xenium enters the donor table and concordance with snRNA-seq and imaging, on the donors both have
- the report states Xenium's known biases (panel, segmentation, section thickness, panel families)
- the panel family is a batch key: each unit's design row has its panel's family, and confounding is checked

*kind: validation; risk class A; milestone E1; goals G5*

## VV-XEN-08: Data releases are tracked: re-processed and dropped runs

**Requirement.** Importing a newer data release shall give re-processed runs new record versions and leave the others unchanged, report runs the release dropped (retiring them on request), and the release diff shall list exactly what changed, per dataset. Experiments shall state the data releases they used.

**Feature.** catalog (import_manifest retire_missing, diff, dataset_diff); io.xenium.summary; run.json data_releases

**Method.** Test: tier S4 imported and frozen as r1, then a synthetic release v22 (vv.synth.xenium.new_release) with one run re-processed (newer software, fewer cells, merged clusters) and one run dropped, imported over it.

**Acceptance criteria.**

- a plain import reports the dropped run and keeps it
- with --retire-missing the dropped run (and its file) is retired, its history kept
- the re-processed run's records get a new version; every other record keeps its version
- the release diff lists exactly the change
- the dataset diff names what changed: release, software, cell count and annotation, and the removed run
- release r1 is unchanged by the new release
- re-ingesting reads only the re-processed run again, with its new cells
- an experiment records the data releases of the datasets it used

*kind: verification; risk class A; milestone E1; goals G1, G6*

## VV-XEN-11: RNA and protein of the same gene agree across donors

**Requirement.** For a gene measured as RNA (Xenium) and as protein (imaging), donors with more RNA in a cell type shall be found to have more protein, and nothing shall be found when donors are mismatched.

**Feature.** integrate.rna_protein (spec `rna_protein`)

**Method.** Test: tier S4 shares the imaging truth's donor effect for the marker genes (LRP2, PECAM1, NPHS1, CD68, CD3E); one integration with rna_protein: xenium vs imaging; a permutation of donors as negative control.

**Acceptance criteria.**

- for each marker in its own cell type (≥ 8 donors), RNA and protein are associated across donors, with an adjusted log–log slope (within cohorts, the gene left out of its own library, corrected for the protein means' sampling noise) consistent with 1
- with the donors shuffled, the association disappears
- donors measured in only one modality are counted, not used

*kind: validation; risk class B; milestone E1; goals G5*

## VV-XEN-12: The GUI's Xenium views show exactly the data

**Requirement.** The Datasets section's QC and Spatial views (through the service) shall show each Xenium cell once at its position, its cell type or a gene's exact counts, bins that keep every cell, and the QC as computed, and refuse what a dataset does not have.

**Feature.** service (dataset_qc, dataset_genes, dataset_spatial); gui.plotspec.spatial; DatasetsVM / DatasetsSection

**Method.** Test: tier S4 through LocalService, against the object tables, the expression store and io.xenium.qc. The endpoints' contract cases (in-process against REST) are part of VV-GUI-04.

**Acceptance criteria.**

- the spatial view shows every cell once, at its object table position, with its cell type
- colouring by a gene shows exactly the expression store's counts
- binned views keep every cell, with each bin's mean value or most common type
- the QC view equals Xenium QC (status, reasons, every metric)
- a gene off the panel, and QC or genes of a non-Xenium dataset, are refused with a reason
- every spatial view is a valid plot specification

*kind: verification; risk class B; milestone E1; goals G2*

## VV-XEN-10: Mixed panels give missing values, never zeros

**Requirement.** A gene that a dataset's panel does not measure shall be missing (NA), never 0, in gene queries and pooled counts, so v1 and 5K sections can be pooled.

**Feature.** expression.ExpressionStore; catalog panels

**Method.** Test: tier S4 (v1 and 5K panels sharing marker genes and half of v1's other genes); cohort pseudobulk.

**Acceptance criteria.**

- the shared-gene set equals the panels' intersection
- a gene off a dataset's panel reads as missing (NA), never 0
- pooled counts of a gene on one panel family use only the datasets that measure it, and are NA where none do
- an experiment on a gene of one panel family uses only the units whose panel holds it, and says how many it left out

*kind: verification; risk class A; milestone E1; goals G4, G5*

## VV-VIZ-01: Every single-cell view's data equal an independent calculation

**Requirement.** The embedding, dot plot, heat map, violin and QC views shall show exactly what the files hold.

**Feature.** service (dataset_embedding, dotplot, heatmap, violin, dataset_qc); metaatlas.views

**Method.** Test: tier S3 (snRNA-seq with a planted UMAP, PCA and doublet score) through LocalService, against anndata and NumPy on the .h5ad files.

**Acceptance criteria.**

- the embedding view shows the file's embedding and labels, cell for cell
- dot plot fractions and means equal NumPy on the files
- heat map donor values (pseudobulk log2 CPM) and violin donor means equal NumPy
- QC histograms equal NumPy's histograms of the file's QC columns

*kind: verification; risk class A; milestone E2; goals G2*

## VV-VIZ-02: Binning keeps every point

**Requirement.** Binned views shall keep every cell, give each bin its cells' value, and a clicked bin shall list exactly its cells.

**Feature.** metaatlas.views (points_or_bins, bin_members); /datasets/{id}/bin

**Method.** Test: tier S3 embeddings binned on 15 × 15 and 10 × 10 grids, against an independent floor of the coordinates.

**Acceptance criteria.**

- bin counts sum to the number of cells
- a clicked bin lists exactly its cells
- a binned gene view gives each bin its cells' mean count

*kind: verification; risk class A; milestone E2; goals G2*

## VV-VIZ-03: Spots are drawn at the right place and size over the image

**Requirement.** Visium spots shall be read in µm from either Space Ranger layout and drawn, in the spot map and in IBIF napari, on the image pixel Space Ranger gives them, at their 55 µm diameter.

**Feature.** io.visium (VisiumAdapter, geometry); service (dataset_spots, dataset_image); gui.plotspec.spot_map; gui.mplrender; gui.napari_bridge

**Method.** Test: tier S3b (Space Ranger outputs over the synthetic donors, both position file layouts, hires and lowres images of a synthetic H&E with every nucleus drawn) through LocalService, against the generator's truth and h5py on the matrices; the napari layers through a recording viewer.

**Acceptance criteria.**

- every spot under tissue is read, from both position file layouts (Space Ranger 1.x and ≥ 2)
- spot centres on the hires image are within 1 image pixel of Space Ranger's (pixel × scalef)
- and on the lowres image
- positions in µm are the planted positions
- the spot diameter is within 2 % of 55 µm
- the spot map draws every spot at that diameter (µm) over the image at its extent
- IBIF napari: spots fall on their image pixel (within 1 px) and are 55 µm across (within 2 %)
- the image is registered: nuclei darkness under a spot follows its cells (median Spearman), and half a spot spacing off it does not
- gene colours are the matrix's counts (h5py)

*kind: verification; risk class A; milestone E2; goals G2*

## VV-VIZ-04: Deconvolution results are imported and mapped exactly

**Requirement.** A deconvolution table shall be checked at import, stored with its method and reference, mapped onto the hierarchy, and summed per donor exactly; unmapped types shall be listed, never folded into another type.

**Feature.** metaatlas.deconvolution (DeconvolutionStore, spot_nodes); integrate.run (deconvolution:); metaatlas deconvolution import

**Method.** Test: tier S3b's perfect tables for every Visium dataset; a table with an unknown and a background column; four invalid tables; an abundance table (cells per spot), against an independent pandas sum of the files.

**Acceptance criteria.**

- every table imports, and every spot's proportions sum to 1
- donor sums (spot-equivalents) equal an independent sum of the files
- unmapped type columns are listed with the reason, and left out of the proportions
- invalid tables are refused
- abundance tables are recognised, and their proportions are the rows over their totals

*kind: verification; risk class A; milestone E2; goals G2, G4*

## VV-VIZ-05: Spot-based proportions recover the truth

**Requirement.** Donor proportions from Visium deconvolution shall equal the truth with a perfect table, and concordance shall recover a known deconvolution bias.

**Feature.** integrate.run (deconvolution:); integrate.concordance

**Method.** Test: tier S3b; the perfect table (each spot's true composition) and the noisy one (Podocyte × 0.5, Macrophage × 1.3, renormalised, Dirichlet noise); the planted bias is the donor mean of the biased composition minus the true one.

**Acceptance criteria.**

- with the perfect table, every donor's proportions are the truth
- with the noisy table, concordance recovers the planted bias of every type
- the biased types are flagged: the bias CI excludes 0 for Podocyte and Macrophage

*kind: validation; risk class A; milestone E2; goals G2, G4*

## VV-VIZ-11: Spatial statistics over spots are exact, calibrated, and find planted structure

**Requirement.** Moran's I of genes and the neighbourhood enrichment between deconvolved types over Visium spots (E2.6) shall equal independent calculations, have calibrated z-scores where nothing is placed, recover the planted co-location of cell types, and run as experiment outcomes, through a web path.

**Feature.** stats.spot_spatial (weights, morans_i, enrichment); experiments (spatial source spots, autocorrelation); LocalService.dataset_spatial_stats

**Method.** Test: the catalogue of VV-NBH-13 (S3b sections in the niche tier's planted niches, perfect and noisy tables); a dense calculation of I; {viz11_perms} permutations per gene; {viz11_null} genes and {viz11_null_enrich} sections placed at random; the planted niche compositions; an experiment, AKI vs REF.

**Acceptance criteria.**

- Moran's I equals an independent dense calculation (every gene, every section)
- the analytic variance (randomisation) matches a permutation null
- Moran's z is calibrated for genes placed at random (rejections at 5 %)
- with one type per spot, soft enrichment is the hard statistic of stats.spatial
- enrichment z is calibrated where mixtures are placed at random (rejections at 5 %)
- with the noisy table, the mean enrichment between two types has the sign of their planted co-location
- spot enrichment and Moran's I run as experiment outcomes: unit values are the spot-weighted means of the datasets', and each is tested
- where a type's true share is spatially patterned, its marker gene's Moran z is shifted from the null (null: mean 0, 5 % significant)
- the views keep their web path: a declared endpoint with contract cases, valid specifications with drill-down, listed in the web note

*kind: validation; risk class A; milestone E2; goals G2, G4*

## VV-VIZ-08: Deconvolution references are built as specified, and versioned

**Requirement.** A reference built from the catalogue's single-cell datasets shall have every resolved cell in its type, signatures equal to an independent computation, coarsening of weak types into their parent as specified, and immutable versions.

**Feature.** references (ReferenceSpec, ReferenceRegistry.build)

**Method.** Test: tier S3b's matched scRNA-seq datasets (sub-type labels; some immune cells labelled only Immune), read independently from their .h5ad files; rebuilt with min_cells just above the T cell count and with min_donors above the donor count.

**Acceptance criteria.**

- the types are the hierarchy's leaves, with every resolved cell, and unresolved cells are counted
- signatures equal an independent computation (per-dataset library scaling, then type means)
- the cells files (MEX for R, h5ad for Python) hold the same cells, counts and labels
- a type below min_cells is merged with its siblings into the parent, which takes the unresolved cells
- min_donors coarsens likewise, up to the root at most
- a rebuild of the same content returns its version; other content gets the next; none is rewritten
- a selection without single-cell data is refused

*kind: verification; risk class A; milestone E2; goals G2, G4*

## VV-VIZ-09: Deconvolution runs as a pipeline step

**Requirement.** A deconvolution pipeline shall run through the engine on every Visium dataset, cache and store its results with their provenance, give an external method its documented inputs, and fail a dataset (storing nothing) when the method fails.

**Feature.** pipelines.deconvolve (DeconvolutionAdapter, nnls); engine (collect); deconvolution.DeconvolutionStore

**Method.** Test: tier S3b with the reference of VV-VIZ-08; the built-in nnls method against the truth; a stand-in external method that records its inputs and returns the truth, or fails as told. (The RCTD, cell2location and ENIGMA wrappers use the same contract; their dry runs are tested in tests/test_deconvolve.py.)

**Acceptance criteria.**

- a deconvolution pipeline runs on every Visium dataset, and stores each result with its provenance
- a rerun is taken from the cache, and the stored results are not rewritten
- nnls recovers the spots' compositions far better than no information
- nnls recovers each section's mean composition
- an external method is given every spot under tissue, its counts over the shared genes, and positions in µm
- its table comes back to the store as written
- the stored result records the method, settings, reference and pipeline
- a failing method, a stray barcode, a missing reference or program fail the dataset, with the reason, and store nothing
- an abundance table is stored as abundances

*kind: verification; risk class A; milestone E2; goals G2, G4*

## VV-VIZ-10: snRNA-seq and scRNA-seq references

**Requirement.** On spots whose cell types differ in nuclear against whole-cell RNA (known per type), deconvolution against an snRNA-seq reference shall show the planted bias, a scRNA-seq reference shall remove it within sampling error, and the comparison of the two shall recover the per-type difference (E2.10).

**Feature.** references (ReferenceRegistry.build, select datasets); pipelines.deconvolve.nnls; deconvolution.reference_agreement

**Method.** Test: tier S3b written with visium.NUCLEAR (matched snRNA-seq sets whose cells hold a known share of their RNA: PT 0.4 … Podocyte 1.0) beside its matched scRNA-seq sets; a reference built from each; every Visium section deconvolved against both (nnls); the expected snRNA-seq error computed spot by spot from the truth (true proportions / nuclear share, renormalised).

**Acceptance criteria.**

- both references cover the same leaf types, from their own datasets only
- the snRNA-seq reference shows the planted bias
- the scRNA-seq reference removes it
- the two-reference comparison recovers each type's relative nuclear share
- per spot, the scRNA-seq reference is closer to the truth

*kind: validation; risk class A; milestone E2; goals G2*

## VV-VIZ-12: Region summary

**Requirement.** A gene (pooled log1p CP10k) or a deconvolved type's proportion shall be shown per annotated region (UBERON) and donor, one value per donor and region, labelled with the region's term and the donor's cohort; datasets without the gene or the result are left out and named, never counted as 0.

**Feature.** views.region_summary; service POST /region-summary; plotspec.region_summary; GenesVM.region_summary

**Method.** Test: tier S3b's Visium sections, against an independent reading of the .h5 matrices (h5py) and of the perfect deconvolution tables; a selection with snRNA-seq datasets that have no counts.

**Acceptance criteria.**

- a gene's value per region and donor is pooled log1p CP10k (independent: h5py)
- each row carries its UBERON label and the donor's cohort
- a deconvolved type's value is its mean proportion over the spots
- datasets without the gene are named, never 0; a gene measured nowhere is refused
- a valid plot specification, with contract cases

*kind: verification; risk class B; milestone E2; goals G2*

## VV-VIZ-06: Every new view keeps its web path

**Requirement.** Each new view shall come through a declared endpoint with contract cases, as a valid plot specification, with the endpoint listed in its section's web-readiness note.

**Feature.** service.ENDPOINTS, service.contract; gui.plotspec; gui/web/*.md

**Method.** Test: the E2 endpoints' declarations and contract cases (run in-process against REST by VV-GUI-04), the specifications of every view on tier S3, and the notes.

**Acceptance criteria.**

- every new endpoint is declared and has contract cases (in-process against REST, run by VV-GUI-04)
- every view is a valid plot specification
- the web-readiness notes list every new endpoint

*kind: verification; risk class B; milestone E2; goals G2*

## VV-VIZ-07: Large data stay usable

**Requirement.** An embedding of 10⁶ cells shall be shown (binned) in under 3 s, and a gene read over 10⁶ cells in under 1 s.

**Feature.** expression.ExpressionStore (embedding, genes); metaatlas.views.points_or_bins

**Method.** Test: a synthetic store of {viz07_cells} cells × 30 genes (density 0.3) with a 2-D embedding; timed on the machine that runs the suite.

**Acceptance criteria.**

- the embedding of 10⁶ cells is binned in under 3 s
- a gene over 10⁶ cells is read in under 1 s
- and both are exact (every cell binned; the gene's counts)

*kind: verification; risk class B; milestone E2; goals G2*

## VV-NBH-01: Window compositions are exact

**Requirement.** Every window's composition shall be exactly the cells inside its disc or cylinder, and its covered fraction the share of its disc inside the tissue.

**Feature.** integrate.neighbourhoods (windows, disc_rect_area)

**Method.** Test: the niche tier (2D sections and 50 µm volumes); every window of the Visium lattice, of 10 µm slab stacks and with edges kept, against a brute-force count of every cell; edge coverage against a 1201² grid.

**Acceptance criteria.**

- every window's counts equal a brute-force count of the cells inside its disc / cylinder
- covered fractions of edge windows equal an independent grid estimate

*kind: verification; risk class A; milestone E3; goals G5*

## VV-NBH-02: Virtual spots match the Visium geometry

**Requirement.** Windows shall sit on Visium's hexagonal lattice at the set spacing, with the set diameter and slab thickness, and no off-by-one at the radius or the slab's ends.

**Feature.** integrate.neighbourhoods (hex_lattice, WindowSpec, windows)

**Method.** Test: a 1 mm lattice; planted probe cells exactly on the radius, 10⁻⁶ µm past it, and at a slab's ends.

**Acceptance criteria.**

- the lattice is Visium's: every interior centre has six neighbours at exactly the spacing
- a cell on the radius is in, one 1 µm × 10⁻⁶ past it is out; a slab holds [z_lo, z_hi)
- diameter, slab thickness and stacking are as set

*kind: verification; risk class A; milestone E3; goals G5*

## VV-NBH-03: Niche types are recovered from windows

**Requirement.** Clustering window compositions shall find the planted number of niche types and recover them close to the best any method can do with windows that size.

**Feature.** integrate.niches (define: transform, k-means, stability choice of k, multinomial mixture, joint definition)

**Method.** Test: the niche tier's lattice windows; windows wholly inside one planted niche scored by ARI against an oracle that knows the true compositions (multinomial likelihood). Visium spots join with E2's Visium step.

**Acceptance criteria.**

- the stability rule finds the planted number of niche types
- niches defined on 2D windows recover the planted niches, close to the best possible
- the joint definition (2D and 3D, modality as batch) recovers them on the 3D windows
- each niche records the share of its windows from each modality

*kind: validation; risk class A; milestone E3; goals G5*

## VV-NBH-04: Niches transfer to other modalities

**Requirement.** Niches defined in one modality shall be recognised in another's windows (by the niche mixture's posterior, or the nearest centroid), with a confidence, and windows unlike any niche shall be unassigned.

**Feature.** integrate.niches (assign)

**Method.** Test: niches defined on the 2D sections, transferred to the 50 µm volumes; accuracy on pure windows against the oracle; planted windows unlike any niche (only T cells; podocytes and fibroblasts).

**Acceptance criteria.**

- niches defined on 2D sections transfer to 3D volumes: windows wholly inside one niche get its type
- transferred windows carry a confidence in [0, 1]
- windows unlike any niche are unassigned, not forced; ordinary windows are not

*kind: validation; risk class A; milestone E3; goals G5*

## VV-NBH-05: Niche abundance agrees across modalities

**Requirement.** Each donor's niche proportions shall be recovered in each modality as closely as the windows allow, join the donor × modality table, and agree between modalities where no bias is planted.

**Feature.** integrate.niches (abundance, concordance); integrate.run (niches)

**Method.** Test: an integration of the niche tier (2D sections, 50 µm volumes) with a registered definition; each donor's proportions against the planted layout's, and against an oracle labelling of the same windows with the true compositions. The Visium half (spots, and a planted deconvolution bias) is VV-NBH-13.

**Acceptance criteria.**

- per niche and modality, each donor's niche proportions are recovered as closely as the best possible labelling of the same windows
- no niche is systematically over- or under-counted beyond what the windows themselves give
- concordance between two imaging modalities finds no bias where none is planted
- niche abundance joins the donor × modality table, citing its definition

*kind: validation; risk class A; milestone E3; goals G5*

## VV-NBH-13: Visium spots are neighbourhoods, and their deconvolution bias can be corrected

**Requirement.** Visium spots shall be niche windows with their deconvolved compositions, give each donor's niche proportions as closely as the spots allow, and the optional correction shall measure a planted deconvolution bias and remove most of its effect on niche abundance, reported beside the uncorrected results (the Visium half of VV-NBH-05).

**Feature.** integrate.spots (spot_windows, correction_factors, correct); integrate.run (niches: spots, correction)

**Method.** Test: the niche tier and tier S3b in one catalogue (S3b's sections follow the same donors' niche proportions); niches defined on the 2D windows, transferred to the spots through integrations with S3b's perfect and noisy tables; against the spots' true majority niches, an oracle labelling of their true cell counts, and the planted bias.

**Acceptance criteria.**

- every spot under tissue is a window at its position, its expected counts the deconvolved proportions × cells per spot
- with the perfect table, each donor's niche proportions from spots are as close to the spots' true majority niches as the best possible labelling
- the factors measured by concordance are the planted bias times the sections' own difference
- where no bias is planted, no factor is reported as supported (its donor-bootstrap interval holds 1)
- with the planted factors, the correction brings the spots' composition back to the perfect table's
- and the niche abundance with it
- results are reported with and without the correction (abundance, donor table, concordance), with the factors

*kind: validation; risk class A; milestone E3; goals G5*

## VV-NBH-07: Niche-level expression

**Requirement.** Niche pseudobulk (Visium) and niche protein profiles (imaging) shall run as experiment outcomes over an integration run's niches, find a gene planted as up in one niche in one cohort, and show no false niche effect (E3.7).

**Feature.** experiments.spec (Expression and Feature by: niche, NicheSource); experiments.aggregate (niche_run, niche_labels); stats.analyse (pseudobulk)

**Method.** Test: the catalogue of VV-NBH-13 and its integration run with the perfect table; S3b plants HAVCR1 ×3 in PT cells of the injury niche in AKI donors. A spot at a niche's border holds cells of both niches, so injured cells truly raise the gene in the spots of a neighbouring niche: 'no false effect' is tested on the spots inside a niche (`interior`), over all its tests together (Holm, 5 %). The quick atlas has one AKI donor with Visium, so the planted test is the single pre-specified one, at 5 %.

**Acceptance criteria.**

- the niche pseudobulk is each donor's spot counts summed under the run's niches
- the planted gene is up in its niche in its cohort
- no false niche effect: inside the other niches, and in the other cohort, the planted gene is not significant (Holm-adjusted; niches with at least 3 donors in each group)
- type I error under the null within its band
- niche protein profiles equal an independent calculation
- the experiment records the integration run whose niches it used

*kind: validation; risk class A; milestone E3; goals G5*

## VV-NBH-12: Gene programmes in niches

**Requirement.** Niches shall be defined from composition and gene-programme scores where a modality measures RNA: two niches of one composition that differ in a programme are found apart in Visium, merged into one composition-equivalent group in imaging and reported as such; a programme with too few of its genes measured is NA; programmes are versioned records (E3.3).

**Feature.** integrate.programmes (Programme, ProgrammeRegistry, scores); integrate.niches (define with programmes, adjust_for_composition, the programme split, equivalent_groups, assign); integrate.run (niches: programmes)

**Method.** Test: the niche tier and tier S3b written with visium.PROGRAMME (half the healthy-cortex patches an 'injured cortex' of the same composition whose PT cells express 20 programme genes ×4); a curated programme of those genes; niches defined jointly on the spots (with programme scores) and the 2D imaging windows, k as the planted compositions (4); against the spots' true niches (balanced accuracy over the split pair).

**Acceptance criteria.**

- a spot's score equals an independent calculation; too few genes measured gives NA
- programmes are versioned records
- with the programme, the composition niche holding both is split in two in Visium
- without it, they are not
- the other niches are found as before
- in imaging, the two are one composition-equivalent group, reported as such
- no other niche is grouped; Visium spots are never grouped
- in Visium, transfer keeps them apart
- abundance reports the group
- the definition records its programmes

*kind: validation; risk class A; milestone E3; goals G5*

## VV-NBH-10: Adjacent sections are registered and compared spot by spot

**Requirement.** A Visium section shall be compared spot by spot with the cells of an adjacent section of the same specimen: registered from the H&E and the cells' density when no transform is given (or through the given one), each spot's composition from the adjacent cells within sampling error of the deconvolution, and real differences between the sections visible (E3.11).

**Feature.** integrate.adjacent (register, spot_counts, compare); integrate.run (adjacent:); catalog (adjacent, adjacent_distance_um, adjacent_transform)

**Method.** Test: the niche tier and tier S3b with an adjacent multiplex-IF section per Visium section (vv.synth.adjacent: the same niche layout, rotation within ±20°, scale 0.97–1.03, shift within ±80 µm, a 6 µm warp, a changed disc; one section in five ships its affine); S3b's perfect table. The warp is not affine, so the registration is judged on the residual beyond it.

**Acceptance criteria.**

- every section with a transform file is mapped through it, unchanged
- registration: the residual beyond the planted warp is at most a spot radius / 3 on average, a spot radius / 2 in every section
- the reported registration uncertainty covers that residual
- per spot, the composition from the adjacent cells is as close to the deconvolution as with the cells' true positions (the sampling error)
- niche agreement per spot ≥ 85 % away from niche borders and the planted change
- the planted change shows: spots inside it disagree more than spots away from it
- edge spots: few spots well inside the adjacent tissue are flagged

*kind: validation; risk class A; milestone E3; goals G5*

## VV-NBH-14: User-defined distance limits for adjacent sections

**Requirement.** The study's limits on the distance between sections shall decide which pairs are compared spot by spot (within flag_um), compared with a warning (up to refuse_um) or not compared (beyond), and be recorded with every result; bad limits and bad catalogue links shall be refused.

**Feature.** integrate.spec.Adjacent; integrate.adjacent.status; integrate.run; catalog.models.Dataset; catalog.manifest.read_affine

**Method.** Test: the catalogue of VV-NBH-10, its sections 10, 40 and 150 µm apart; the default limits (20, 100 µm) and 50, 200 µm; bad limits, links and transform files.

**Acceptance criteria.**

- pairs within flag_um are compared, between flag_um and refuse_um compared and flagged, beyond refuse_um refused
- refused pairs have no per-spot or per-type results; the others have both
- flagged and refused pairs say why
- the limits used are recorded with the result
- the study's own limits are used
- bad limits and bad links are refused

*kind: verification; risk class A; milestone E3; goals G5*

## VV-NBH-09: The Neighbourhoods views keep their web path

**Requirement.** The Neighbourhoods views (niche composition, niche abundance per donor and modality, with and without the spot correction, niche maps over sections and the H&E, niche concordance, bias factors) shall come through a declared endpoint with contract cases, as valid plot specifications showing the run's tables unchanged, with drill-down from niche and donor, and the endpoint listed in the web-readiness note (E3.8).

**Feature.** service.LocalService.integration_niches; gui.plotspec (niche_composition, niche_abundance); gui.viewmodels.IntegrationVM; gui/web/integration.md

**Method.** Test: the noisy, corrected run of VV-NBH-13; every modality, one Visium and one imaging section.

**Acceptance criteria.**

- the endpoint is declared and has contract cases (in-process against REST, run by VV-GUI-04)
- every view is a valid plot specification (composition, abundance per modality, niche maps)
- abundance and maps show the run's tables unchanged (every modality, a Visium and an imaging section)
- results are shown with and without the correction, with the factors
- drill-down: a niche selects its composition, a donor opens its section's niche map, and a niche its concordance
- bad requests are refused with their status
- the web-readiness note lists the endpoint

*kind: verification; risk class B; milestone E3; goals G2*

## VV-NBH-06: Cohort differences in niches are found and calibrated

**Requirement.** A niche outcome shall run through an experiment, find the planted ×1.5 injury niche in AKI with the power the data allow, and reject at the nominal rate without an effect.

**Feature.** experiments (niche outcome); stats.analyse (composition models over niche counts)

**Method.** Test: the experiment on the niche tier; then {nbh06_reps} simulated studies per arm ({nbh06_donors} donors per group, a 1 mm 2D section each, of the planted process), with and without the effect, through windows and the definition; power against the same test on the cells' true niches (the oracle).

**Acceptance criteria.**

- a niche outcome runs through an experiment and every result cites the definition
- the experiment counts the same windows as the integration (both through the definition)
- the planted ×1.5 injury niche in AKI is detected with the power the truth allows
- without a planted effect, niche tests reject at the nominal rate

*kind: validation; risk class A; milestone E3; goals G4*

## VV-NBH-08: Niche versions and provenance

**Requirement.** Niche definitions shall be versioned records: the same content keeps its version, a change gets the next, every result names the version it used, and earlier versions stay reproducible.

**Feature.** integrate.niches (NicheRegistry, NicheDefinition.ref)

**Method.** Test: a definition registered twice, then renamed; assignments from each version.

**Acceptance criteria.**

- the same definition registers as the same version; a renamed one as the next
- every result names its definition version
- an earlier version stays reproducible after a new one is registered

*kind: verification; risk class A; milestone E3; goals G6*

## VV-NBH-11: Slab thickness

**Requirement.** For 50 µm volumes, windows through the whole volume and through a 10 µm slab shall both recover the composition, and the gain in rare cells from thickness shall be what the density predicts.

**Feature.** integrate.neighbourhoods (slab: whole / single / stack)

**Method.** Test: the niche tier's volumes; composition against the truth; the share of pure healthy-cortex windows holding a T cell (1 % of that niche) against the Poisson expectation for each thickness.

**Acceptance criteria.**

- both the whole volume and a 10 µm slab recover each section's cell type composition
- rare types are found more often in thicker windows, as the planted density predicts

*kind: validation; risk class B; milestone E3; goals G5*

## VV-UNS-01: Reduction, integration and clustering are computed exactly

**Requirement.** PCA, Harmony and Leiden shall equal their reference implementations on the same input and seed, and the same spec, release and seed shall give identical results (E4.0–E4.2).

**Feature.** unsupervised.methods (pca, harmony, leiden); unsupervised.run (Analyses.run)

**Method.** Test: tier S5 (vv.synth.trajectories: 20 donors' snRNA-seq with planted site and dataset batch effects) analysed by the spec of vv.checks.unsupervised; the run's embedding against NumPy's SVD of the scaled variable genes, harmonypy called directly, leidenalg on the same graph; the analysis run again.

**Acceptance criteria.**

- PCA equals NumPy's SVD (signs aside)
- Harmony equals harmonypy
- Leiden equals leidenalg
- a rerun is identical

*kind: verification; risk class A; milestone E4; goals G6*

## VV-UNS-02: Integration removes batch and keeps biology

**Requirement.** Integration shall mix the batches as well as a batch-free control does, keep the planted types apart as well as that control, and flag a run that merges types (E4.2).

**Feature.** unsupervised.methods (harmony, lisi, kbet, label_conservation); unsupervised.run (quality.json)

**Method.** Test: S5 with its batch effects (Harmony on site) against the same nuclei written without them (trajectories.add(batch=False), no integration); an extra integration on a key that follows PT vs endothelium, which merges them.

**Acceptance criteria.**

- site iLISI after Harmony reaches the control's
- kBET after Harmony reaches the control's
- without integration the sites are not mixed
- cLISI of the planted populations within 0.05 of the control
- silhouette within 0.05 of the control
- the run is not flagged as over-corrected
- a run merging two types is flagged

*kind: validation; risk class A; milestone E4; goals G5*

## VV-UNS-03: Clusters recover the planted types and states

**Requirement.** The chosen clustering shall recover the planted populations, including a sub-type the hierarchy lacks (E4.3), in every technology's feature space (E4.1).

**Feature.** unsupervised.run (Leiden per resolution, the chosen resolution; k-means from vtea-core); unsupervised.features (RNA, Xenium per cell area, imaging markers by HGNC target)

**Method.** Test: S5; the chosen clusters against the planted types, with the myofibroblasts (labelled Fibroblast) and the artefact as their own populations; S5's Xenium sections (v1, 5K, both on shared genes) and 3D cytometry (site panels, one marker on one site's panel only).

**Acceptance criteria.**

- ARI ≥ 0.85 (snRNA-seq, Xenium 5K)
- every cluster mostly one population
- the myofibroblasts are their own cluster
- ARI ≥ 0.75 (Xenium v1, Xenium across panels, imaging with Leiden and with k-means)
- a marker on some panels only is left out and listed

*kind: validation; risk class A; milestone E4; goals G5*

## VV-UNS-04: Artefact and unstable clusters are flagged

**Requirement.** A cluster dominated by one donor or dataset shall be flagged, and every resolution's stability across seeds and with donors left out reported (E4.3).

**Feature.** unsupervised.methods (dominated, stability); unsupervised.run (quality.json flags, resolutions)

**Method.** Test: S5's planted artefact (8 % of one AKI donor's nuclei, stressed, labelled PT).

**Acceptance criteria.**

- the artefact is one cluster
- it is flagged as one donor's
- no planted type is flagged
- the chosen resolution reaches ARI ≥ 0.9 across seeds and with donors left out
- stability is reported for every resolution

*kind: validation; risk class A; milestone E4; goals G4*

## VV-UNS-05: Trajectories recover pseudotime and branches

**Requirement.** A trajectory between user-defined states shall order the cells by the planted position and assign cells past a branch point to the right branch (E4.4, E4.6), in snRNA-seq, Xenium and imaging. R Slingshot fixtures follow.

**Feature.** unsupervised.states (marker rules within labels); unsupervised.run (_trajectory: diffusion map, k-means, Slingshot from vtea-core, or diffusion pseudotime)

**Method.** Test: S5's branching PT lineage (healthy → injured → repaired or failed; Slingshot) and linear endothelial lineage (resting → activated; diffusion pseudotime), between states written as marker rules.

**Acceptance criteria.**

- PT: at least 99 % of nuclei are given a pseudotime
- PT: Spearman ≥ 0.9 with the planted position
- each declared end has its own lineage
- branch assignment ≥ 90 % correct past the branch point
- endothelium: Spearman ≥ 0.9
- Xenium and imaging: Spearman ≥ 0.8 (both lineages), branch assignment ≥ 90 %

*kind: validation; risk class A; milestone E4; goals G5*

## VV-UNS-06: Cohort tests along trajectories are calibrated and powered

**Requirement.** Cohorts shall be compared along trajectories and over clusters with the donor as the unit: progression (mean pseudotime, shares of branches), cluster proportions and expression along pseudotime per donor, as experiment outcomes (E4.11).

**Feature.** experiments.spec (progression, clusters); experiments.aggregate (progression, clusters, analysis_run); experiments.aggregate (along_pseudotime, pseudotime_slopes); stats.analyse (unit-level OLS for progression and along-pseudotime slopes; composition models for clusters)

**Method.** Test: an experiment over S5 with progression outcomes on the PT and endothelial trajectories and a clusters outcome and expression along the PT repair lineage (SPP1 planted to rise along it in AKI donors only), AKI and CKD against REF; per-donor values against the planted donor positions (truth/s5_donors.csv); 1,000 permutations of the cohorts among REF and AKI donors.

**Acceptance criteria.**

- per-donor mean pseudotime follows the planted positions
- per-donor failed share follows the planted share
- the AKI shift is detected along both lineages
- the CKD excess of failed repair is detected
- the donor-level test holds its level under permutation
- a pooled-cell test is anticonservative
- cluster counts equal an independent count, and the analysis run is recorded
- along pseudotime: the planted interaction is found
- along pseudotime: other genes rarely significant
- along pseudotime: the slope test holds its level under permutation

*kind: validation; risk class A; milestone E4; goals G4*

## VV-UNS-08: Spatial domains, gradients and spot states are recovered

**Requirement.** Visium spots shall be given spatial domains as probabilities, from a mixture over the spots' transcriptomes with a prior that neighbours share a domain (smoothing, which can be turned off); each donor's expected spots per domain shall be a cohort comparison's outcome; a spatial gradient between two domains shall place each spot between them; and a deconvolution reference shall carry a single-cell trajectory's states, so each spot gets its states' fractions and mean pseudotime (E4.7).

**Feature.** unsupervised.domains (fit: diagonal Gaussians with a depth term, mean-field Potts prior; regress_depth; section_weights; gradient; calibration); unsupervised.run (_domains, domains.parquet); experiments.spec (clusters, of: domains); experiments.aggregate (expected spots per domain); references (states: a trajectory's pseudotime bins and lineages); pipelines.deconvolve (states mapped to their type); deconvolution.spot_states

**Method.** Test: S5's Visium sections (one per donor): cortex, glomeruli, an injured region growing with the donor's injury and a fibrotic band growing with the donor's failed repair, about 7 cells per spot, 15 % of spots at a tenth of the depth; PT's pseudotime falls from the injured region's centre; an experiment over them (AKI and CKD against REF); S5's snRNA-seq analysed with its PT trajectory and built into a reference with PT split into 4 pseudotime bins and, past 0.5, by lineage; every section deconvolved against it (nnls).

**Acceptance criteria.**

- ARI ≥ 0.75 of the most likely domain, each region its own domain
- the fit reaches the optimum the same model finds from the planted regions
- smoothing raises the noisy spots' ARI; smoothing 0 is the plain mixture
- expected calibration error ≤ 0.10; confident spots inside regions ≥ 95 % right
- per-donor injured and fibrotic shares follow the planted shares (r ≥ 0.8)
- the experiment's counts are each donor's sums of probabilities, with the run recorded
- the cortex → injury gradient follows the spots' planted mean PT pseudotime (r ≥ 0.8, also on noisy spots)
- each spot's mean PT pseudotime from its state fractions follows the planted one (r ≥ 0.8)
- the failed lineage's share of PT over neighbourhoods follows the planted share (r ≥ 0.8)

*kind: validation; risk class A; milestone E4; goals G4, G5*

## VV-UNS-09: Technologies agree on donor progression

**Requirement.** One trajectory (PT repair), fitted in each technology on its own states, shall give each donor a progression (mean pseudotime; share past the branch point on each lineage) from snRNA-seq, Xenium and imaging cells and from Visium spot states; technology pairs shall be compared by Lin's CCC and Bland–Altman against the agreement expected under sampling; and the trajectory shall be summarised per donor and spatial region (E4.10).

**Feature.** unsupervised.progression (donor_progression, cells_progression, spots_progression, concordance, by_region); experiments.aggregate (progression)

**Method.** Test: S5 with every technology (donor positions shared); each run's PT trajectory and the Visium spots' state fractions; the technical variance beyond sampling from the truth; then imaging's donors shuffled.

**Acceptance criteria.**

- each technology's donor mean pseudotime: Pearson ≥ 0.80 with the planted donor positions (Visium: with the mean position of the PT cells planted in the donor's section)
- failed-lineage share of snRNA-seq, Xenium and imaging: Pearson ≥ 0.70 with the planted share
- failed-lineage share of Visium: Pearson ≥ 0.60 with the share in the donor's section
- with each technology's donor-level error: no pair disagrees (agree, or biased: same order, other level); mean pseudotime agrees
- imaging's donors shuffled: found to disagree
- injured-region PT further along than cortex PT in ≥ 80 % of donors

*kind: validation; risk class A; milestone E4; goals G4, G5*

## VV-UNS-10: Analyses are reproducible and traceable, and scale

**Requirement.** The same analysis spec, release and seed shall give identical results, and every run shall name its spec version and hash, release, seed, datasets (with their object tables' or counts' hashes) and software; with a sketch, the pipeline shall run on a stratified sketch and project every other cell (PCA, the integration shift, clusters and pseudotime by neighbours); 5×10⁶ cells of one technology shall be sketched and projected within the budget; a run shall be submittable to a local process or SLURM (GPU) with the same code (E4.0).

**Feature.** unsupervised.run (run.json; _project); unsupervised.sketch; unsupervised.submit; spec sketch, compute

**Method.** Test: S5's snRNA-seq analysis run twice; a sketch of a quarter of its nuclei run twice and compared with the full run and the truth; 5×10⁶ synthetic cells (8 types, 4 batches) sketched to 50 000 and projected.

**Acceptance criteria.**

- identical results twice; the run names version, hash, release, seed, hashed datasets, software
- sketch: every cell, identical twice, ARI ≥ 0.90 with the full run, ≥ 95 % in their population's cluster, projected pseudotime Spearman ≥ 0.85
- 5×10⁶ cells within 1200 s and 8 GB, ARI ≥ 0.90

*kind: verification; risk class A; milestone E4; goals G4, G5*

## VV-UNS-12: Trajectories work between any user-defined states

**Requirement.** Cell states shall be definable by marker rules, labels (a cell's own, or an annotation source's), clusters of the analysis and atlas hierarchy nodes (through a registered hierarchy version and its mappings); trajectories shall run between states defined any of these ways, and the same cells shall give the same results whichever way defines them (E4.15).

**Feature.** unsupervised.states (labels with source, node; members); unsupervised.run (_nodes, _annotations; run.json names the hierarchy); integrate.hierarchy (HierarchyRegistry, node_members); unsupervised.annotations

**Method.** Test: S5's snRNA-seq analysed with the PT and endothelial states as marker rules, as a curator's labels (an annotation source holding the rule states' cells), as hierarchy nodes mapped from those labels, and as clusters of a finer clustering mostly in each state.

**Acceptance criteria.**

- each of the four ways: PT Spearman ≥ 0.90 with ≥ 99 % of the PT cells given a pseudotime, branches ≥ 90 % right, endothelium Spearman ≥ 0.90
- rules, labels and nodes (the same cells): identical states and trajectories
- the node run names its hierarchy version

*kind: validation; risk class A; milestone E4; goals G4, G5*

## VV-UNS-13: Clusters propose the right new nodes

**Requirement.** An analysis' clusters shall be screened as candidate hierarchy nodes with an evidence pack (stability, donor and batch dominance, markers tested at donor level against the siblings, separation, donors and technologies, share of the parent); a proposal shall be accepted or rejected by a reviewer who is not its author, and acceptance shall make a new hierarchy version mapping the cluster to the node, which runs name (E4.16, E4.5).

**Feature.** unsupervised.proposals (evidence, candidates, propose, accept, suggest_cl); curation (ProposalRegistry); integrate.hierarchy (HierarchyRegistry.add_node); unsupervised.annotations (from_run)

**Method.** Test: S5's snRNA-seq analysis (planted myofibroblast sub-type and one donor's artefact) screened against S5's hierarchy; an unintegrated analysis for site-made clusters; the myofibroblast cluster proposed, accepted by its author (refused) and by a reviewer; a node state on the new version.

**Acceptance criteria.**

- myofibroblast cluster eligible under Fibroblast; artefact cluster not; no main-body cluster eligible
- unintegrated: clusters dominated by a site not eligible
- complete evidence pack; a Cell Ontology term suggested
- own acceptance refused; new version with the node and mapping; the proposal names it
- node state finds the cluster's cells (≥ 90 % planted myofibroblasts); the run names the version

*kind: validation; risk class A; milestone E4; goals G4, G5*

## VV-UNS-14: Only adjudicated markers are pooled

**Requirement.** An imaging marker shall be pooled across sites only with an accepted marker comparability record: a proposal with evidence (distributions after normalisation, the agreement of cell-type levels between sites, bridging samples where given), accepted or rejected by an adjudicator who is not its author; an analysis that requires records shall leave the other markers out and list them with the reason (E4.17).

**Feature.** unsupervised.comparability (evidence, propose, adjudicate, accepted, status); unsupervised.features (imaging_columns: allowed); spec features.comparability; curation

**Method.** Test: S5's imaging at two sites with a planted marker specific at one site only; a record proposed for every pooled marker; its author's adjudication; the others adjudicated by the evidence, one left undecided; an analysis requiring records and one not.

**Acceptance criteria.**

- the planted marker's evidence says not comparable; every other marker's says comparable
- the author cannot adjudicate their own record
- requiring records: exactly the accepted markers pooled; rejected and undecided listed as left out

*kind: verification; risk class A; milestone E4; goals G4, G5*

## VV-UNS-07: RNA and protein clusters are matched

**Requirement.** Each imaging (protein) cluster shall be matched to an RNA cluster from shared markers (by HGNC target), the cells' labels (through the hierarchy) and, on post-Xenium IF sections, the same cells, with a confidence and a flag where the links disagree (E4.9).

**Feature.** unsupervised.correspondence (marker_link, label_link, cell_link, combine, correspond); the S5 tier's post-Xenium IF sections (vv.synth.trajectories)

**Method.** Test: S5's post-Xenium IF sections and 3D cytometry, each against the Xenium and snRNA-seq runs; the post-IF objects link to their Xenium cells, 5 % to a neighbouring cell; then the links shuffled.

**Acceptance criteria.**

- every pairing: ≥ 95 % of the protein cells in a cluster matched to its planted type
- post-Xenium IF: the same cells alone ≥ 95 %
- different cells: shared markers alone ≥ 85 %, labels alone ≥ 95 %
- links shuffled: best same-cell score ≤ 0.3, below every real cluster's best
- pairs, matches (confidence, disagreement) and the runs written

*kind: validation; risk class A; milestone E4; goals G4, G5*

## VV-UNS-15: An atlas RNA reference labels Xenium cells by transfer

**Requirement.** snRNA-seq and Xenium shall be analysed in one embedding on their shared genes, with technology and panel family as batch; Xenium cells shall get the reference's labels by transfer, with a calibrated confidence, and cells of a type the reference lacks shall be flagged, not labelled (E4.8).

**Feature.** unsupervised.transfer (transfer: weighted kNN votes, the novelty score; leave_donor_out); unsupervised.spec (transfer); unsupervised.run (_transfer, transfer.parquet, the batch level for datasets without a key)

**Method.** Test: S5's snRNA-seq (labelled) and Xenium v1 and 5K sections, harmonised by panel family (snRNA-seq its own level) and site; then the same embedding with podocytes left out of the reference.

**Acceptance criteria.**

- labelled Xenium cells ≥ 95 % right, each panel family ≥ 90 %, ≥ 90 % labelled
- the confidence's expected calibration error ≤ 0.05; the reference's leave-one-donor-out accuracy reported
- cells of a type missing from the reference ≥ 85 % flagged novel; other cells ≤ 2 %
- the cells' table carries the transferred labels, and the run records the transfer

*kind: validation; risk class A; milestone E4; goals G4, G5*

## VV-UNS-11: The Analyses views keep their web path

**Requirement.** The Analyses views (the embedding coloured by cluster, donor, batch, gene, state or pseudotime; cluster stability, markers and flags; each donor's progression and a gene along pseudotime per cohort) shall come through declared endpoints with contract cases, as valid plot specifications showing the run unchanged, with drill-down, and the endpoints listed in the web-readiness note (E4.12).

**Feature.** service.LocalService (analyses, analysis_run, analysis_embedding, analysis_trajectory); gui.plotspec (stability, markers, progression, along_pseudotime); gui.viewmodels.AnalysesVM; gui.sections.AnalysesSection; gui/web/analyses.md

**Method.** Test: the S5 analysis run of VV-UNS-01 to 05; the embedding as points against embedding.npz and cells.parquet, LRP2 against log1p CP10k computed from the expression store, progression against the trajectory table.

**Acceptance criteria.**

- the endpoints are declared and have contract cases (in-process against REST, run by VV-GUI-04)
- the views show the run unchanged: embedding positions and clusters, a gene's log1p CP10k, each donor's mean pseudotime, cohort lines as the mean of their donors
- every view is a valid plot specification (stability, markers, embeddings, progression, gene along pseudotime)
- drill-down: a resolution recolours the embedding by its clusters, a cluster selects its markers, a donor point selects the donor
- bad requests are refused with their status
- the web-readiness note lists the endpoints

*kind: verification; risk class B; milestone E4; goals G2*
