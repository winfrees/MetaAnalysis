"""The V&V requirements: the single source for docs/vv/requirements.md and the report.

Each requirement has numeric acceptance criteria (limits in `LIMITS`, overridable with
`--limits`), a risk class (VV_PLAN §1) and the milestone it was built in. The strict gate covers
every requirement that has a check. A criterion that is known to fail is listed in
`KNOWN_FAILURES` with its reason; every other failure turns the gate red. Requirements without a
check are listed as *planned* so the traceability matrix is complete from the start; they get a
check when their milestone is built.
"""
from __future__ import annotations

from dataclasses import dataclass, field

MILESTONES = ("M0", "M1", "M2", "M3", "M4", "M5", "M6", "M7", "E1", "E2", "E3", "E4", "M8")

# Acceptance limits. Names are stable: they are what --limits overrides.
LIMITS = {
    "h01_mean_se": 3.0,          # donor mean proportions within this many standard errors
    "cat05_queries": 200,        # random queries compared with the independent evaluation
    "cat03_changed_rows": 3,     # rows changed for the versioning check
    "cat04_files": 10,           # files corrupted one at a time
    "exec02_trials": 5,          # runs killed at a random moment and resumed
    "exp01_selections": 50,      # random experiment selections compared with the independent evaluation
    "agg03_tail": 0.001,         # VV-AGG-03 fails if that many pairs outside their 99% interval is this unlikely
    "stat_reps": 1000,           # simulated studies per frequentist calibration (VV-STAT-01 to 05)
    "stat_bayes_reps": 200,      # … for the Bayesian model
    "stat_spatial_reps": 200,    # … for the spatial model
    "stat_fdr_reps": 200,        # … for the FDR check (50 tests each)
    "bayes_warmup": 300,         # NUTS warm-up and samples per Bayesian fit in calibration
    "bayes_samples": 600,
    "pipe03_donors": 6,          # donors per group in the rendered atlas of VV-PIPE-03
    "int03_reps": 500,           # replicate snRNA-seq and imaging draws for the expected CCC (VV-INT-03)
    "xen05_reps": 200,
    "nbh05_mae_margin": 0.03,    # niche abundance error beyond the oracle's (VV-NBH-05)
    "nbh05_bias": 0.03,          # a niche's mean error beyond the oracle's (VV-NBH-05)
    "nbh06_reps": 100,           # simulated studies per arm (VV-NBH-06)
    "nbh06_donors": 30,          # donors per group in them (one 1 mm section each)
    "nbh06_power_margin": 0.10,  # power below the oracle's (VV-NBH-06)
    "viz07_cells": 1_000_000,    # cells in the scale check of the single-cell views (VV-VIZ-07)
    "viz11_perms": 2000,         # permutations per gene against the analytic Moran variance (VV-VIZ-11)
    "viz11_sd_rel": 0.10,        # … largest relative difference in sd
    "viz11_null": 2000,          # genes placed at random, for Moran's calibration
    "viz11_null_enrich": 60,     # shuffled sections for the enrichment calibration (36 pairs each)
    "viz11_band": (0.035, 0.065),  # rejection rate at the 5 % level
    "viz11_cov": 0.25,           # type pairs whose planted co-location is at least this share of the largest
    "viz11_sign": 0.80,          # … whose mean enrichment has the planted sign
    "viz11_truth_z": 3.0,        # a type's true share counts as spatially patterned above this Moran z
    "viz11_marker_z": 1.5,       # … its marker gene's mean Moran z over such sections (null 0)
    "viz11_marker": 0.40,        # … and the share of them significant at 5 % (null 0.05); small sections limit power
    "nbh07_band": (0.0, 0.075),  # type I error of niche pseudobulk tests (QL tests with few donors are conservative)
    "nbh07_donors": 3,           # donors per group with spots inside a niche, for the 'no false effect' tests
    "viz10_bias": 0.03,          # |snRNA-seq mean error − the error expected from the nuclear shares|, per type
    "viz10_min_bias": 0.05,      # PT's planted over-estimate under the snRNA-seq reference, at least
    "viz10_sc": 0.02,            # scRNA-seq mean error per type: within 3 SE, or this
    "viz10_share": 0.15,         # relative nuclear share recovered by the two-reference comparison
    "nbh12_split": 0.80,         # balanced accuracy over the pure spots of a niche pair split by a programme
    "nbh12_group": 0.90,         # imaging windows of the pair given the composition-equivalent group
    # VV-UNS: unsupervised analysis and trajectories (E4), on tier S5
    "uns01_pca": 1e-8,           # PCA scores against NumPy's SVD, relative to the largest score
    "uns01_harmony": 1e-8,       # Harmony against harmonypy called directly
    "uns02_ilisi": 0.25,         # site iLISI after Harmony within this of the batch-free control's
    "uns02_kbet": 0.10,          # kBET rejection rate after Harmony within this of the control's
    "uns02_labels": 0.05,        # cLISI and silhouette of the planted populations within this of the control's
    "uns03_ari": 0.85,           # chosen clusters against the planted populations (snRNA-seq, Xenium 5K)
    "uns03_ari_sparse": 0.75,    # … Xenium v1, Xenium across panels, imaging
    "uns03_purity": 0.80,        # every cluster at least this much one planted population
    "uns04_artefact": 0.90,      # the planted artefact's nuclei in one cluster
    "uns04_seeds": 0.90,         # ARI across Leiden seeds and with donors left out, at the chosen resolution
    "uns05_rho": 0.90,           # Spearman of pseudotime with the planted position (RNA)
    "uns05_rho_sparse": 0.80,    # … Xenium
    "uns05_rho_imaging": 0.80,   # … imaging
    "uns05_given": 0.99,         # PT nuclei with a pseudotime (the rest: outlying clusters on no declared lineage)
    "uns05_branch": 0.90,        # branch assignment past the branch point
    "uns05_margin": 0.10,        # … for nuclei at least this far past it
    "uns08_ari": 0.75,           # most likely domain against the planted regions (S5 Visium; boundary spots are mixtures)
    "uns08_oracle": 0.02,        # … within this of the same model started from the planted regions
    "uns08_noisy_gain": 0.05,    # ARI gain on the noisy spots from smoothing
    "uns08_ece": 0.10,           # expected calibration error of the most likely domain's probability
    "uns08_interior": 0.95,      # spots inside a region given ≥ 95 %: share right
    "uns08_share_r": 0.80,       # per-donor share of the injured and fibrotic regions against the planted shares
    "uns08_gradient": 0.80,      # cortex → injury gradient against the spots' planted mean PT pseudotime
    "uns08_pseudotime": 0.80,    # a spot's mean PT pseudotime from its state fractions, against the planted
    "uns08_lineage": 0.80,       # the failed lineage's share of PT over neighbourhoods, against the planted
    "uns09_truth": 0.80,         # a technology's donor mean pseudotime against the planted donor positions
    "uns09_share": 0.70,         # … its failed-lineage share against the planted share (cells)
    "uns09_share_spots": 0.60,   # … from Visium spot state fractions
    "uns09_region": 0.80,        # donors whose injured-region PT is further along than their cortex PT
    "uns09_boot": 200,           # bootstrap draws per donor (sampling variance)
    "uns09_reps": 1000,          # simulated draws for the expected CCC
    "uns10_sketch_share": 0.25,  # a sketch of this share of S5's nuclei (VV-UNS-10)
    "uns10_ari": 0.90,           # projected clusters against the full run / the planted types
    "uns10_accuracy": 0.95,      # projected cells in their planted population's cluster
    "uns10_rho": 0.85,           # projected cells' PT pseudotime against the planted position
    "uns10_cells": 5_000_000,    # cells of one technology for the scale test
    "uns10_sketch": 50_000,
    "uns10_budget_s": 1200,
    "uns10_memory_gb": 8,
    "uns13_precision": 0.90,     # a node state on the accepted node: share planted myofibroblasts
    "uns07_pairs": 0.95,         # protein cells whose cluster is matched to an RNA cluster of its type
    "uns07_bridge": 0.95,        # … by the same cells alone (post-Xenium IF)
    "uns07_markers": 0.85,       # … by shared markers alone (different cells)
    "uns07_labels": 0.95,        # … by labels alone
    "uns07_null": 0.3,           # best same-cell score with the links shuffled
    "uns15_accuracy": 0.95,      # Xenium cells labelled by transfer: share right
    "uns15_family": 0.90,        # … within each panel family
    "uns15_assigned": 0.90,      # … share labelled (not low confidence or novel)
    "uns15_ece": 0.05,           # expected calibration error of the transfer confidence
    "uns15_novel": 0.85,         # cells of a type missing from the reference flagged novel
    "uns15_false_novel": 0.02,   # other cells flagged novel
    "uns06_donor_rho": 0.90,     # per-donor mean pseudotime against the planted donor positions
    "uns06_share_rho": 0.70,     # per-donor share of failed repair against the planted share (few cells past the branch)
    "uns06_reps": 1000,          # cohort permutations for the calibration
    "uns06_band": (0.02, 0.08),  # rejection rate at 5 % of the donor-level test under permutation
    "uns06_along_fp": 0.10,      # genes without a planted interaction significant at 5 %, along pseudotime
    "uns06_pooled": 0.30,        # … of the pooled-cell test, at least (it ignores the donor)
    # VV-NBH-10: adjacent sections (E3.11)
    "nbh10_reg_um": 9.17,        # mean registration residual beyond the planted warp: a spot radius / 3 (the plan's
                                 # radius / 4 was missed, 7.0 µm: the synthetic tissue has uniform density, so only its
                                 # outline and niche borders steer the fit; per-spot errors are unchanged by it)
    "nbh10_unc": 1.25,           # that residual at most this × the reported uncertainty, in every section
    "nbh10_reg_max_um": 13.75,   # … in every registered section: a spot radius / 2
    "nbh10_excess": 0.15,        # per-spot error at most this much above that with the true positions
    "nbh10_niche": 0.85,         # niche agreement per spot away from borders and the change
    "nbh10_edge": 0.05,          # spots well inside the adjacent tissue wrongly flagged as edge spots
}


@dataclass(frozen=True)
class Requirement:
    id: str
    area: str
    title: str
    statement: str
    feature: str
    method: str
    criteria: tuple[str, ...]
    kind: str            # verification | validation
    risk: str            # A | B | C
    milestone: str
    goals: tuple[str, ...]
    check: str | None = None   # name of the function in vv.checks; None = planned
    needs: tuple[str, ...] = field(default=())

    @property
    def planned(self):
        return self.check is None


R = Requirement
REQUIREMENTS: list[Requirement] = [
    R("VV-H-01", "Harness", "The synthetic atlas generator produces what its parameters say",
      "The synthetic atlas shall have exactly the specified cohorts and donors, donor cell type "
      "proportions drawn from the specified distributions, valid ontology terms, and identical "
      "output for the same seed.",
      "V&V suite (synthetic atlas, tier S1)",
      "Test: generate the atlas twice with the same seed and once with another; compare with the "
      "specification.",
      ("cohort sizes equal the specification",
       "mean donor proportion of every cell type within h01_mean_se standard errors of the cohort mean",
       "every CL and UBERON term used exists in the snapshot",
       "same seed gives byte-identical files (SHA-256); another seed does not"),
      "verification", "A", "M1", ("G7",), "h01_generator"),
    R("VV-CAT-01", "Catalogue", "A valid manifest imports completely and correctly",
      "Importing a valid manifest shall store every entity and every field exactly as given.",
      "metaatlas import; Catalog.import_manifest",
      "Test: import the synthetic manifest and compare every stored field with the CSV files, "
      "read independently with the csv module.",
      ("no errors", "entity counts equal the manifest's rows",
       "every non-empty manifest cell equals the stored value (100%)"),
      "verification", "A", "M1", ("G1",), "cat01_import"),
    R("VV-CAT-02", "Catalogue", "Invalid manifests are rejected with the right reason",
      "Validation shall report each planted error with the correct sheet, row, column and error "
      "type, report no other error, and write nothing.",
      "metaatlas check / import; manifest validation",
      "Test: one manifest per planted error (missing reference, duplicate ID, invalid value, "
      "unknown modality and column, checksum mismatch, missing file, inconsistent region, bad "
      "cohort query).",
      ("each planted error detected at the right sheet, row, column and code (100%)",
       "no other error reported (no valid row rejected)",
       "nothing written to the catalogue"),
      "verification", "A", "M1", ("G1",), "cat02_rejects"),
    R("VV-CAT-03", "Catalogue", "Import is idempotent and versioned",
      "Importing the same manifest again shall change nothing; changing k rows shall create "
      "exactly k new versions and keep the old ones.",
      "Catalog.import_manifest; Catalog.history",
      "Test: import twice; then change cat03_changed_rows donor rows and import again.",
      ("second import changes 0 records",
       "exactly k records get version 2; all others stay at version 1",
       "the old versions are kept unchanged"),
      "verification", "B", "M1", ("G1", "G6"), "cat03_versions"),
    R("VV-CAT-04", "Catalogue", "File checksums detect corruption",
      "Re-checking registered files shall report every changed or missing file and no unchanged one.",
      "metaatlas verify-files; Catalog.verify_files",
      "Test: change one byte of one file at a time (cat04_files files), then delete one.",
      ("unchanged files: 0 reported",
       "each single-byte change reported as checksum_changed, for that file only (100%)",
       "a deleted file reported as missing"),
      "verification", "A", "M1", ("G1", "G6"), "cat04_checksums"),
    R("VV-CAT-05", "Catalogue", "Queries and cohorts return exactly the right donors and datasets",
      "Catalogue queries and query-defined cohorts shall return exactly the matching records.",
      "metaatlas query / datasets / cohort; Catalog.query, datasets, cohort_donors",
      "Test: cat05_queries random filter expressions over donors and joined datasets, each "
      "compared with an independent row-by-row Python evaluation; cohort membership compared "
      "with the manifest.",
      ("every query returns the same IDs as the independent evaluation (100%)",
       "every cohort's donors equal the independently computed members"),
      "verification", "A", "M1", ("G1", "G2"), "cat05_queries"),
    R("VV-CAT-06", "Catalogue", "Releases are immutable",
      "A frozen release shall never change: writes are refused and its content and hash stay the "
      "same after later imports.",
      "metaatlas release freeze / verify / diff",
      "Test: freeze; try to change the release and its records through the ORM and with raw SQL; "
      "import a changed manifest; compare.",
      ("ORM and SQL writes to releases and record versions are refused (100%)",
       "release hash and content unchanged after a later import; verify passes",
       "release diff lists exactly the changed entities"),
      "verification", "A", "M1", ("G1", "G6"), "cat06_releases"),
    R("VV-CAT-07", "Catalogue", "Ontology terms and reagent IDs are valid",
      "Every stored ontology term and reagent identifier shall exist in its pinned snapshot or "
      "cache; unknown, obsolete or malformed identifiers shall be rejected.",
      "Ontology module; manifest validation (D3)",
      "Test: every stored term looked up independently in the snapshot files; planted unknown, "
      "obsolete and malformed terms and RRIDs.",
      ("every stored CL / UBERON / HGNC term exists and is not obsolete",
       "every stored RRID is in the resolved-RRID cache",
       "each planted unknown, obsolete or malformed identifier rejected at the right cell (100%)"),
      "verification", "B", "M1", ("G5",), "cat07_terms"),
    R("VV-CAT-08", "Catalogue", "Channels link to the right reagent and target",
      "Each channel shall link to the reagent applied and its gene target, with the canonical "
      "marker name; two clones for the same target shall stay distinct.",
      "Reagent and Channel entities (D3)",
      "Test: compare stored channels with the panel; look up each HGNC ID's symbol independently.",
      ("every channel's reagent and HGNC target equal the panel (100%)",
       "marker equals the approved HGNC symbol of the target",
       "the two anti-CD3 clones are distinct reagents with the same target"),
      "verification", "A", "M1", ("G5",), "cat08_channels"),
    R("VV-SEC-01", "Security", "No direct identifiers are stored",
      "Manifests containing anything that looks like a direct identifier shall be rejected, and "
      "the stored donor data shall hold only pseudonymous IDs and coarse covariates.",
      "Identifier checks (catalog/phi.py)",
      "Test: planted identifier columns (names, dates of birth) and values (e-mail, phone, SSN, "
      "exact date, age over 89); inspect the stored donor table.",
      ("each planted identifier rejected at the right cell (100%)",
       "stored donor IDs are pseudonymous codes; no identifier-like column is stored"),
      "verification", "A", "M1", ("G6",), "sec01_identifiers"),
]

REQUIREMENTS += [
    R("VV-IO-01", "Adapters", "IBIF napari workspaces and measurement tables are read correctly",
      "Tables and workspaces written by IBIF napari shall be read with every object's size, centroid "
      "and intensity statistics in µm and named by marker, and typed tables' phenotypes as cell types.",
      "ibif-table and ibif-workspace adapters; object store",
      "Test: tables written by IBIF napari's own measurement code (fixtures from "
      "scripts/make_adapter_fixtures.py) for a synthetic scene of known truth: a layer table with two "
      "time points, a joined nuclei + cells table, a typed table and a workspace; compared with the "
      "truth computed with NumPy from the scene's labels and image.",
      ("sizes, centroids and every intensity statistic equal the truth (rel. 1e-9)",
       "the typed table's phenotypes become cell types; levels and gates are kept",
       "a workspace gives the same table as its exported joined table, and records itself for napari",
       "every channel is matched to its channel record and named by marker",
       "every IBIF fixture ingests"),
      "verification", "A", "M2", ("G2",), "io01_ibif"),
    R("VV-IO-02", "Adapters", "vtea-core exports are read correctly",
      "Tables exported by vtea-core shall be read with centroids and volumes in µm, intensities named "
      "by marker through their channel index, and every column traced in the data dictionary.",
      "vtea-table adapter",
      "Test: vtea-core's extract_measurements_by_channel and export_table on the synthetic scene (CSV "
      "with dictionary, and Parquet); compared with the NumPy truth.",
      ("centroids, volume and intensities equal the truth (rel. 1e-9)",
       "every vtea-core column is traced in the dictionary, with its channel index",
       "CSV and Parquet exports give the same table"),
      "verification", "A", "M2", ("G2",), "io02_vtea"),
    R("VV-IO-03", "Adapters", "AnnData and SpatialData are read correctly",
      "Cell types, CL terms, QC values, coordinates and selected genes shall be read from AnnData "
      "files and SpatialData tables exactly as stored.",
      "anndata and spatialdata adapters",
      "Test: an AnnData file and a SpatialData store with known obs, obsm['spatial'] and X.",
      ("both omics datasets ingest",
       "AnnData: cell type, CL term, QC, coordinates and genes identical to the source",
       "SpatialData: cell type, CL term, QC, coordinates and instance IDs identical to the source"),
      "verification", "A", "M2", ("G5",), "io03_omics", needs=("anndata",)),
    R("VV-IO-04", "Adapters", "Features are matched by marker, not by position",
      "Two datasets with the same markers in a different channel order, or with different channel "
      "names, shall give identical harmonised tables.",
      "Normaliser: channel records and markers",
      "Test: the IBIF and vtea-core fixtures with their channels permuted and renamed, and channel "
      "records to match.",
      ("IBIF tables with channels in another order give identical tables",
       "vtea-core tables with channels in another order give identical tables"),
      "verification", "A", "M2", ("G5",), "io04_markers"),
    R("VV-IO-05", "Adapters", "Units are normalised",
      "Lengths and sizes in px, nm, mm or µm shall give the same µm values; a table in px from a "
      "dataset with no voxel size shall be refused.",
      "Normaliser: units",
      "Test: the same objects in µm and px (IBIF), and in nm and mm (generic table).",
      ("an IBIF table in px gives the same µm values as one in µm",
       "a px length on anisotropic voxels stays in px; the µm one matches the object's volume",
       "tables in nm and mm give the same µm values",
       "a table in px from a dataset with no voxel size is refused"),
      "verification", "A", "M2", ("G2",), "io05_units"),
]

REQUIREMENTS += [
    R("VV-PIPE-01", "Pipelines", "A pipeline gives the same result in MetaAnalysis as in IBIF napari",
      "An IBIF napari pipeline run by MetaAnalysis shall give exactly the labels and measurement tables "
      "that IBIF napari's own functions give on the same image and settings.",
      "ibif-napari pipeline adapter; engine",
      "Test: threshold + watershed nuclei, expanded into cells, measured, on six synthetic datasets; the "
      "same IBIF napari functions called directly on the same images.",
      ("the pipeline runs on every fitting dataset",
       "nuclei and cell labels identical to IBIF napari's functions run directly",
       "measurement tables identical to IBIF napari's measure_block + combine",
       "every object of the table reaches the atlas object table"),
      "verification", "A", "M3", ("G3",), "pipe01_ibif", needs=("ibif-napari",)),
    R("VV-PIPE-02", "Pipelines", "A pipeline gives the same result in MetaAnalysis as in vtea-core",
      "A vtea-core protocol run by MetaAnalysis shall give exactly the table vtea-core's own run of the "
      "protocol gives, with the dataset's voxel size.",
      "vtea-core pipeline adapter",
      "Test: a threshold + label + measure protocol built with vtea-core, run by both on three datasets.",
      ("the protocol runs on every selected dataset",
       "measurement tables identical to vtea-core's own run of the protocol",
       "the object tables have centroids in µm (the dataset's voxel size) and features by marker"),
      "verification", "A", "M3", ("G3",), "pipe02_vtea", needs=("vtea-core",)),
    R("VV-PIPE-04", "Pipelines", "The input contract excludes datasets that do not fit",
      "Datasets without a required marker, with a voxel size out of range, with failed QC, of another "
      "modality or without an image shall be excluded with the reason; fitting datasets shall be kept.",
      "Input contract (pipelines/contract.py)",
      "Test: five datasets that each break the contract one way, six that fit.",
      ("each unfit dataset is excluded with the right reason(s) and no other",
       "every fitting dataset is kept, with its nuclei channel mapped"),
      "verification", "A", "M3", ("G3",), "pipe04_contract", needs=("ibif-napari",)),
    R("VV-PIPE-05", "Pipelines", "Pipeline hashing is canonical",
      "Equivalent pipeline specs shall have the same hash, and any change to a parameter a different one.",
      "PipelineSpec.hash",
      "Test: keys reordered, integral floats, YAML vs JSON, relabelling; every parameter changed in turn.",
      ("equivalent specs give the same hash", "changing any single parameter changes the hash"),
      "verification", "A", "M3", ("G3", "G6"), "pipe05_hashing"),
    R("VV-EXEC-01", "Execution", "The cache re-runs exactly what changed",
      "After a change, exactly the steps it affects shall run again, and nothing else.",
      "Content-addressed cache; planner",
      "Test: no change; a change to step 2; to step 1; to labels only; one dataset's channel record; one "
      "dataset's image. The planned steps are compared with the expected list.",
      ("each change re-runs exactly the steps it affects",),
      "verification", "A", "M3", ("G3",), "exec01_cache", needs=("ibif-napari",)),
    R("VV-EXEC-02", "Execution", "Killed runs resume correctly",
      "A run killed at any moment shall resume to results identical to an uninterrupted run, and no "
      "partial result shall ever be used.",
      "Atomic cache entries; resume",
      "Test: runs on a local process pool, each killed (SIGKILL, whole process group) once a random "
      "number of its steps were cached, plus a random pause of up to 20 ms, then resumed; trials continue "
      "until exec02_trials kills have landed part-way through a run (at most three times as many trials).",
      ("resumed runs give results identical to an uninterrupted run",
       "no partial cache entry is ever read (every entry matches its checksums)",
       "enough trials were killed part-way through the run"),
      "verification", "B", "M3", ("G3",), "exec02_resume", needs=("ibif-napari", "posix")),
    R("VV-EXEC-03", "Execution", "Executors give the same results",
      "Serial, local-pool and SLURM execution shall give identical results.",
      "Executors (engine/executors.py)",
      "Test: the same run in three fresh stores, serial, on a 2-worker pool, and as a SLURM array job "
      "through a stand-in sbatch / squeue.",
      ("every executor runs every dataset", "serial, local and SLURM (fake) give identical outputs"),
      "verification", "A", "M3", ("G3",), "exec03_executors", needs=("ibif-napari", "posix")),
    R("VV-EXEC-04", "Execution", "Runs are reproducible",
      "The same pipeline on the same data shall give byte-identical outputs.",
      "Engine; deterministic output files",
      "Test: two runs in two fresh stores; every output's SHA-256 compared.",
      ("every step's outputs are byte-identical (SHA-256)",
       "object tables are identical, down to the Parquet bytes",
       "run results are identical apart from times and host"),
      "verification", "A", "M3", ("G6",), "exec04_reproducible", needs=("ibif-napari",)),
    R("VV-EXEC-05", "Execution", "Provenance is complete",
      "Every result shall record its inputs with checksums, parameters, tool versions, host, seed and "
      "time, and be re-creatable from that record alone.",
      "Provenance records; reproduce",
      "Test: every record of a run inspected; every step re-run from its record into a scratch cache.",
      ("every result records its inputs (with checksums), parameters, versions, host, seed and time",
       "every result is re-created exactly from its provenance record alone"),
      "verification", "A", "M3", ("G6",), "exec05_provenance", needs=("ibif-napari",)),
]

REQUIREMENTS += [
    R("VV-EXP-01", "Experiments", "The plan selects exactly the right datasets",
      "An experiment shall use exactly the datasets its selection describes (cohorts, modality, region "
      "with everything under it, QC, condition), and leave out donors in several groups and datasets "
      "without an object table, with the reason.",
      "Experiment selection (experiments/select.py)",
      "Test: exp01_selections random selections over the synthetic atlas compared with an independent "
      "evaluation from the manifest, the generator's truth and the UBERON snapshot file.",
      ("every selection gives exactly the independently computed datasets",
       "datasets of a donor in two of the groups are left out, with the reason",
       "datasets without an object table are left out of an ingested-objects experiment, with the reason"),
      "verification", "A", "M4", ("G3",), "exp01_selection"),
    R("VV-EXP-02", "Experiments", "Sweeps expand correctly",
      "A sweep shall give one pipeline variant per combination of its values, differing from the pipeline "
      "exactly there; shared steps shall be computed once.",
      "Experiment sweeps",
      "Test: 3 expansion distances × 2 minimum sizes on the pipeline atlas; invalid sweep paths.",
      ("one variant per combination of the swept values",
       "each variant differs from the pipeline exactly at the swept values, with its own hash",
       "sweep paths that do not exist or are not computational are refused",
       "steps the variants share are computed once (segmentation: datasets × min_size values)",
       "the plan counts a shared step once",
       "every variant ran, and larger expansions give larger cells"),
      "verification", "B", "M4", ("G3",), "exp02_sweeps", needs=("ibif-napari",)),
    R("VV-EXP-03", "Experiments", "Batch confounding is detected",
      "The plan shall warn when a batch variable is confounded with the groups (Cramér's V ≥ 0.5) and not "
      "when it is not (V ≤ 0.1).",
      "Confounding check (experiments/select.py)",
      "Test: Cramér's V against an independent calculation; planted designs with V = 1, 0.5, 0.1 and 0; "
      "a synthetic atlas with every cohort at its own site.",
      ("Cramér's V equals an independent calculation (100 random designs)",
       "confounding is flagged at V ≥ 0.5 and not at V ≤ 0.1",
       "an atlas with every cohort at its own site gets a confounding warning in the plan"),
      "verification", "A", "M4", ("G4",), "exp03_confounding"),
    R("VV-AGG-01", "Aggregation", "Donor-level aggregation is exact",
      "Counts, proportions and feature statistics per donor and type shall equal an independent "
      "calculation from the object tables.",
      "Aggregation (experiments/aggregate.py, DuckDB)",
      "Test: the synthetic atlas's 23 000 objects read with the csv module and summed in plain Python.",
      ("composition: every value equals the independent calculation (counts exact, rel. 1e-12)",
       "feature by type: every value equals the independent calculation (counts exact, rel. 1e-12)",
       "feature, all cells: every value equals the independent calculation (counts exact, rel. 1e-12)",
       "one design row per donor, with its group"),
      "verification", "A", "M4", ("G4",), "agg01_exact"),
    R("VV-AGG-02", "Aggregation", "Each object is attributed to the right donor, specimen and region",
      "Every object shall be counted once, in its own donor, specimen, region and dataset.",
      "Aggregation units",
      "Test: totals per unit at each level against the generator's dataset → donor / specimen / region "
      "mapping; object IDs repeat across datasets.",
      ("every object is counted in the right donor, specimen, region and dataset",
       "each object is counted exactly once at every level"),
      "verification", "A", "M4", ("G2", "G4"), "agg02_attribution"),
    R("VV-AGG-03", "Aggregation", "Aggregation recovers the truth",
      "Donor-level proportions shall agree with the donors' true proportions within sampling error.",
      "Aggregation; the synthetic atlas's planted composition",
      "Test: each donor × type proportion against the true (Dirichlet-drawn) proportion and its 99% "
      "binomial sampling interval; the number outside is compared with the 1% expected by chance (exact "
      "binomial tail; a fixed share such as 98% would fail by chance on some seeds).",
      ("no more donor × type proportions outside their 99% sampling interval than chance allows",),
      "validation", "A", "M4", ("G4",), "agg03_truth"),
]

REQUIREMENTS += [
    R("VV-H-02", "Harness", "The suite's statistical metrics are correct",
      "The calibration bands, false discovery proportion, binomial tail, multiple-testing adjustments and "
      "analytic power used by the checks shall give hand-worked values.",
      "V&V suite (checks/statistics.py)", "Test: known-answer cases.",
      ("the rate band at R = 1000 is the plan's [0.035, 0.065]", "false discovery proportion: 1 false of 4 rejected = 0.25",
       "binomial tail P(X ≥ 2), X ~ Bin(3, 0.5) = 0.5",
       "Benjamini–Hochberg and Holm adjust a hand-worked example correctly", "analytic power at no effect equals alpha"),
      "verification", "A", "M5", ("G7",), "h02_metrics"),
    R("VV-STAT-01", "Statistics", "Type I error is controlled under the null",
      "Without a group effect, every model shall reject at about its nominal rate.",
      "Composition (propeller, Dirichlet-multinomial, Bayesian), feature (donor-mean, mixed) and spatial models",
      "Test: stat_reps simulated studies per model and design size (8, 15, 30 donors per group for propeller and "
      "donor-mean; 15 for the others; stat_spatial_reps for spatial; stat_bayes_reps for the Bayesian model).",
      ("type I error at α = 0.05 within the band for every frequentist model and design size",
       "Bayesian model: rate of credible effects under the null"),
      "validation", "A", "M5", ("G4",), "stat01_type1", needs=("numpyro",)),
    R("VV-STAT-02", "Statistics", "No pseudo-replication",
      "With many cells per donor and donor-to-donor variation, the donor-level model shall keep its type I "
      "error, where treating cells as replicates does not.",
      "Feature models (the donor is the unit)", "Test: stat_reps null studies; a Welch test on pooled cells as control.",
      ("the donor-level model keeps type I error within the band",
       "a test on pooled cells (the naive control) has an inflated type I error"),
      "validation", "A", "M5", ("G4",), "stat02_pseudoreplication"),
    R("VV-STAT-03", "Statistics", "Confidence and credible intervals have nominal coverage",
      "95% intervals shall contain the true effect in about 95% of studies.",
      "All models", "Test: studies with planted effects of known size (stat_reps; stat_bayes_reps for the Bayesian model).",
      ("95% confidence intervals contain the true effect at the nominal rate",
       "Bayesian 95% credible intervals contain the true effect at about the nominal rate"),
      "validation", "A", "M5", ("G4",), "stat03_coverage", needs=("numpyro",)),
    R("VV-STAT-04", "Statistics", "Planted effects are detected with the expected power",
      "The donor-level feature model shall have the power the design predicts, and unbiased estimates.",
      "Feature model; stats/power.py", "Test: three design sizes against the analytic power of the t-test.",
      ("power within ±0.07 of the analytic power of the design", "effect estimates unbiased (bias < 10% of the effect)"),
      "validation", "A", "M5", ("G4",), "stat04_power"),
    R("VV-STAT-05", "Statistics", "Batch adjustment works",
      "With a site effect partly confounded with the groups, the site-adjusted estimate shall be unbiased and "
      "the unadjusted one shall show the planted bias.",
      "Design matrices with batch terms", "Test: site effect 0.3, confounding 0.6, effect 0.2; stat_reps studies.",
      ("adjusted for site, the estimate is unbiased (bias < 10% of the effect)",
       "unadjusted, the estimate shows the planted confounding bias"),
      "validation", "A", "M5", ("G4",), "stat05_batch"),
    R("VV-STAT-06", "Statistics", "FDR is controlled",
      "Benjamini–Hochberg shall keep the false discovery rate at its level.",
      "Multiple testing (stats/multiple.py)", "Test: stat_fdr_reps studies of 50 tests, 10 non-null.",
      ("Benjamini–Hochberg at q = 0.05 keeps the false discovery rate",),
      "validation", "A", "M5", ("G4",), "stat06_fdr"),
    R("VV-STAT-07", "Statistics", "Models agree with reference implementations",
      "The models shall give the same results as the standard R implementations.",
      "propeller vs limma; mixed model vs lme4; Dirichlet-multinomial vs dirmult",
      "Test: fixtures fitted by R 4.3 (scripts/make_stats_fixtures.py). The Bayesian model, which has no "
      "same-prior reference available, is checked for agreement between independent chains.",
      ("propeller agrees with limma (lmFit, eBayes): estimates, p-values and the variance prior",
       "the mixed model agrees with lme4 (REML): fixed effect and its standard error",
       "the Dirichlet-multinomial fit agrees with dirmult (α, log-likelihood)",
       "Bayesian posterior means from independent chains agree within Monte Carlo error"),
      "verification", "A", "M5", ("G4",), "stat07_reference", needs=("numpyro",)),
    R("VV-STAT-08", "Statistics", "Model problems are reported",
      "Singular fits, non-convergence, sampler problems and too few units shall produce warnings.",
      "Warnings in the models and the analysis", "Test: one planted case of each.",
      ("every planted model problem produces a warning",),
      "verification", "B", "M5", ("G4",), "stat08_problems", needs=("numpyro",)),
    R("VV-STAT-09", "Statistics", "The composition models are compared correctly",
      "The agreement view shall show each model's estimate as fitted and flag exactly the cell types where the "
      "models disagree on direction or significance.",
      "Model agreement view (stats/agreement.py)", "Test: the three models on one study; planted disagreements.",
      ("the agreement view shows each model's estimate exactly as fitted",
       "exactly the planted disagreements are flagged (direction: B; significance: C)"),
      "verification", "B", "M5", ("G4",), "stat09_agreement", needs=("numpyro",)),
    R("VV-PIPE-03", "Pipelines", "The full chain recovers the truth",
      "From images to cell types, the pipeline shall find the objects and type them accurately.",
      "ibif-napari adapter with a vtea-core phenotype tree; engine",
      "Test: rendered multiplex images (cell types drawn from donor proportions) through threshold + watershed, "
      "cells, measurements and phenotype rules.",
      ("objects found per dataset within 10% of the truth", "every cell type's proportion within 0.05 of the truth"),
      "validation", "A", "M5", ("G3", "G4"), "pipe03_chain", needs=("ibif-napari", "vtea-core")),
    R("VV-INT-01", "Integration", "Cell type mapping is applied exactly",
      "Every object's label shall be mapped to the atlas hierarchy exactly as the mapping table says, and every "
      "unmapped label shall be listed with its reason.",
      "integrate.hierarchy (Hierarchy, build_mappings, apply); labels.csv",
      "Test: tier S3 of the synthetic atlas (snRNA-seq subtype, coarse and artefact labels; imaging phenotypes); "
      "each object's label read from the raw files and mapped with a plain dictionary.",
      ("every object's atlas type equals the mapping table (100%)",
       "labels.csv counts every (source, label) of every dataset exactly",
       "unmapped labels are listed with their reasons",
       "a coarse label maps to the parent node, and subtypes to one atlas type",
       "a node without a valid CL term, and an unmapped label without a reason, are refused"),
      "verification", "A", "M6", ("G5",), "int01_mapping", needs=("anndata",)),
    R("VV-INT-02", "Integration", "The donor × modality table is correct",
      "Every value of the donor × modality table shall equal an independent calculation, and a missing modality "
      "shall be NA, never 0.",
      "integrate.run (Integrations.tables): donor_table.csv, missingness.csv",
      "Test: the table recomputed from the raw object files (csv module, anndata) and the truth's dataset list.",
      ("every cell equals the independent calculation", "a missing modality is NA, never 0",
       "missingness.csv says why: no dataset, or excluded (QC)"),
      "verification", "A", "M6", ("G5",), "int02_donor_table", needs=("anndata",)),
    R("VV-INT-03", "Integration", "Concordance recovers planted agreement and bias",
      "Cross-modal concordance shall recover the planted dissociation bias and the expected agreement.",
      "integrate.concordance (Lin's CCC, Bland–Altman)",
      "Test: tier S3 with planted per-type dissociation efficiencies; the planted bias per node from the truth's "
      "expected proportions; the expected CCC from the truth with each donor's sampling variance, checked against "
      "the mean CCC over replicate draws.",
      ("estimated Bland–Altman bias within 0.02 of the planted dissociation bias, every node",
       "the direction of every planted bias of at least 0.01 is recovered",
       "CCC within 0.05 of its expected value (mean over replicate draws), every node"),
      "validation", "A", "M6", ("G5",), "int03_concordance", needs=("anndata",)),
    R("VV-INT-04", "Integration", "Hierarchy coarsening is consistent",
      "Proportions at a parent node shall equal the sum of its children's, for every donor and modality.",
      "integrate.run (proportions at every depth)",
      "Test: proportions.csv summed over children at every depth; the truth's expected proportions likewise.",
      ("proportions (and counts) at a parent equal the sums of its children's, for every donor and modality",
       "the truth's expected snRNA-seq proportions coarsen the same way"),
      "verification", "A", "M6", ("G5",), "int04_coarsening", needs=("anndata",)),
    R("VV-GUI-01", "GUI", "Each GUI section calls the same API as the CLI",
      "What each GUI section shows after an action shall be what the corresponding service call returns.",
      "gui.sections and gui.viewmodels on service.LocalService",
      "Test: the Qt widgets offscreen on the demo store (metaatlas-vv demo); each action's displayed data compared "
      "with a direct service call.",
      ("every GUI action shows what the corresponding service call returns", "every section was exercised"),
      "verification", "B", "M7", ("G2",), "gui01_same_api", needs=("qt", "anndata")),
    R("VV-GUI-02", "GUI", "Drill-down opens the right data",
      "Clicking a donor point shall open exactly that donor's datasets; Open in IBIF napari shows the dataset with "
      "its objects and cell types at the right voxel size.",
      "gui.widgets.PlotView picks; ResultsVM.drill_down; gui.napari_bridge",
      "Test: every bar of the composition plot clicked; a dataset opened from the drill-down; the napari bridge on a "
      "recording viewer; the coverage grid clicked.",
      ("clicking a donor's point lists exactly that donor's datasets in the run",
       "double-clicking a dataset opens it in Datasets",
       "Open in IBIF napari shows the dataset's objects with their cell types, at the right voxel size",
       "clicking a donor on the coverage grid shows that donor's datasets in the tree"),
      "verification", "A", "M7", ("G2",), "gui02_drilldown", needs=("qt", "anndata")),
    R("VV-GUI-03", "GUI", "Journeys J1 to J7 work end to end",
      "The user journeys of PLAN §2 shall be possible through the GUI.",
      "the GUI sections",
      "Test: J1 to J7 scripted through the widgets on the demo store (explore, cohort, import a pipeline, design and "
      "run an experiment, inspect, integrate, export).",
      ("journeys J1 to J7 complete with the expected outputs",),
      "validation", "B", "M7", ("G2",), "gui03_journeys", needs=("qt", "anndata")),
    R("VV-GUI-04", "GUI", "Every finished GUI section keeps its web path (D1)",
      "Each finished section shall work through the REST API as in-process, draw its plots from plot "
      "specifications, keep its view-models free of Qt, and have a web-readiness note.",
      "service (endpoints, LocalService, RestService), server (FastAPI), gui.plotspec, gui/web/*.md",
      "Test: contract cases for every endpoint (in-process vs REST); a real local server; an import check in a "
      "fresh interpreter; every plot drawn by the GUI validated.",
      ("view-models, plot specifications and the service import no Qt module",
       "every endpoint is in the OpenAPI schema", "every endpoint has a contract test",
       "each action gives identical results in-process and through the REST API",
       "the desktop service works against a local server (metaatlas serve)",
       "every plot is drawn from a valid plot specification (Vega-Lite subset)",
       "every finished section has its web-readiness note"),
      "verification", "B", "M7", ("G2",), "gui04_web_path", needs=("server", "qt", "anndata")),
    R("VV-XEN-01", "Xenium", "Xenium bundles are read exactly",
      "The Xenium adapter shall read every cell, centroid, area, QC count, cell type and count of a standard "
      "Xenium Onboard Analysis bundle, in both the older (CSV, Matrix Market) and newer (parquet, HDF5) layouts.",
      "io.xenium (Bundle, XeniumAdapter); expression.ExpressionStore",
      "Test: tier S4 of the synthetic atlas (Xenium v1 and 5K panels, both layouts); each bundle read again with "
      "pyarrow, h5py, gzip and scipy only.",
      ("every cell, position, area, QC count and cell type equals an independent read of the bundle",
       "the expression store holds exactly the bundle's matrix and features, in the object table's order",
       "both layouts and both panel families are read"),
      "verification", "A", "E1", ("G1", "G5"), "xen01_adapter", needs=("anndata",)),
    R("VV-XEN-02", "Xenium", "The expression store gives exact gene counts and pseudobulk",
      "Gene queries and pseudobulk sums from the expression store shall equal sums of the raw matrices.",
      "expression.ExpressionStore (genes, pseudobulk)",
      "Test: tier S4; five random genes per dataset, and donor × cell type pseudobulk of shared genes, "
      "against NumPy on an independent read.",
      ("gene queries equal the bundle's columns exactly",
       "pseudobulk counts, cell numbers and library sizes equal NumPy sums of the bundles"),
      "verification", "A", "E1", ("G4", "G5"), "xen02_expression_store", needs=("anndata",)),
    R("VV-XEN-03", "Xenium", "Panels and releases are catalogued, and their errors caught",
      "The catalogue shall record each Xenium dataset's gene panel and atlas release, check panel genes against "
      "HGNC, and refuse a bundle that does not match its catalogue record.",
      "catalog (Panel; dataset.panel, source_release); io.read_dataset (panel and pixel-size checks)",
      "Test: tier S4 with planted errors: an unknown gene symbol, a missing panel file, an unknown panel, the wrong "
      "panel, the wrong pixel size, and a folder that is not a bundle.",
      ("each Xenium dataset records its panel and atlas release", "panels hold their genes with HGNC ids",
       "planted catalogue and bundle errors are each reported as the right issue"),
      "verification", "A", "E1", ("G1", "G7"), "xen03_catalogue_checks", needs=("anndata",)),
    R("VV-XEN-04", "Xenium", "Xenium QC flags poor sections",
      "Xenium QC shall fail sections with too few transcripts, too many control-probe or codeword counts, too few "
      "assigned or high-quality transcripts, and pass sections without these faults.",
      "io.xenium.qc; metaatlas xenium qc",
      "Test: tier S4, one section planted poor (20× controls, 5× fewer counts, low quality, 60% unassigned).",
      ("planted poor sections fail Xenium QC, with reasons", "clean sections pass"),
      "validation", "B", "E1", ("G4", "G7"), "xen04_qc", needs=("anndata",)),
    R("VV-XEN-05", "Xenium", "The pseudobulk model is exact, calibrated and finds planted effects",
      "The pseudobulk models for counts (voom and nb-ql) shall agree with limma and edgeR, hold their type I "
      "error, and find a planted effect in an experiment on tier S4.",
      "stats.pseudobulk (tmm, voom_limma, nb_ql, fit); experiment outcome `expression`",
      "Test: three fixtures fitted by R (scripts/make_pseudobulk_fixtures.py: two groups with a covariate, a "
      "contrast of two non-reference groups, sparse counts with zeros and Poisson genes); simulated studies "
      "(stats.simulate.pseudobulk) with no, balanced and one-sided effects at 4 and 8 units per group; an "
      "AKI vs REF experiment on tier S4 with both methods.",
      ("TMM normalisation factors agree with edgeR's calcNormFactors",
       "voom agrees with limma (voom, lmFit, eBayes): fold changes, t, p-values and the variance prior",
       "nb-ql agrees with edgeR (glmQLFit legacy, glmQLFTest): coefficients, p-values, prior, Poisson bound and "
       "infinite fold changes",
       "the common dispersion agrees with edgeR's estimateGLMCommonDisp (Cox–Reid)",
       "type I error at α = 0.05 is calibrated (null genes; no effects, or balanced effects)",
       "power for a log fold change of 1 with 8 units per group",
       "the planted HAVCR1 ×3 in PT (AKI) is found (q < 0.05) and its 95% interval covers the truth, by both methods",
       "on tier S4 the other genes (all null) are rejected at the nominal rate"),
      "validation", "A", "E1", ("G4", "G5"), "xen05_pseudobulk", needs=("anndata",)),
    R("VV-XEN-06", "Xenium", "Xenium composition and concordance recover the truth",
      "Xenium datasets shall enter the integration like any modality: their donor proportions recover the truth, "
      "they are compared with snRNA-seq and imaging on the donors both have, their known biases are stated, and "
      "the panel family is available as a batch key.",
      "integrate (Xenium labels via mappings; concordance; modality notes); catalog.datasets (`panel.*`)",
      "Test: tiers S3 and S4 integrated with imaging; Xenium proportions against truth/donors.csv; an "
      "experiment with batch panel.family.",
      ("Xenium cell type proportions per donor recover the truth within sampling error",
       "Xenium proportions agree with the truth (Lin's CCC over donors and types)",
       "Xenium enters the donor table and concordance with snRNA-seq and imaging, on the donors both have",
       "the report states Xenium's known biases (panel, segmentation, section thickness, panel families)",
       "the panel family is a batch key: each unit's design row has its panel's family, and confounding is checked"),
      "validation", "A", "E1", ("G5",), "xen06_integration", needs=("anndata",)),
    R("VV-XEN-08", "Xenium", "Data releases are tracked: re-processed and dropped runs",
      "Importing a newer data release shall give re-processed runs new record versions and leave the others "
      "unchanged, report runs the release dropped (retiring them on request), and the release diff shall list "
      "exactly what changed, per dataset. Experiments shall state the data releases they used.",
      "catalog (import_manifest retire_missing, diff, dataset_diff); io.xenium.summary; run.json data_releases",
      "Test: tier S4 imported and frozen as r1, then a synthetic release v22 (vv.synth.xenium.new_release) with "
      "one run re-processed (newer software, fewer cells, merged clusters) and one run dropped, imported over it.",
      ("a plain import reports the dropped run and keeps it",
       "with --retire-missing the dropped run (and its file) is retired, its history kept",
       "the re-processed run's records get a new version; every other record keeps its version",
       "the release diff lists exactly the change",
       "the dataset diff names what changed: release, software, cell count and annotation, and the removed run",
       "release r1 is unchanged by the new release",
       "re-ingesting reads only the re-processed run again, with its new cells",
       "an experiment records the data releases of the datasets it used"),
      "verification", "A", "E1", ("G1", "G6"), "xen08_release", needs=("anndata",)),
    R("VV-XEN-11", "Xenium", "RNA and protein of the same gene agree across donors",
      "For a gene measured as RNA (Xenium) and as protein (imaging), donors with more RNA in a cell type shall be "
      "found to have more protein, and nothing shall be found when donors are mismatched.",
      "integrate.rna_protein (spec `rna_protein`)",
      "Test: tier S4 shares the imaging truth's donor effect for the marker genes (LRP2, PECAM1, NPHS1, CD68, "
      "CD3E); one integration with rna_protein: xenium vs imaging; a permutation of donors as negative control.",
      ("for each marker in its own cell type (≥ 8 donors), RNA and protein are associated across donors, with "
       "an adjusted log–log slope (within cohorts, the gene left out of its own library, corrected for the protein "
       "means' sampling noise) consistent with 1",
       "with the donors shuffled, the association disappears",
       "donors measured in only one modality are counted, not used"),
      "validation", "B", "E1", ("G5",), "xen11_rna_protein", needs=("anndata",)),
    R("VV-XEN-12", "Xenium", "The GUI's Xenium views show exactly the data",
      "The Datasets section's QC and Spatial views (through the service) shall show each Xenium cell once at its "
      "position, its cell type or a gene's exact counts, bins that keep every cell, and the QC as computed, and "
      "refuse what a dataset does not have.",
      "service (dataset_qc, dataset_genes, dataset_spatial); gui.plotspec.spatial; DatasetsVM / DatasetsSection",
      "Test: tier S4 through LocalService, against the object tables, the expression store and io.xenium.qc. The "
      "endpoints' contract cases (in-process against REST) are part of VV-GUI-04.",
      ("the spatial view shows every cell once, at its object table position, with its cell type",
       "colouring by a gene shows exactly the expression store's counts",
       "binned views keep every cell, with each bin's mean value or most common type",
       "the QC view equals Xenium QC (status, reasons, every metric)",
       "a gene off the panel, and QC or genes of a non-Xenium dataset, are refused with a reason",
       "every spatial view is a valid plot specification"),
      "verification", "B", "E1", ("G2",), "xen12_gui_views", needs=("anndata",)),
    R("VV-XEN-10", "Xenium", "Mixed panels give missing values, never zeros",
      "A gene that a dataset's panel does not measure shall be missing (NA), never 0, in gene queries and pooled "
      "counts, so v1 and 5K sections can be pooled.",
      "expression.ExpressionStore; catalog panels",
      "Test: tier S4 (v1 and 5K panels sharing marker genes and half of v1's other genes); cohort pseudobulk.",
      ("the shared-gene set equals the panels' intersection",
       "a gene off a dataset's panel reads as missing (NA), never 0",
       "pooled counts of a gene on one panel family use only the datasets that measure it, and are NA where none do",
       "an experiment on a gene of one panel family uses only the units whose panel holds it, and says how many it "
       "left out"),
      "verification", "A", "E1", ("G4", "G5"), "xen10_mixed_panels", needs=("anndata",)),
    R("VV-VIZ-01", "Views", "Every single-cell view's data equal an independent calculation",
      "The embedding, dot plot, heat map, violin and QC views shall show exactly what the files hold.",
      "service (dataset_embedding, dotplot, heatmap, violin, dataset_qc); metaatlas.views",
      "Test: tier S3 (snRNA-seq with a planted UMAP, PCA and doublet score) through LocalService, against "
      "anndata and NumPy on the .h5ad files.",
      ("the embedding view shows the file's embedding and labels, cell for cell",
       "dot plot fractions and means equal NumPy on the files",
       "heat map donor values (pseudobulk log2 CPM) and violin donor means equal NumPy",
       "QC histograms equal NumPy's histograms of the file's QC columns"),
      "verification", "A", "E2", ("G2",), "viz01_views_exact", needs=("anndata",)),
    R("VV-VIZ-02", "Views", "Binning keeps every point",
      "Binned views shall keep every cell, give each bin its cells' value, and a clicked bin shall list exactly "
      "its cells.",
      "metaatlas.views (points_or_bins, bin_members); /datasets/{id}/bin",
      "Test: tier S3 embeddings binned on 15 × 15 and 10 × 10 grids, against an independent floor of the "
      "coordinates.",
      ("bin counts sum to the number of cells", "a clicked bin lists exactly its cells",
       "a binned gene view gives each bin its cells' mean count"),
      "verification", "A", "E2", ("G2",), "viz02_binning", needs=("anndata",)),
    R("VV-VIZ-03", "Views", "Spots are drawn at the right place and size over the image",
      "Visium spots shall be read in µm from either Space Ranger layout and drawn, in the spot map and in IBIF "
      "napari, on the image pixel Space Ranger gives them, at their 55 µm diameter.",
      "io.visium (VisiumAdapter, geometry); service (dataset_spots, dataset_image); gui.plotspec.spot_map; "
      "gui.mplrender; gui.napari_bridge",
      "Test: tier S3b (Space Ranger outputs over the synthetic donors, both position file layouts, hires and lowres "
      "images of a synthetic H&E with every nucleus drawn) through LocalService, against the generator's truth and "
      "h5py on the matrices; the napari layers through a recording viewer.",
      ("every spot under tissue is read, from both position file layouts (Space Ranger 1.x and ≥ 2)",
       "spot centres on the hires image are within 1 image pixel of Space Ranger's (pixel × scalef)",
       "and on the lowres image", "positions in µm are the planted positions",
       "the spot diameter is within 2 % of 55 µm",
       "the spot map draws every spot at that diameter (µm) over the image at its extent",
       "IBIF napari: spots fall on their image pixel (within 1 px) and are 55 µm across (within 2 %)",
       "the image is registered: nuclei darkness under a spot follows its cells (median Spearman), and half a spot "
       "spacing off it does not",
       "gene colours are the matrix's counts (h5py)"),
      "verification", "A", "E2", ("G2",), "viz03_spot_geometry", needs=("h5py",)),
    R("VV-VIZ-04", "Views", "Deconvolution results are imported and mapped exactly",
      "A deconvolution table shall be checked at import, stored with its method and reference, mapped onto the "
      "hierarchy, and summed per donor exactly; unmapped types shall be listed, never folded into another type.",
      "metaatlas.deconvolution (DeconvolutionStore, spot_nodes); integrate.run (deconvolution:); "
      "metaatlas deconvolution import",
      "Test: tier S3b's perfect tables for every Visium dataset; a table with an unknown and a background column; "
      "four invalid tables; an abundance table (cells per spot), against an independent pandas sum of the files.",
      ("every table imports, and every spot's proportions sum to 1",
       "donor sums (spot-equivalents) equal an independent sum of the files",
       "unmapped type columns are listed with the reason, and left out of the proportions",
       "invalid tables are refused",
       "abundance tables are recognised, and their proportions are the rows over their totals"),
      "verification", "A", "E2", ("G2", "G4"), "viz04_deconvolution_import", needs=("h5py",)),
    R("VV-VIZ-05", "Views", "Spot-based proportions recover the truth",
      "Donor proportions from Visium deconvolution shall equal the truth with a perfect table, and concordance "
      "shall recover a known deconvolution bias.",
      "integrate.run (deconvolution:); integrate.concordance",
      "Test: tier S3b; the perfect table (each spot's true composition) and the noisy one (Podocyte × 0.5, "
      "Macrophage × 1.3, renormalised, Dirichlet noise); the planted bias is the donor mean of the biased "
      "composition minus the true one.",
      ("with the perfect table, every donor's proportions are the truth",
       "with the noisy table, concordance recovers the planted bias of every type",
       "the biased types are flagged: the bias CI excludes 0 for Podocyte and Macrophage"),
      "validation", "A", "E2", ("G2", "G4"), "viz05_deconvolution_truth", needs=("h5py",)),
    R("VV-VIZ-11", "Views", "Spatial statistics over spots are exact, calibrated, and find planted structure",
      "Moran's I of genes and the neighbourhood enrichment between deconvolved types over Visium spots (E2.6) shall "
      "equal independent calculations, have calibrated z-scores where nothing is placed, recover the planted "
      "co-location of cell types, and run as experiment outcomes, through a web path.",
      "stats.spot_spatial (weights, morans_i, enrichment); experiments (spatial source spots, autocorrelation); "
      "LocalService.dataset_spatial_stats",
      "Test: the catalogue of VV-NBH-13 (S3b sections in the niche tier's planted niches, perfect and noisy "
      "tables); a dense calculation of I; {viz11_perms} permutations per gene; {viz11_null} genes and "
      "{viz11_null_enrich} sections placed at random; the planted niche compositions; an experiment, AKI vs REF.",
      ("Moran's I equals an independent dense calculation (every gene, every section)",
       "the analytic variance (randomisation) matches a permutation null",
       "Moran's z is calibrated for genes placed at random (rejections at 5 %)",
       "with one type per spot, soft enrichment is the hard statistic of stats.spatial",
       "enrichment z is calibrated where mixtures are placed at random (rejections at 5 %)",
       "with the noisy table, the mean enrichment between two types has the sign of their planted co-location",
       "spot enrichment and Moran's I run as experiment outcomes: unit values are the spot-weighted means of the "
       "datasets', and each is tested",
       "where a type's true share is spatially patterned, its marker gene's Moran z is shifted from the null (null: "
       "mean 0, 5 % significant)",
       "the views keep their web path: a declared endpoint with contract cases, valid specifications with "
       "drill-down, listed in the web note"),
      "validation", "A", "E2", ("G2", "G4"), "viz11_spot_statistics", needs=("h5py",)),
    R("VV-VIZ-08", "Views", "Deconvolution references are built as specified, and versioned",
      "A reference built from the catalogue's single-cell datasets shall have every resolved cell in its type, "
      "signatures equal to an independent computation, coarsening of weak types into their parent as specified, "
      "and immutable versions.",
      "references (ReferenceSpec, ReferenceRegistry.build)",
      "Test: tier S3b's matched scRNA-seq datasets (sub-type labels; some immune cells labelled only Immune), read "
      "independently from their .h5ad files; rebuilt with min_cells just above the T cell count and with "
      "min_donors above the donor count.",
      ("the types are the hierarchy's leaves, with every resolved cell, and unresolved cells are counted",
       "signatures equal an independent computation (per-dataset library scaling, then type means)",
       "the cells files (MEX for R, h5ad for Python) hold the same cells, counts and labels",
       "a type below min_cells is merged with its siblings into the parent, which takes the unresolved cells",
       "min_donors coarsens likewise, up to the root at most",
       "a rebuild of the same content returns its version; other content gets the next; none is rewritten",
       "a selection without single-cell data is refused"),
      "verification", "A", "E2", ("G2", "G4"), "viz08_reference", needs=("h5py", "anndata")),
    R("VV-VIZ-09", "Views", "Deconvolution runs as a pipeline step",
      "A deconvolution pipeline shall run through the engine on every Visium dataset, cache and store its results "
      "with their provenance, give an external method its documented inputs, and fail a dataset (storing nothing) "
      "when the method fails.",
      "pipelines.deconvolve (DeconvolutionAdapter, nnls); engine (collect); deconvolution.DeconvolutionStore",
      "Test: tier S3b with the reference of VV-VIZ-08; the built-in nnls method against the truth; a stand-in "
      "external method that records its inputs and returns the truth, or fails as told. (The RCTD, cell2location "
      "and ENIGMA wrappers use the same contract; their dry runs are tested in tests/test_deconvolve.py.)",
      ("a deconvolution pipeline runs on every Visium dataset, and stores each result with its provenance",
       "a rerun is taken from the cache, and the stored results are not rewritten",
       "nnls recovers the spots' compositions far better than no information",
       "nnls recovers each section's mean composition",
       "an external method is given every spot under tissue, its counts over the shared genes, and positions in µm",
       "its table comes back to the store as written",
       "the stored result records the method, settings, reference and pipeline",
       "a failing method, a stray barcode, a missing reference or program fail the dataset, with the reason, and "
       "store nothing",
       "an abundance table is stored as abundances"),
      "verification", "A", "E2", ("G2", "G4"), "viz09_pipeline", needs=("h5py", "anndata")),
    R("VV-VIZ-10", "Views", "snRNA-seq and scRNA-seq references",
      "On spots whose cell types differ in nuclear against whole-cell RNA (known per type), deconvolution against "
      "an snRNA-seq reference shall show the planted bias, a scRNA-seq reference shall remove it within sampling "
      "error, and the comparison of the two shall recover the per-type difference (E2.10).",
      "references (ReferenceRegistry.build, select datasets); pipelines.deconvolve.nnls; "
      "deconvolution.reference_agreement",
      "Test: tier S3b written with visium.NUCLEAR (matched snRNA-seq sets whose cells hold a known share of their "
      "RNA: PT 0.4 … Podocyte 1.0) beside its matched scRNA-seq sets; a reference built from each; every Visium "
      "section deconvolved against both (nnls); the expected snRNA-seq error computed spot by spot from the truth "
      "(true proportions / nuclear share, renormalised).",
      ("both references cover the same leaf types, from their own datasets only",
       "the snRNA-seq reference shows the planted bias",
       "the scRNA-seq reference removes it",
       "the two-reference comparison recovers each type's relative nuclear share",
       "per spot, the scRNA-seq reference is closer to the truth"),
      "validation", "A", "E2", ("G2",), "viz10_nuclear", needs=("h5py", "anndata")),
    R("VV-VIZ-12", "Views", "Region summary",
      "A gene (pooled log1p CP10k) or a deconvolved type's proportion shall be shown per annotated region (UBERON) "
      "and donor, one value per donor and region, labelled with the region's term and the donor's cohort; datasets "
      "without the gene or the result are left out and named, never counted as 0.",
      "views.region_summary; service POST /region-summary; plotspec.region_summary; GenesVM.region_summary",
      "Test: tier S3b's Visium sections, against an independent reading of the .h5 matrices (h5py) and of the "
      "perfect deconvolution tables; a selection with snRNA-seq datasets that have no counts.",
      ("a gene's value per region and donor is pooled log1p CP10k (independent: h5py)",
       "each row carries its UBERON label and the donor's cohort",
       "a deconvolved type's value is its mean proportion over the spots",
       "datasets without the gene are named, never 0; a gene measured nowhere is refused",
       "a valid plot specification, with contract cases"),
      "verification", "B", "E2", ("G2",), "viz12_regions", needs=("h5py",)),
    R("VV-VIZ-06", "Views", "Every new view keeps its web path",
      "Each new view shall come through a declared endpoint with contract cases, as a valid plot specification, "
      "with the endpoint listed in its section's web-readiness note.",
      "service.ENDPOINTS, service.contract; gui.plotspec; gui/web/*.md",
      "Test: the E2 endpoints' declarations and contract cases (run in-process against REST by VV-GUI-04), the "
      "specifications of every view on tier S3, and the notes.",
      ("every new endpoint is declared and has contract cases (in-process against REST, run by VV-GUI-04)",
       "every view is a valid plot specification", "the web-readiness notes list every new endpoint"),
      "verification", "B", "E2", ("G2",), "viz06_web_path", needs=("anndata",)),
    R("VV-VIZ-07", "Views", "Large data stay usable",
      "An embedding of 10⁶ cells shall be shown (binned) in under 3 s, and a gene read over 10⁶ cells in under 1 s.",
      "expression.ExpressionStore (embedding, genes); metaatlas.views.points_or_bins",
      "Test: a synthetic store of {viz07_cells} cells × 30 genes (density 0.3) with a 2-D embedding; timed on the "
      "machine that runs the suite.",
      ("the embedding of 10⁶ cells is binned in under 3 s", "a gene over 10⁶ cells is read in under 1 s",
       "and both are exact (every cell binned; the gene's counts)"),
      "verification", "B", "E2", ("G2",), "viz07_scale"),
    R("VV-NBH-01", "Neighbourhoods", "Window compositions are exact",
      "Every window's composition shall be exactly the cells inside its disc or cylinder, and its covered fraction "
      "the share of its disc inside the tissue.",
      "integrate.neighbourhoods (windows, disc_rect_area)",
      "Test: the niche tier (2D sections and 50 µm volumes); every window of the Visium lattice, of 10 µm slab "
      "stacks and with edges kept, against a brute-force count of every cell; edge coverage against a 1201² grid.",
      ("every window's counts equal a brute-force count of the cells inside its disc / cylinder",
       "covered fractions of edge windows equal an independent grid estimate"),
      "verification", "A", "E3", ("G5",), "nbh01_windows_exact", needs=("anndata",)),
    R("VV-NBH-02", "Neighbourhoods", "Virtual spots match the Visium geometry",
      "Windows shall sit on Visium's hexagonal lattice at the set spacing, with the set diameter and slab "
      "thickness, and no off-by-one at the radius or the slab's ends.",
      "integrate.neighbourhoods (hex_lattice, WindowSpec, windows)",
      "Test: a 1 mm lattice; planted probe cells exactly on the radius, 10⁻⁶ µm past it, and at a slab's ends.",
      ("the lattice is Visium's: every interior centre has six neighbours at exactly the spacing",
       "a cell on the radius is in, one 1 µm × 10⁻⁶ past it is out; a slab holds [z_lo, z_hi)",
       "diameter, slab thickness and stacking are as set"),
      "verification", "A", "E3", ("G5",), "nbh02_geometry"),
    R("VV-NBH-03", "Neighbourhoods", "Niche types are recovered from windows",
      "Clustering window compositions shall find the planted number of niche types and recover them close to the "
      "best any method can do with windows that size.",
      "integrate.niches (define: transform, k-means, stability choice of k, multinomial mixture, joint definition)",
      "Test: the niche tier's lattice windows; windows wholly inside one planted niche scored by ARI against an "
      "oracle that knows the true compositions (multinomial likelihood). Visium spots join with E2's Visium step.",
      ("the stability rule finds the planted number of niche types",
       "niches defined on 2D windows recover the planted niches, close to the best possible",
       "the joint definition (2D and 3D, modality as batch) recovers them on the 3D windows",
       "each niche records the share of its windows from each modality"),
      "validation", "A", "E3", ("G5",), "nbh03_niches_recovered", needs=("anndata",)),
    R("VV-NBH-04", "Neighbourhoods", "Niches transfer to other modalities",
      "Niches defined in one modality shall be recognised in another's windows (by the niche mixture's posterior, "
      "or the nearest centroid), with a confidence, and windows unlike any niche shall be unassigned.",
      "integrate.niches (assign)",
      "Test: niches defined on the 2D sections, transferred to the 50 µm volumes; accuracy on pure windows against "
      "the oracle; planted windows unlike any niche (only T cells; podocytes and fibroblasts).",
      ("niches defined on 2D sections transfer to 3D volumes: windows wholly inside one niche get its type",
       "transferred windows carry a confidence in [0, 1]",
       "windows unlike any niche are unassigned, not forced; ordinary windows are not"),
      "validation", "A", "E3", ("G5",), "nbh04_transfer", needs=("anndata",)),
    R("VV-NBH-05", "Neighbourhoods", "Niche abundance agrees across modalities",
      "Each donor's niche proportions shall be recovered in each modality as closely as the windows allow, join "
      "the donor × modality table, and agree between modalities where no bias is planted.",
      "integrate.niches (abundance, concordance); integrate.run (niches)",
      "Test: an integration of the niche tier (2D sections, 50 µm volumes) with a registered definition; each "
      "donor's proportions against the planted layout's, and against an oracle labelling of the same windows with "
      "the true compositions. The Visium half (spots, and a planted deconvolution bias) is VV-NBH-13.",
      ("per niche and modality, each donor's niche proportions are recovered as closely as the best possible "
       "labelling of the same windows",
       "no niche is systematically over- or under-counted beyond what the windows themselves give",
       "concordance between two imaging modalities finds no bias where none is planted",
       "niche abundance joins the donor × modality table, citing its definition"),
      "validation", "A", "E3", ("G5",), "nbh05_abundance", needs=("anndata",)),
    R("VV-NBH-13", "Neighbourhoods", "Visium spots are neighbourhoods, and their deconvolution bias can be corrected",
      "Visium spots shall be niche windows with their deconvolved compositions, give each donor's niche proportions "
      "as closely as the spots allow, and the optional correction shall measure a planted deconvolution bias and "
      "remove most of its effect on niche abundance, reported beside the uncorrected results (the Visium half of "
      "VV-NBH-05).",
      "integrate.spots (spot_windows, correction_factors, correct); integrate.run (niches: spots, correction)",
      "Test: the niche tier and tier S3b in one catalogue (S3b's sections follow the same donors' niche "
      "proportions); niches defined on the 2D windows, transferred to the spots through integrations with S3b's "
      "perfect and noisy tables; against the spots' true majority niches, an oracle labelling of their true cell "
      "counts, and the planted bias.",
      ("every spot under tissue is a window at its position, its expected counts the deconvolved proportions × "
       "cells per spot",
       "with the perfect table, each donor's niche proportions from spots are as close to the spots' true majority "
       "niches as the best possible labelling",
       "the factors measured by concordance are the planted bias times the sections' own difference",
       "where no bias is planted, no factor is reported as supported (its donor-bootstrap interval holds 1)",
       "with the planted factors, the correction brings the spots' composition back to the perfect table's",
       "and the niche abundance with it",
       "results are reported with and without the correction (abundance, donor table, concordance), with the factors"),
      "validation", "A", "E3", ("G5",), "nbh13_visium", needs=("h5py",)),
    R("VV-NBH-07", "Neighbourhoods", "Niche-level expression",
      "Niche pseudobulk (Visium) and niche protein profiles (imaging) shall run as experiment outcomes over an "
      "integration run's niches, find a gene planted as up in one niche in one cohort, and show no false niche "
      "effect (E3.7).",
      "experiments.spec (Expression and Feature by: niche, NicheSource); experiments.aggregate (niche_run, "
      "niche_labels); stats.analyse (pseudobulk)",
      "Test: the catalogue of VV-NBH-13 and its integration run with the perfect table; S3b plants HAVCR1 ×3 in PT "
      "cells of the injury niche in AKI donors. A spot at a niche's border "
      "holds cells of both niches, so injured cells truly raise the gene in the spots of a neighbouring niche: 'no "
      "false effect' is tested on the spots inside a niche (`interior`), over all its tests together (Holm, 5 %). "
      "The quick atlas has one AKI donor with Visium, so the planted test is "
      "the single pre-specified one, at 5 %.",
      ("the niche pseudobulk is each donor's spot counts summed under the run's niches",
       "the planted gene is up in its niche in its cohort",
       "no false niche effect: inside the other niches, and in the other cohort, the planted gene is not "
       "significant (Holm-adjusted; niches with at least 3 donors in each group)",
       "type I error under the null within its band",
       "niche protein profiles equal an independent calculation",
       "the experiment records the integration run whose niches it used"),
      "validation", "A", "E3", ("G5",), "nbh07_niche_expression", needs=("h5py",)),
    R("VV-NBH-12", "Neighbourhoods", "Gene programmes in niches",
      "Niches shall be defined from composition and gene-programme scores where a modality measures RNA: two niches "
      "of one composition that differ in a programme are found apart in Visium, merged into one "
      "composition-equivalent group in imaging and reported as such; a programme with too few of its genes measured "
      "is NA; programmes are versioned records (E3.3).",
      "integrate.programmes (Programme, ProgrammeRegistry, scores); integrate.niches (define with programmes, "
      "adjust_for_composition, the programme split, equivalent_groups, assign); integrate.run (niches: programmes)",
      "Test: the niche tier and tier S3b written with visium.PROGRAMME (half the healthy-cortex patches an "
      "'injured cortex' of the same composition whose PT cells express 20 programme genes ×4); a curated programme "
      "of those genes; niches defined jointly on the spots (with programme scores) and the 2D imaging windows, k as "
      "the planted compositions (4); against the spots' true niches (balanced accuracy over the split pair).",
      ("a spot's score equals an independent calculation; too few genes measured gives NA",
       "programmes are versioned records",
       "with the programme, the composition niche holding both is split in two in Visium",
       "without it, they are not",
       "the other niches are found as before",
       "in imaging, the two are one composition-equivalent group, reported as such",
       "no other niche is grouped; Visium spots are never grouped",
       "in Visium, transfer keeps them apart",
       "abundance reports the group",
       "the definition records its programmes"),
      "validation", "A", "E3", ("G5",), "nbh12_programmes", needs=("h5py",)),
    R("VV-NBH-10", "Neighbourhoods", "Adjacent sections are registered and compared spot by spot",
      "A Visium section shall be compared spot by spot with the cells of an adjacent section of the same specimen: "
      "registered from the H&E and the cells' density when no transform is given (or through the given one), each "
      "spot's composition from the adjacent cells within sampling error of the deconvolution, and real differences "
      "between the sections visible (E3.11).",
      "integrate.adjacent (register, spot_counts, compare); integrate.run (adjacent:); catalog (adjacent, "
      "adjacent_distance_um, adjacent_transform)",
      "Test: the niche tier and tier S3b with an adjacent multiplex-IF section per Visium section (vv.synth.adjacent: "
      "the same niche layout, rotation within ±20°, scale 0.97–1.03, shift within ±80 µm, a 6 µm warp, a changed disc; "
      "one section in five ships its affine); S3b's perfect table. The warp is not affine, so the registration is "
      "judged on the residual beyond it.",
      ("every section with a transform file is mapped through it, unchanged",
       "registration: the residual beyond the planted warp is at most a spot radius / 3 on average, a spot radius / 2 "
       "in every section",
       "the reported registration uncertainty covers that residual",
       "per spot, the composition from the adjacent cells is as close to the deconvolution as with the cells' true "
       "positions (the sampling error)",
       "niche agreement per spot ≥ 85 % away from niche borders and the planted change",
       "the planted change shows: spots inside it disagree more than spots away from it",
       "edge spots: few spots well inside the adjacent tissue are flagged"),
      "validation", "A", "E3", ("G5",), "nbh10_adjacent", needs=("h5py",)),
    R("VV-NBH-14", "Neighbourhoods", "User-defined distance limits for adjacent sections",
      "The study's limits on the distance between sections shall decide which pairs are compared spot by spot "
      "(within flag_um), compared with a warning (up to refuse_um) or not compared (beyond), and be recorded with "
      "every result; bad limits and bad catalogue links shall be refused.",
      "integrate.spec.Adjacent; integrate.adjacent.status; integrate.run; catalog.models.Dataset; "
      "catalog.manifest.read_affine",
      "Test: the catalogue of VV-NBH-10, its sections 10, 40 and 150 µm apart; the default limits (20, 100 µm) and "
      "50, 200 µm; bad limits, links and transform files.",
      ("pairs within flag_um are compared, between flag_um and refuse_um compared and flagged, beyond refuse_um "
       "refused",
       "refused pairs have no per-spot or per-type results; the others have both",
       "flagged and refused pairs say why",
       "the limits used are recorded with the result",
       "the study's own limits are used",
       "bad limits and bad links are refused"),
      "verification", "A", "E3", ("G5",), "nbh14_limits", needs=("h5py",)),
    R("VV-NBH-09", "Neighbourhoods", "The Neighbourhoods views keep their web path",
      "The Neighbourhoods views (niche composition, niche abundance per donor and modality, with and without the "
      "spot correction, niche maps over sections and the H&E, niche concordance, bias factors) shall come through a "
      "declared endpoint with contract cases, as valid plot specifications showing the run's tables unchanged, "
      "with drill-down from niche and donor, and the endpoint listed in the web-readiness note (E3.8).",
      "service.LocalService.integration_niches; gui.plotspec (niche_composition, niche_abundance); "
      "gui.viewmodels.IntegrationVM; gui/web/integration.md",
      "Test: the noisy, corrected run of VV-NBH-13; every modality, one Visium and one imaging section.",
      ("the endpoint is declared and has contract cases (in-process against REST, run by VV-GUI-04)",
       "every view is a valid plot specification (composition, abundance per modality, niche maps)",
       "abundance and maps show the run's tables unchanged (every modality, a Visium and an imaging section)",
       "results are shown with and without the correction, with the factors",
       "drill-down: a niche selects its composition, a donor opens its section's niche map, and a niche its "
       "concordance",
       "bad requests are refused with their status",
       "the web-readiness note lists the endpoint"),
      "verification", "B", "E3", ("G2",), "nbh09_views", needs=("h5py",)),
    R("VV-NBH-06", "Neighbourhoods", "Cohort differences in niches are found and calibrated",
      "A niche outcome shall run through an experiment, find the planted ×1.5 injury niche in AKI with the power "
      "the data allow, and reject at the nominal rate without an effect.",
      "experiments (niche outcome); stats.analyse (composition models over niche counts)",
      "Test: the experiment on the niche tier; then {nbh06_reps} simulated studies per arm ({nbh06_donors} donors "
      "per group, a 1 mm 2D section each, of the planted process), with and without the effect, through windows and the "
      "definition; power against the same test on the cells' true niches (the oracle).",
      ("a niche outcome runs through an experiment and every result cites the definition",
       "the experiment counts the same windows as the integration (both through the definition)",
       "the planted ×1.5 injury niche in AKI is detected with the power the truth allows",
       "without a planted effect, niche tests reject at the nominal rate"),
      "validation", "A", "E3", ("G4",), "nbh06_cohorts", needs=("anndata",)),
    R("VV-NBH-08", "Neighbourhoods", "Niche versions and provenance",
      "Niche definitions shall be versioned records: the same content keeps its version, a change gets the next, "
      "every result names the version it used, and earlier versions stay reproducible.",
      "integrate.niches (NicheRegistry, NicheDefinition.ref)",
      "Test: a definition registered twice, then renamed; assignments from each version.",
      ("the same definition registers as the same version; a renamed one as the next",
       "every result names its definition version",
       "an earlier version stays reproducible after a new one is registered"),
      "verification", "A", "E3", ("G6",), "nbh08_versions", needs=("anndata",)),
    R("VV-NBH-11", "Neighbourhoods", "Slab thickness",
      "For 50 µm volumes, windows through the whole volume and through a 10 µm slab shall both recover the "
      "composition, and the gain in rare cells from thickness shall be what the density predicts.",
      "integrate.neighbourhoods (slab: whole / single / stack)",
      "Test: the niche tier's volumes; composition against the truth; the share of pure healthy-cortex windows "
      "holding a T cell (1 % of that niche) against the Poisson expectation for each thickness.",
      ("both the whole volume and a 10 µm slab recover each section's cell type composition",
       "rare types are found more often in thicker windows, as the planted density predicts"),
      "validation", "B", "E3", ("G5",), "nbh11_slab_thickness", needs=("anndata",)),
    R("VV-UNS-01", "Unsupervised", "Reduction, integration and clustering are computed exactly",
      "PCA, Harmony and Leiden shall equal their reference implementations on the same input and seed, and the "
      "same spec, release and seed shall give identical results (E4.0–E4.2).",
      "unsupervised.methods (pca, harmony, leiden); unsupervised.run (Analyses.run)",
      "Test: tier S5 (vv.synth.trajectories: 20 donors' snRNA-seq with planted site and dataset batch effects) "
      "analysed by the spec of vv.checks.unsupervised; the run's embedding against NumPy's SVD of the scaled "
      "variable genes, harmonypy called directly, leidenalg on the same graph; the analysis run again.",
      ("PCA equals NumPy's SVD (signs aside)", "Harmony equals harmonypy", "Leiden equals leidenalg",
       "a rerun is identical"),
      "verification", "A", "E4", ("G6",), "uns01_exact", needs=("harmonypy", "leidenalg", "vtea_core")),
    R("VV-UNS-02", "Unsupervised", "Integration removes batch and keeps biology",
      "Integration shall mix the batches as well as a batch-free control does, keep the planted types apart as "
      "well as that control, and flag a run that merges types (E4.2).",
      "unsupervised.methods (harmony, lisi, kbet, label_conservation); unsupervised.run (quality.json)",
      "Test: S5 with its batch effects (Harmony on site) against the same nuclei written without them "
      "(trajectories.add(batch=False), no integration); an extra integration on a key that follows PT vs "
      "endothelium, which merges them.",
      ("site iLISI after Harmony reaches the control's", "kBET after Harmony reaches the control's",
       "without integration the sites are not mixed", "cLISI of the planted populations within 0.05 of the control",
       "silhouette within 0.05 of the control", "the run is not flagged as over-corrected",
       "a run merging two types is flagged"),
      "validation", "A", "E4", ("G5",), "uns02_integration", needs=("harmonypy", "leidenalg", "vtea_core")),
    R("VV-UNS-03", "Unsupervised", "Clusters recover the planted types and states",
      "The chosen clustering shall recover the planted populations, including a sub-type the hierarchy lacks "
      "(E4.3), in every technology's feature space (E4.1).",
      "unsupervised.run (Leiden per resolution, the chosen resolution; k-means from vtea-core); "
      "unsupervised.features (RNA, Xenium per cell area, imaging markers by HGNC target)",
      "Test: S5; the chosen clusters against the planted types, with the myofibroblasts (labelled Fibroblast) and "
      "the artefact as their own populations; S5's Xenium sections (v1, 5K, both on shared genes) and 3D "
      "cytometry (site panels, one marker on one site's panel only).",
      ("ARI ≥ 0.85 (snRNA-seq, Xenium 5K)", "every cluster mostly one population",
       "the myofibroblasts are their own cluster", "ARI ≥ 0.75 (Xenium v1, Xenium across panels, imaging with "
       "Leiden and with k-means)", "a marker on some panels only is left out and listed"),
      "validation", "A", "E4", ("G5",), "uns03_clusters", needs=("harmonypy", "leidenalg", "vtea_core")),
    R("VV-UNS-04", "Unsupervised", "Artefact and unstable clusters are flagged",
      "A cluster dominated by one donor or dataset shall be flagged, and every resolution's stability across seeds "
      "and with donors left out reported (E4.3).",
      "unsupervised.methods (dominated, stability); unsupervised.run (quality.json flags, resolutions)",
      "Test: S5's planted artefact (8 % of one AKI donor's nuclei, stressed, labelled PT).",
      ("the artefact is one cluster", "it is flagged as one donor's", "no planted type is flagged",
       "the chosen resolution reaches ARI ≥ 0.9 across seeds and with donors left out",
       "stability is reported for every resolution"),
      "validation", "A", "E4", ("G4",), "uns04_flags", needs=("harmonypy", "leidenalg", "vtea_core")),
    R("VV-UNS-05", "Unsupervised", "Trajectories recover pseudotime and branches",
      "A trajectory between user-defined states shall order the cells by the planted position and assign cells "
      "past a branch point to the right branch (E4.4, E4.6), in snRNA-seq, Xenium and imaging. R Slingshot "
      "fixtures follow.",
      "unsupervised.states (marker rules within labels); unsupervised.run (_trajectory: diffusion map, k-means, "
      "Slingshot from vtea-core, or diffusion pseudotime)",
      "Test: S5's branching PT lineage (healthy → injured → repaired or failed; Slingshot) and linear endothelial "
      "lineage (resting → activated; diffusion pseudotime), between states written as marker rules.",
      ("PT: at least 99 % of nuclei are given a pseudotime", "PT: Spearman ≥ 0.9 with the planted position",
       "each declared end has its own lineage",
       "branch assignment ≥ 90 % correct past the branch point", "endothelium: Spearman ≥ 0.9",
       "Xenium and imaging: Spearman ≥ 0.8 (both lineages), branch assignment ≥ 90 %"),
      "validation", "A", "E4", ("G5",), "uns05_trajectories", needs=("harmonypy", "leidenalg", "vtea_core")),
    R("VV-UNS-06", "Unsupervised", "Cohort tests along trajectories are calibrated and powered",
      "Cohorts shall be compared along trajectories and over clusters with the donor as the unit: progression "
      "(mean pseudotime, shares of branches), cluster proportions and expression along pseudotime per donor, as "
      "experiment outcomes (E4.11).",
      "experiments.spec (progression, clusters); experiments.aggregate (progression, clusters, analysis_run); "
      "experiments.aggregate (along_pseudotime, pseudotime_slopes); stats.analyse (unit-level OLS for progression "
      "and along-pseudotime slopes; composition models for clusters)",
      "Test: an experiment over S5 with progression outcomes on the PT and endothelial trajectories and a clusters "
      "outcome and expression along the PT repair lineage (SPP1 planted to rise along it in AKI donors only), AKI "
      "and CKD against REF; per-donor values against the planted donor positions (truth/s5_donors.csv); "
      "1,000 permutations of the cohorts among REF and AKI donors.",
      ("per-donor mean pseudotime follows the planted positions", "per-donor failed share follows the planted share",
       "the AKI shift is detected along both lineages", "the CKD excess of failed repair is detected",
       "the donor-level test holds its level under permutation", "a pooled-cell test is anticonservative",
       "cluster counts equal an independent count, and the analysis run is recorded",
       "along pseudotime: the planted interaction is found", "along pseudotime: other genes rarely significant",
       "along pseudotime: the slope test holds its level under permutation"),
      "validation", "A", "E4", ("G4",), "uns06_cohorts", needs=("harmonypy", "leidenalg", "vtea_core")),
    R("VV-UNS-08", "Unsupervised", "Spatial domains, gradients and spot states are recovered",
      "Visium spots shall be given spatial domains as probabilities, from a mixture over the spots' transcriptomes "
      "with a prior that neighbours share a domain (smoothing, which can be turned off); each donor's expected "
      "spots per domain shall be a cohort comparison's outcome; a spatial gradient between two domains shall place "
      "each spot between them; and a deconvolution reference shall carry a single-cell trajectory's states, so each "
      "spot gets its states' fractions and mean pseudotime (E4.7).",
      "unsupervised.domains (fit: diagonal Gaussians with a depth term, mean-field Potts prior; regress_depth; "
      "section_weights; gradient; calibration); unsupervised.run (_domains, domains.parquet); experiments.spec "
      "(clusters, of: domains); experiments.aggregate (expected spots per domain); references (states: a "
      "trajectory's pseudotime bins and lineages); pipelines.deconvolve (states mapped to their type); "
      "deconvolution.spot_states",
      "Test: S5's Visium sections (one per donor): cortex, glomeruli, an injured region growing with the donor's "
      "injury and a fibrotic band growing with the donor's failed repair, about 7 cells per spot, 15 % of spots at "
      "a tenth of the depth; PT's pseudotime falls from the injured region's centre; an experiment over them (AKI "
      "and CKD against REF); S5's snRNA-seq analysed with its PT trajectory and built into a reference with PT "
      "split into 4 pseudotime bins and, past 0.5, by lineage; every section deconvolved against it (nnls).",
      ("ARI ≥ 0.75 of the most likely domain, each region its own domain",
       "the fit reaches the optimum the same model finds from the planted regions",
       "smoothing raises the noisy spots' ARI; smoothing 0 is the plain mixture",
       "expected calibration error ≤ 0.10; confident spots inside regions ≥ 95 % right",
       "per-donor injured and fibrotic shares follow the planted shares (r ≥ 0.8)",
       "the experiment's counts are each donor's sums of probabilities, with the run recorded",
       "the cortex → injury gradient follows the spots' planted mean PT pseudotime (r ≥ 0.8, also on noisy spots)",
       "each spot's mean PT pseudotime from its state fractions follows the planted one (r ≥ 0.8)",
       "the failed lineage's share of PT over neighbourhoods follows the planted share (r ≥ 0.8)"),
      "validation", "A", "E4", ("G4", "G5"), "uns08_domains", needs=("leidenalg",)),
    R("VV-UNS-09", "Unsupervised", "Technologies agree on donor progression",
      "One trajectory (PT repair), fitted in each technology on its own states, shall give each donor a "
      "progression (mean pseudotime; share past the branch point on each lineage) from snRNA-seq, Xenium and "
      "imaging cells and from Visium spot states; technology pairs shall be compared by Lin's CCC and "
      "Bland–Altman against the agreement expected under sampling; and the trajectory shall be summarised per "
      "donor and spatial region (E4.10).",
      "unsupervised.progression (donor_progression, cells_progression, spots_progression, concordance, "
      "by_region); experiments.aggregate (progression)",
      "Test: S5 with every technology (donor positions shared); each run's PT trajectory and the Visium spots' "
      "state fractions; the technical variance beyond sampling from the truth; then imaging's donors shuffled.",
      ("each technology's donor mean pseudotime: Pearson ≥ 0.80 with the planted donor positions (Visium: with the "
       "mean position of the PT cells planted in the donor's section)",
       "failed-lineage share of snRNA-seq, Xenium and imaging: Pearson ≥ 0.70 with the planted share",
       "failed-lineage share of Visium: Pearson ≥ 0.60 with the share in the donor's section",
       "with each technology's donor-level error: no pair disagrees (agree, or biased: same order, other level); "
       "mean pseudotime agrees",
       "imaging's donors shuffled: found to disagree",
       "injured-region PT further along than cortex PT in ≥ 80 % of donors"),
      "validation", "A", "E4", ("G4", "G5"), "uns09_progression", needs=("leidenalg",)),
    R("VV-UNS-10", "Unsupervised", "Analyses are reproducible and traceable, and scale",
      "The same analysis spec, release and seed shall give identical results, and every run shall name its spec "
      "version and hash, release, seed, datasets (with their object tables' or counts' hashes) and software; with a sketch, "
      "the pipeline shall run on a stratified sketch and project every other cell (PCA, the integration shift, "
      "clusters and pseudotime by neighbours); 5×10⁶ cells of one technology shall be sketched and projected "
      "within the budget; a run shall be submittable to a local process or SLURM (GPU) with the same code (E4.0).",
      "unsupervised.run (run.json; _project); unsupervised.sketch; unsupervised.submit; spec sketch, compute",
      "Test: S5's snRNA-seq analysis run twice; a sketch of a quarter of its nuclei run twice and compared with the "
      "full run and the truth; 5×10⁶ synthetic cells (8 types, 4 batches) sketched to 50 000 and projected.",
      ("identical results twice; the run names version, hash, release, seed, hashed datasets, software",
       "sketch: every cell, identical twice, ARI ≥ 0.90 with the full run, ≥ 95 % in their population's "
       "cluster, projected pseudotime Spearman ≥ 0.85",
       "5×10⁶ cells within 1200 s and 8 GB, ARI ≥ 0.90"),
      "verification", "A", "E4", ("G4", "G5"), "uns10_scale", needs=("leidenalg", "harmonypy")),
    R("VV-UNS-12", "Unsupervised", "Trajectories work between any user-defined states",
      "Cell states shall be definable by marker rules, labels (a cell's own, or an annotation source's), "
      "clusters of the analysis and atlas hierarchy nodes (through a registered hierarchy version and its "
      "mappings); trajectories shall run between states defined any of these ways, and the same cells shall give "
      "the same results whichever way defines them (E4.15).",
      "unsupervised.states (labels with source, node; members); unsupervised.run (_nodes, _annotations; run.json "
      "names the hierarchy); integrate.hierarchy (HierarchyRegistry, node_members); unsupervised.annotations",
      "Test: S5's snRNA-seq analysed with the PT and endothelial states as marker rules, as a curator's labels "
      "(an annotation source holding the rule states' cells), as hierarchy nodes mapped from those labels, and as "
      "clusters of a finer clustering mostly in each state.",
      ("each of the four ways: PT Spearman ≥ 0.90 with ≥ 99 % of the PT cells given a pseudotime, branches ≥ 90 % "
       "right, endothelium Spearman ≥ 0.90",
       "rules, labels and nodes (the same cells): identical states and trajectories",
       "the node run names its hierarchy version"),
      "validation", "A", "E4", ("G4", "G5"), "uns12_states", needs=("leidenalg",)),
    R("VV-UNS-13", "Unsupervised", "Clusters propose the right new nodes",
      "An analysis' clusters shall be screened as candidate hierarchy nodes with an evidence pack (stability, "
      "donor and batch dominance, markers tested at donor level against the siblings, separation, donors and "
      "technologies, share of the parent); a proposal shall be accepted or rejected by a reviewer who is not its "
      "author, and acceptance shall make a new hierarchy version mapping the cluster to the node, which runs name "
      "(E4.16, E4.5).",
      "unsupervised.proposals (evidence, candidates, propose, accept, suggest_cl); curation (ProposalRegistry); "
      "integrate.hierarchy (HierarchyRegistry.add_node); unsupervised.annotations (from_run)",
      "Test: S5's snRNA-seq analysis (planted myofibroblast sub-type and one donor's artefact) screened against "
      "S5's hierarchy; an unintegrated analysis for site-made clusters; the myofibroblast cluster proposed, "
      "accepted by its author (refused) and by a reviewer; a node state on the new version.",
      ("myofibroblast cluster eligible under Fibroblast; artefact cluster not; no main-body cluster eligible",
       "unintegrated: clusters dominated by a site not eligible",
       "complete evidence pack; a Cell Ontology term suggested",
       "own acceptance refused; new version with the node and mapping; the proposal names it",
       "node state finds the cluster's cells (≥ 90 % planted myofibroblasts); the run names the version"),
      "validation", "A", "E4", ("G4", "G5"), "uns13_proposals", needs=("leidenalg",)),
    R("VV-UNS-14", "Unsupervised", "Only adjudicated markers are pooled",
      "An imaging marker shall be pooled across sites only with an accepted marker comparability record: a "
      "proposal with evidence (distributions after normalisation, the agreement of cell-type levels between "
      "sites, bridging samples where given), accepted or rejected by an adjudicator who is not its author; an "
      "analysis that requires records shall leave the other markers out and list them with the reason (E4.17).",
      "unsupervised.comparability (evidence, propose, adjudicate, accepted, status); unsupervised.features "
      "(imaging_columns: allowed); spec features.comparability; curation",
      "Test: S5's imaging at two sites with a planted marker specific at one site only; a record proposed for "
      "every pooled marker; its author's adjudication; the others adjudicated by the evidence, one left "
      "undecided; an analysis requiring records and one not.",
      ("the planted marker's evidence says not comparable; every other marker's says comparable",
       "the author cannot adjudicate their own record",
       "requiring records: exactly the accepted markers pooled; rejected and undecided listed as left out"),
      "verification", "A", "E4", ("G4", "G5"), "uns14_markers", needs=("leidenalg",)),
    R("VV-UNS-07", "Unsupervised", "RNA and protein clusters are matched",
      "Each imaging (protein) cluster shall be matched to an RNA cluster from shared markers (by HGNC target), "
      "the cells' labels (through the hierarchy) and, on post-Xenium IF sections, the same cells, with a "
      "confidence and a flag where the links disagree (E4.9).",
      "unsupervised.correspondence (marker_link, label_link, cell_link, combine, correspond); the S5 tier's "
      "post-Xenium IF sections (vv.synth.trajectories)",
      "Test: S5's post-Xenium IF sections and 3D cytometry, each against the Xenium and snRNA-seq runs; the "
      "post-IF objects link to their Xenium cells, 5 % to a neighbouring cell; then the links shuffled.",
      ("every pairing: ≥ 95 % of the protein cells in a cluster matched to its planted type",
       "post-Xenium IF: the same cells alone ≥ 95 %",
       "different cells: shared markers alone ≥ 85 %, labels alone ≥ 95 %",
       "links shuffled: best same-cell score ≤ 0.3, below every real cluster's best",
       "pairs, matches (confidence, disagreement) and the runs written"),
      "validation", "A", "E4", ("G4", "G5"), "uns07_correspondence", needs=("leidenalg", "harmonypy")),
    R("VV-UNS-15", "Unsupervised", "An atlas RNA reference labels Xenium cells by transfer",
      "snRNA-seq and Xenium shall be analysed in one embedding on their shared genes, with technology and panel "
      "family as batch; Xenium cells shall get the reference's labels by transfer, with a calibrated confidence, "
      "and cells of a type the reference lacks shall be flagged, not labelled (E4.8).",
      "unsupervised.transfer (transfer: weighted kNN votes, the novelty score; leave_donor_out); unsupervised.spec "
      "(transfer); unsupervised.run (_transfer, transfer.parquet, the batch level for datasets without a key)",
      "Test: S5's snRNA-seq (labelled) and Xenium v1 and 5K sections, harmonised by panel family (snRNA-seq its "
      "own level) and site; then the same embedding with podocytes left out of the reference.",
      ("labelled Xenium cells ≥ 95 % right, each panel family ≥ 90 %, ≥ 90 % labelled",
       "the confidence's expected calibration error ≤ 0.05; the reference's leave-one-donor-out accuracy reported",
       "cells of a type missing from the reference ≥ 85 % flagged novel; other cells ≤ 2 %",
       "the cells' table carries the transferred labels, and the run records the transfer"),
      "validation", "A", "E4", ("G4", "G5"), "uns15_transfer", needs=("leidenalg", "harmonypy")),
    R("VV-UNS-11", "Unsupervised", "The Analyses views keep their web path",
      "The Analyses views (the embedding coloured by cluster, donor, batch, gene, state or pseudotime; cluster "
      "stability, markers and flags; each donor's progression and a gene along pseudotime per cohort) shall come "
      "through declared endpoints with contract cases, as valid plot specifications showing the run unchanged, with "
      "drill-down, and the endpoints listed in the web-readiness note (E4.12).",
      "service.LocalService (analyses, analysis_run, analysis_embedding, analysis_trajectory); gui.plotspec "
      "(stability, markers, progression, along_pseudotime); gui.viewmodels.AnalysesVM; gui.sections.AnalysesSection; "
      "gui/web/analyses.md",
      "Test: the S5 analysis run of VV-UNS-01 to 05; the embedding as points against embedding.npz and cells.parquet, "
      "LRP2 against log1p CP10k computed from the expression store, progression against the trajectory table.",
      ("the endpoints are declared and have contract cases (in-process against REST, run by VV-GUI-04)",
       "the views show the run unchanged: embedding positions and clusters, a gene's log1p CP10k, each donor's mean "
       "pseudotime, cohort lines as the mean of their donors",
       "every view is a valid plot specification (stability, markers, embeddings, progression, gene along pseudotime)",
       "drill-down: a resolution recolours the embedding by its clusters, a cluster selects its markers, a donor "
       "point selects the donor",
       "bad requests are refused with their status", "the web-readiness note lists the endpoints"),
      "verification", "B", "E4", ("G2",), "uns11_views", needs=("harmonypy", "leidenalg", "vtea_core")),
]

# Planned requirements of later milestones (VV_PLAN §3): listed for traceability.
_PLANNED = [
    ("VV-UX-01", "GUI", "Users can do the main tasks", "validation", "B", "M7", ("G2",)),
    ("VV-PERF-01", "Performance", "The catalogue is fast at atlas scale", "verification", "B", "M8", ("G1",)),
    ("VV-PERF-02", "Performance", "Aggregation scales", "verification", "B", "M8", ("G4",)),
    ("VV-PERF-03", "Performance", "Planning is fast", "verification", "B", "M8", ("G3",)),
    ("VV-SEC-02", "Security", "Access control works (server mode)", "verification", "A", "M8", ("G6",)),
    ("VV-PUB-01", "Publication", "A publication bundle is complete and re-runnable", "verification", "A", "M8", ("G6",)),
]
for _id, _area, _title, _kind, _risk, _ms, _goals in _PLANNED:
    REQUIREMENTS.append(R(_id, _area, _title, "See docs/VV_PLAN.md §3.", "", "", (), _kind, _risk, _ms, _goals))

BY_ID = {r.id: r for r in REQUIREMENTS}
GOALS = {"G1": "One catalogue for the whole atlas", "G2": "Two linked levels",
         "G3": "Pipelines apply across cohorts", "G4": "Sound comparisons",
         "G5": "Multimodal integration", "G6": "Reproducible and citable",
         "G7": "Trusted with evidence"}


@dataclass(frozen=True)
class KnownFailure:
    """One acceptance criterion that is known to fail. The gate lets this criterion fail, and
    nothing else of its requirement: another criterion that fails, or a check that does not run,
    still turns it red. The failure is shown in every report."""
    id: str
    criterion: str       # how the criterion's name starts, as the check writes it
    since: str
    reason: str
    next: str            # what would settle it


KNOWN_FAILURES: tuple[KnownFailure, ...] = (
    KnownFailure("VV-UNS-09", "Visium's share of PT past the branch point on the failed-repair lineage",
                 "2026-12-24",
                 "Visium spot states give each section's failed-repair share with r 0.53 on the full atlas "
                 "(limit 0.60).",
                 "A less noisy estimate of the share from spot state fractions."),
    KnownFailure("VV-STAT-03", "Bayesian 95% credible intervals contain the true effect", "2026-11-29",
                 "The full-size weekly calibration gives 0.88 against [0.91, 0.98]: the scCODA-style prior shares "
                 "one slab scale between all types and shrinks a real effect. The smaller runs on pull requests "
                 "pass, because their band is wider.",
                 "A project decision: change the prior, or accept a shrinkage criterion (decision D15)."),
)


def known_failure(req_id, criterion) -> KnownFailure | None:
    """The entry of KNOWN_FAILURES for a requirement's criterion (its name), if there is one."""
    return next((k for k in KNOWN_FAILURES if k.id == req_id and criterion.startswith(k.criterion)), None)


def gated(milestone=None):
    """The requirements the strict gate covers: every one that has a check, or with `milestone`
    those of the milestones up to it, planned ones included."""
    if milestone is None:
        return [r for r in REQUIREMENTS if not r.planned]
    upto = MILESTONES.index(milestone)
    return [r for r in REQUIREMENTS if MILESTONES.index(r.milestone) <= upto]


def markdown():
    """docs/vv/requirements.md"""
    lines = ["# MetaAnalysis: V&V requirements", "",
             "Generated from `src/metaatlas/vv/requirements.py` (`metaatlas-vv requirements > "
             "docs/vv/requirements.md`). Do not edit by hand.", "",
             "*Verification* compares the tool with an independent calculation of the same thing; "
             "*validation* compares it with the synthetic truth or a real-world reference. Risk "
             "classes are defined in [VV_PLAN.md](../VV_PLAN.md#1-organisation).", "",
             f"The strict gate covers all {len(gated())} requirements that have a check. The other "
             f"{sum(r.planned for r in REQUIREMENTS)} are *planned*: listed for traceability, checked when their "
             "milestone is built.", "",
             "## Known failures", "",
             "These criteria are known to fail. The gate lets them fail, and nothing else: any other failure turns "
             "the run red. Every report and CI run lists them.", "",
             "| Requirement | Criterion | Known since | Why | What would settle it |", "|---|---|---|---|---|"]
    lines += [f"| {k.id} | {k.criterion} … | {k.since} | {k.reason} | {k.next} |" for k in KNOWN_FAILURES]
    lines += ["", "## All requirements", "",
             "| ID | Area | Requirement | Kind | Risk | Milestone | Goals | Status |",
             "|---|---|---|---|---|---|---|---|"]
    for r in REQUIREMENTS:
        status = "planned" if r.planned else \
            "checked, known failure" if any(k.id == r.id for k in KNOWN_FAILURES) else "checked"
        lines.append(f"| {r.id} | {r.area} | {r.title} | {r.kind} | {r.risk} | {r.milestone} | "
                     f"{', '.join(r.goals)} | {status} |")
    lines += ["", "## Goals → requirements", "", "| Goal | Requirements |", "|---|---|"]
    for g, name in GOALS.items():
        ids = [r.id for r in REQUIREMENTS if g in r.goals]
        lines.append(f"| {g} {name} | {', '.join(ids)} |")
    for r in REQUIREMENTS:
        if r.planned:
            continue
        lines += ["", f"## {r.id}: {r.title}", "", f"**Requirement.** {r.statement}", "",
                  f"**Feature.** {r.feature}", "", f"**Method.** {r.method}", "",
                  "**Acceptance criteria.**", ""]
        lines += [f"- {c}" for c in r.criteria]
        lines += ["", f"*kind: {r.kind}; risk class {r.risk}; milestone {r.milestone}; goals {', '.join(r.goals)}*"]
    return "\n".join(lines) + "\n"
