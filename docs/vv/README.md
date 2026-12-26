# Running the V&V suite

The program is described in [VV_PLAN.md](../VV_PLAN.md); the requirements, generated from the
code, are in [requirements.md](requirements.md).

```bash
pip install -e ".[postgres]"
metaatlas-vv all vv --strict                 # generate + run + report, SQLite
# open vv/results/report.html
```

Step by step:

```bash
metaatlas-vv generate vv/truth               # the synthetic atlas (truth); --quick for a small one
metaatlas-vv run vv/truth vv/results         # run the checks
metaatlas-vv run vv/truth vv/results-pg --db postgresql+psycopg://postgres@localhost/postgres
metaatlas-vv report vv/results               # report.html + report.md
metaatlas-vv hash vv/truth                   # SHA-256 of the truth (identical on every OS)
metaatlas-vv requirements --out docs/vv/requirements.md
metaatlas-vv merge vv/results vv/shard-a vv/shard-b   # one report from shards
```

| Option | What it does |
|---|---|
| `--quick` (`generate`, `all`) | 20 donors instead of 50 |
| `--seed N` | Another synthetic atlas |
| `--only VV-CAT-01 VV-CAT-05`, `--only UNS` | Run only some requirements: IDs, or an area's code for all of its requirements |
| `--skip VV-UNS-15`, `--skip UNS` | Leave some out, the same way |
| `--limits limits.json` | Override acceptance limits, e.g. `{"cat05_queries": 1000}`; names in `LIMITS` in `requirements.py` |
| `--db URL` | Run the catalogue checks on PostgreSQL. Each check gets its own temporary database, dropped afterwards. |
| `--strict` | Exit with status 1 unless every requirement that has a check passed; NOT RUN counts as a failure. Only a [known failure](#known-failures) may fail |
| `--milestone M1` | Gate only the milestones up to this one (default: every requirement that has a check) |

With `--only` or `--skip`, `--strict` gates over the selected requirements only. That is a shard
of the suite. `metaatlas-vv merge vv/results SHARD ... --strict` makes one report from the
shards' results folders and gates over every requirement, so one that no shard selected fails.

## Known failures

A green run means that every automated check passed, apart from the criteria listed in
`KNOWN_FAILURES` (`src/metaatlas/vv/requirements.py`). They are shown in
[requirements.md](requirements.md#known-failures), at the top of every report, and as warnings on
the page of a CI run.
- An entry covers one criterion of one requirement. If another criterion of that requirement fails,
  or its check does not run, the run is red.
- An entry gives the reason, the date and what would settle it. Adding one is a change of the
  acceptance criteria, so it needs a pull request with a reviewer (VV_PLAN §7).
- When a listed criterion passes, the run prints a note. Remove the entry once it passes on the full
  atlas. VV-STAT-03 passes with the smaller simulations of pull requests and fails in the weekly
  full-size run, so a note alone is not enough.

## In CI

**The V&V workflow** (`.github/workflows/vv.yml`) runs the suite in three shards, in parallel:
- `core`: `--skip UNS`;
- `analyses`: `--only UNS --skip VV-UNS-15`;
- `transfer`: `--only VV-UNS-15`, the longest check.

On pull requests and pushes, SQLite runs every shard and a merge job gates them. PostgreSQL runs
`core` only, because the analyses compute the same numbers on either database. The catalogue,
ingest, experiment, integration and GUI checks are the ones that exercise the database.
Nightly and on demand, PostgreSQL runs every shard too.
A pull request that changes only documentation (`docs/`, Markdown, the GUI guide and its images)
runs no shard; the merge jobs still report, so the checks pass.

The whole suite also runs as one test, `tests/test_vv.py::test_quick_suite_passes` (marked
`vv_suite`, about 13 minutes). CI's test jobs leave it out (`pytest -m "not vv_suite"`); the
`V&V suite` jobs of `.github/workflows/ci.yml` (Windows) and `macos.yml` run it on pushes to main,
nightly and on demand, where the V&V workflow does not run. Locally, `pytest -m "not vv_suite"`
skips it.

**macOS** has its own workflow (`macos.yml`). GitHub sometimes has no macOS machine free and drops a
job that never started. That turns only the macOS run red, and `macos-retry.yml` starts the dropped
jobs again, up to three attempts. After that a red macOS run means either a real failure or that
macOS was not tested: open it to see which.

**R reference values.** The weekly calibration workflow refits VV-STAT-07's fixtures with R and
compares them with the committed ones to a relative tolerance of 10⁻⁶
(`scripts/check_r_fixtures.py`), because R's last digits change between machines.

Analyses find neighbours in their embedding with KD-tree queries on every core. Set
`METAATLAS_WORKERS` to cap the cores, e.g. under a scheduler's allocation.

The full suite takes hours of CPU time, most of it in the unsupervised analyses (VV-UNS-*).

## What is in a results folder

```
results/
  report.html     the report (self-contained; open or share this one file)
  report.md       the same in Markdown
  results.json    every number: criteria, measured values, limits, timings, environment
  tables/*.csv    the evidence behind each requirement (planted errors, queries, diffs…)
  work/           the catalogues and manifests the checks made
```

## The synthetic atlas (tier S1)

`metaatlas-vv generate` writes, from one seed:

```
truth/manifest/*.csv      a complete manifest: 3 cohorts + 1 query cohort, 50 donors at
                          3 sites (partly confounded with cohort), 1–2 specimens each,
                          1–2 regions (UBERON), 1–2 datasets in 4 modalities, a data file per
                          dataset, a 7-reagent panel (DAPI + antibodies, two anti-CD3 clones)
                          and channels with HGNC targets
truth/rrid_cache.tsv      the panel's RRIDs as a curator would have resolved them (synthetic)
truth/truth/atlas.json    every parameter and the planted cohort differences
truth/truth/donors.csv    each donor's true cell type proportions (Dirichlet draws)
```

The planted-error manifests used by VV-CAT-02, VV-CAT-07 and VV-SEC-01 are made from it
(`vv/synth/errors.py`): 23 variants with one known problem each.

## Synthetic Xenium (tier S4, extension E1)

`metaatlas-vv generate TRUTH --xenium` adds Xenium bundles for the synthetic donors. They use v1-
and 5K-sized panels, in both bundle layouts, with known means, controls, a planted effect and one
poor section (`vv/synth/xenium.py`; [../xenium.md](../xenium.md)). VV-XEN-* add tier S4 to a copy of
the truth themselves, so a plain `generate` is enough to run them. They need h5py (`.[omics]`). VV-XEN-05 compares the pseudobulk models with R results
committed under `vv/fixtures/stats/pseudobulk/`. Those are rebuilt with
`scripts/make_pseudobulk_fixtures.py`, which needs R with limma and edgeR.

## Synthetic niches (extension E3)

`vv/synth/niches.py` adds two imaging datasets per donor, each laid out in planted tissue
niches:
- a 2D multiplex IF section, 1 mm square;
- a 3D volume, 50 µm thick.

The niches are healthy cortex, glomerular, injury and fibrotic, each with a known composition.
The injury niche is ×1.5 in AKI and the fibrotic niche ×1.5 in CKD. The truth is in
`truth/niches.json`, `truth/niche_donors.csv` and `truth/niches/<dataset>.csv`. VV-NBH-* add
this tier to a copy of the truth themselves.

## The adapter fixtures (M2)

`src/metaatlas/vv/fixtures/adapters/` holds tables written by the real IBIF napari and vtea-core
code for a small synthetic 3D scene (9 cells with nuclei, 3 channels, 2 time points, anisotropic
voxels): IBIF layer, px, joined and typed tables and a workspace, and a vtea-core CSV / Parquet
export with its dictionary. `versions.json` records the versions and commits that wrote them.
They are rebuilt with `scripts/make_adapter_fixtures.py` when those pins change. The checks also
make permuted-channel copies, nm / mm tables, an AnnData file and a SpatialData store at run
time. The truth is computed from the scene's labels and image with NumPy
(`vv/synth/objects.py`). VV-IO-03 needs anndata (`pip install -e ".[omics]"`) and is NOT RUN
without it.

## The experiment checks (M4)

The synthetic atlas's imaging datasets carry typed object tables, in IBIF napari's format, about
23 000 objects in all. Cells are drawn from each donor's true proportions (`truth/donors.csv`), and
marker intensities from per-type levels with donor and site effects (`truth/features.csv`).
- **VV-EXP-01 and VV-AGG-01 to 03:** check selection and aggregation against the CSV files read
  with the `csv` module, `truth/datasets.csv` and the UBERON snapshot file.
- **VV-EXP-02:** sweeps the pipeline atlas of M3.
- **VV-EXP-03:** plants designs with a known Cramér's V, and generates a second, fully confounded
  atlas.

## The pipeline checks (M3)

VV-PIPE-* and VV-EXEC-* run on a small atlas made at run time: six imaging datasets (the
synthetic scene with six seeds, as OME-TIFF) that fit the pipeline, and five that each break
the input contract one way. They need IBIF napari's processing code (`pip install --no-deps
ibif-napari …` and `.[pipelines]`). VV-PIPE-02 also needs vtea-core. Without them these
requirements are NOT RUN, which `--strict` counts as a failure. The V&V workflow installs both
at pinned commits.

- **VV-EXEC-02 (kill and resume):** kills a local run once a random number of its steps are
  cached, and keeps trying until enough kills land part-way. It needs POSIX process groups.
- **VV-EXEC-03 (executors):** runs SLURM through a stand-in `sbatch` / `squeue`
  (`metaatlas.vv.fake_slurm`), which needs bash.

## Independence

The expected values come from code that does not share logic with what is tested: manifests
are read with the `csv` module, ontology snapshots straight from their files, queries are
evaluated row by row in plain Python, and immutability is attacked with raw SQL as well as
through the ORM.
