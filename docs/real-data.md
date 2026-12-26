# Real data and people the plan waits on

Everything in metaatlas is built and verified on the synthetic atlas, which has known (planted)
effects. This page lists what only real data, or people, can provide, what each unblocks, and
the smallest amount that is enough. It was written on 2026-12-22 and is kept up to date as items
arrive.

## Before any data: governance (M0.5)

| What | Who | Why |
|---|---|---|
| De-identification rules, where data may be stored, who may access it (IRB / DUA) | PI, data steward | Decides whether real data can be used in this development environment, on a lab server, or only on an approved host. Nothing below should be shared until this is settled. |

## Data

| # | What | Minimum | Unblocks | Without it |
|---|---|---|---|---|
| 1 | **Pilot cohorts (M0.3).** The manifest spreadsheets of two cohorts (cohorts, donors, specimens, regions, datasets, files, reagents, channels, panels), their object tables (IBIF napari workspaces or measurement tables, vtea-core exports, `.h5ad`), and the cell type label sets used before | 2 cohorts, about 10 donors each, with the modalities they already have | The M1–M6 exit criteria that name pilot cohorts; checking the manifest schema and adapters against real files; the statistician's review of a pilot report (M5) | The schema and adapters are only checked against the formats as documented |
| 2 | **Xenium bundles (E1.0).** Processed output (the `outs/` folder) from the atlas releases | One bundle per distinct XOA / Xenium Ranger version among releases v6–v22.1, on both the v1 and Prime 5K panels (about 4–6 bundles); the cell table and `cell_feature_matrix` are enough, images optional | Confirming the bundle layouts the adapter reads; setting Xenium QC limits on real sections (the defaults were set on synthetic data) | The newer layout is checked on one KPMP bundle (XOA 4.0.1, with protein; December 2026). The older one (xoa1) follows 10x's published layout, untested on a real bundle |
| 3 | **A post-Xenium stain (E1.12).** IF or H&E imaged on the same section after a Xenium run, with its registration, and IBIF napari's measurements per Xenium cell | 1–2 sections; or an agreed export format with IBIF napari (its milestone X4) | Replacing the provisional `xenium cell` table format used by the RNA–protein correspondence (E4.9) | E4.9's same-cells link works on the provisional format only |
| 4 | **Visium sections with a matched snRNA-seq reference.** Space Ranger output | 3–4 sections from 2+ donors, with snRNA-seq from the same donors or cohort | Running the RCTD, cell2location and ENIGMA wrappers end to end with the packages installed (E2.5b); checking spot QC and spatial domains on real tissue | The wrappers are checked by dry runs; deconvolution is checked with imported synthetic tables |
| 5 | **Adjacent sections with known spacing (E3.11)** | 2–3 donors with sections at known distances | Shipping defaults for the "flag" and "refuse" distance limits | The limits stay user-defined with no default |
| 6 | **Imaging from two sites with shared markers (E4.17)** | The same marker (same HGNC target) stained with different clones or panels at 2 sites, on 3+ donors each | Real evidence for the first marker comparability records | The workflow is checked on a planted non-comparable marker |
| 7 | **Published results to reproduce (M8.5, VV-REAL).** 3–5 quantitative results from earlier atlas papers, with their original data | For example: one cell type proportion difference between cohorts, one 3D cytometry abundance, one imaging vs snRNA-seq comparison | The 1.0 release gate | No 1.0 release |
| 8 | **Data from two sites run through the same pipeline (M8.5)** | One modality, 5+ donors per site | The cross-site batch review with the site leads | — |
| 9 | **Replicate sections (E4.10).** Two or more sections (or libraries) from the same donor and technology | 2 per donor for 4+ donors, for each technology to compare (snRNA-seq, Xenium, imaging, Visium) | Estimating the technical variance of each donor-level summary (`progression.replicate_variance`), which the cross-technology concordance needs: without it only the cells' sampling variance is known, which underestimates the error between sections, and technologies that agree read as disagreeing (VV-UNS-09 on S5: with sampling variance alone many pairs read as disagreeing) | Concordance between technologies can't be judged on real data, only reported |

Scale (M8.1: 500 donors, 10⁸ objects) and the sketching budget (VV-UNS-10: 5 × 10⁶ cells per
technology) are tested on generated data. Real data are not needed for them.

## People

| # | Who | What | Unblocks |
|---|---|---|---|
| A | ≥ 5 test users (a curator, an analyst, a biologist) | A usability study of the GUI, about 1 hour each: the main journeys without help, then the SUS questionnaire (VV-UX-01) | The M7 exit; until then the strict V&V gate stays at M6 |
| B | A statistician | Review a pilot report (M5 exit), then re-analyse one pilot comparison independently, without seeing the tool's output (M8.5) | The M5 exit and the 1.0 gate |
| C | A domain expert | Open the datasets behind 20 random donors and judge segmentation and phenotypes (M8.5) | The 1.0 gate |
| D | Site leads | Review the batch view and adjustment (M8.5) | The 1.0 gate |
| E | The atlas's adjudicators | Accept or reject node proposals and marker comparability records (E4.16, E4.17). metaatlas enforces that the author cannot accept their own proposal; the atlas can also name its adjudicators | Using the hierarchy versions and pooled markers in real analyses |
| F | IBIF napari and vtea-core maintainers | The upstream changes in [UPSTREAM.md](UPSTREAM.md) (M0.6), and the post-Xenium export (X4) | E1.12; running IBIF napari pipelines headless in M3 |

## Decisions still open

- **Spatial units:** keep Visium niches (by cell composition, E3) and domains (by transcriptome,
  E4) as two definitions, as now, with their overlap reported; or define one joint unit.
- **Adjacent-section distance defaults:** from item 5.
