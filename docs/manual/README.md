# metaatlas user manual

metaatlas brings imaging and omics datasets of one tissue together as an **atlas**. You can:
- catalogue every donor, specimen, region and dataset, and freeze releases;
- run the same pipeline over many datasets;
- compare cohorts with the **donor** as the unit;
- put modalities side by side: multiplex IF, 3D cytometry, snRNA-seq and scRNA-seq, Xenium,
  Visium;
- find structure in the cells themselves: clusters, cell states, trajectories, and RNA–protein
  correspondence.

This manual is a tour with worked examples. Every command and output below was run on the
synthetic demo atlas that ships with metaatlas, so you can follow along without data of your own.
The topic documents in [`docs/`](..) hold the full detail, and each section links to its own.

## Contents

1. [Concepts](#1-concepts)
2. [Installing](#2-installing)
3. [Quick start: the demo atlas](#3-quick-start-the-demo-atlas)
4. [Workflow 1: catalogue an atlas and freeze a release](#workflow-1-catalogue-an-atlas-and-freeze-a-release)
5. [Workflow 2: object tables and SQL](#workflow-2-object-tables-and-sql)
6. [Workflow 3: compare cohorts](#workflow-3-compare-cohorts)
7. [Workflow 4: Xenium QC and pseudobulk expression](#workflow-4-xenium-qc-and-pseudobulk-expression)
8. [Workflow 5: Visium deconvolution, spatial statistics and domains](#workflow-5-visium-deconvolution-spatial-statistics-and-domains)
9. [Workflow 6: integrate modalities and niches](#workflow-6-integrate-modalities-and-niches)
10. [Workflow 7: clusters, cell states and trajectories](#workflow-7-clusters-cell-states-and-trajectories)
11. [Workflow 8: an atlas reference, label transfer and RNA–protein correspondence](#workflow-8-an-atlas-reference-label-transfer-and-rnaprotein-correspondence)
12. [Workflow 9: pipelines](#workflow-9-pipelines)
13. [The desktop application and the server](#13-the-desktop-application-and-the-server)
14. [Verification and validation](#14-verification-and-validation)
15. [Command reference](#15-command-reference)
16. [Troubleshooting](#16-troubleshooting)

The example specs are in [`examples/`](examples).

---

## 1. Concepts

| Term | Meaning |
|---|---|
| **Store** | A folder with the catalogue (`catalog.sqlite`), the object tables, the expression store, and every run's results. It can also be a PostgreSQL URL plus `--store-dir` for the files. |
| **Manifest** | The spreadsheets (CSV) that describe the atlas: cohorts, donors, specimens, regions, datasets, files, reagents, channels, panels. `metaatlas import` checks them and writes the catalogue. |
| **Release** | A frozen, hashed state of the catalogue (`r1`, `atlas-2026.12`). Experiments and analyses name the release they use, so a result can be reproduced after the catalogue changes. |
| **Object table** | One row per cell, nucleus, spot or object of a dataset: its position, cell type and features. Produced by `objects ingest` (adapters for IBIF napari tables, AnnData, Xenium, Visium) or by a pipeline. |
| **Expression store** | Counts of sequencing and Xenium datasets, gene by object, for pseudobulk and unsupervised analysis. |
| **Experiment** | A comparison between cohorts: the selection, the unit (donor), the outcomes, the contrasts. It is run, then analysed with statistical models. |
| **Integration** | Modalities side by side on one cell type hierarchy: the donor × modality table, concordance between modalities, and niches. |
| **Analysis** | An unsupervised run: features, embedding, integration (Harmony), clusters, states, trajectories, spatial domains, label transfer. |
| **The donor as the unit** | Cells of one donor are not independent. Every comparison between cohorts counts donors, not cells: compositions, means and pseudobulk are made per donor first. |

The modalities are named in the manifest: `multiplex-if`, `3d-cytometry`, `snrnaseq`,
`scrnaseq`, `xenium` and `visium`.

## 2. Installing

metaatlas needs Python 3.10 or later.

```bash
git clone https://github.com/winfrees/MetaAnalysis && cd MetaAnalysis
pip install -e ".[dev]"                 # the core, the CLI and the test tools
pip install -e ".[gui]"                 # the desktop application (Qt, matplotlib)
pip install -e ".[server]"              # the HTTP service
pip install -e ".[postgres]"            # a PostgreSQL catalogue
pip install -e ".[unsupervised]"        # Harmony, Leiden (workflows 7 and 8)
# trajectories use vtea-core's Slingshot port:
pip install --no-deps "vtea-core @ git+https://github.com/winfrees/vtea-python#subdirectory=packages/vtea-core"
```

Windows: the `unsupervised` extra leaves out harmonypy. See [unsupervised.md](../unsupervised.md#setup).
The deconvolution methods (RCTD, cell2location, ENIGMA) run in their own environments:
[deconvolution.md](../deconvolution.md#3-install-the-methods-environments).

Two commands are installed: `metaatlas` (the tool) and `metaatlas-vv` (the synthetic atlas and
the verification suite).

## 3. Quick start: the demo atlas

```bash
metaatlas-vv demo demo          # about a minute: a synthetic atlas, ingested, with results
metaatlas gui demo/store        # open it in the desktop application
```

The demo store has:
- 20 donors in three cohorts (REF 8, AKI 6, CKD 6) at three sites;
- 164 datasets: multiplex IF, 3D cytometry, snRNA-seq, scRNA-seq, Xenium (v1 and 5K panels)
  and Visium;
- an experiment run (`aki-vs-ref`), an integration run with niches, a deconvolution result per
  Visium section, and an unsupervised analysis (`kidney-states`) with PT and endothelial
  trajectories.

![The atlas section of the demo store](../../src/metaatlas/gui/manual/images/atlas.png)

The data are synthetic, with known (planted) effects. That is what lets the V&V suite check that
metaatlas finds them (section 14). The numbers below are from the demo, not from real kidneys.

---

## Workflow 1: catalogue an atlas and freeze a release

**Goal:** turn the manifest spreadsheets into a queryable catalogue and freeze a release.
Details: [catalog.md](../catalog.md).

To make a manifest to try this on: `metaatlas-vv generate truth --quick` writes one to
`truth/manifest`, with the RRID cache `truth/rrid_cache.tsv`.

```console
$ metaatlas init store
catalogue ready: sqlite:///…/store/catalog.sqlite

$ cp truth/rrid_cache.tsv store/
$ metaatlas import store truth/manifest
synthetic-kidney: imported; 0 error(s), 1 warning(s); created 711, updated 0, unchanged 0
  WARNING [unverified_term] reagents row 2, chebi: CHEBI not checked: no snapshot loaded
```

**Import checks:**
- the sheets against their schemas;
- ontology terms (UBERON, CL, HGNC…) against the bundled snapshots;
- antibodies against the RRID cache;
- that files exist, and their checksums.

Errors stop the import; warnings do not. `--dry-run` checks without writing, and
`--issues issues.csv` lists every issue.

**What the atlas holds:**

```console
$ metaatlas coverage store
donor  3d-cytometry  multiplex-if  scrnaseq  snrnaseq  visium  xenium
D0001             1             3         0         2       0       1
D0002             2             3         0         3       0       1
D0003             1             1         1         2       1       1
…
$ metaatlas cohort store AKI
D0009
D0010
…
$ metaatlas datasets store "donor.diagnosis == 'AKI' and modality == 'xenium'"
             id specimen           region modality … qc     batch.site  batch.run     panel
D0009-S1-xenium D0009-S1  D0009-S1-cortex   xenium … passed SITE-B xenium-run-1 XEN-V1-KIDNEY
D0010-S1-xenium D0010-S1  D0010-S1-cortex   xenium … passed SITE-A xenium-run-1  XEN-PRIME-5K
…
```

Queries are pandas-style expressions over the dataset view: `donor.*`, `specimen.*`,
`region.*`, `batch.*`, `qc`, `modality`, `panel`. Add `--csv out.csv` to save the result.

**Freeze a release** before you analyse, so the results name a fixed state of the catalogue:

```console
$ metaatlas release freeze store synthetic-kidney r1 --note "first freeze"
release r1 frozen: b14ffc6889dca48c84077ba328d67baa07790eed93fd924a4509dd895721cf99
$ metaatlas release list store
r1                       synthetic-kidney 2026-12-13 18:17 b14ffc6889dca48c  first freeze
```

**Later releases:**
- `release diff` lists what changed between two releases, record by record.
- `release verify` recomputes a release's hash.
- Re-importing an edited manifest updates the changed records only. `--retire-missing` retires
  the records the manifest no longer has.

**In the desktop:** the **Atlas** section is the tree and the coverage grid, and **Cohorts**
builds cohorts and compares their balance (sex, age, site).

![Cohorts](../../src/metaatlas/gui/manual/images/cohorts.png)

## Workflow 2: object tables and SQL

**Goal:** read each dataset's cells into the object store and query them.
Details: [objects.md](../objects.md).

```console
$ metaatlas objects ingest store D0001-S1-glomerulus-multiplex-if D0001-S1-xenium
written   D0001-S1-glomerulus-multiplex-if   248 rows
written   D0001-S1-xenium                    184 rows  Xenium bundle, layout xoa1, XOA xenium-1.9.0.0; …
2 written, 0 unchanged, 0 skipped, 0 failed
$ metaatlas objects list store
                         dataset    adapter  rows  features                   written  notes
D0001-S1-glomerulus-multiplex-if ibif-table   248         5 2026-12-13T18:17:41+00:00      0
                 D0001-S1-xenium     xenium   184         7 2026-12-13T18:17:41+00:00      2
```

**Ingesting:**
- **Without dataset ids:** `objects ingest store` reads every dataset it has an adapter for.
- **Unchanged datasets:** they are skipped (by their files' checksums); `--force` reads them
  again.
- **Adapter options:** `--option KEY=VALUE`, e.g. `--option cell_type=graphclust` for Xenium.

**SQL:** `objects sql` runs DuckDB SQL over three views: `objects` (every object), `dictionary`
(what each feature means) and `datasets` (the catalogue):

```console
$ metaatlas objects sql store "select d.modality, o.cell_type, count(*) as n
    from objects o join datasets d on d.id = o.dataset_id group by 1, 2 order by 1, 3 desc"
    modality   cell_type   n
multiplex-if          PT 134
multiplex-if    Podocyte  40
multiplex-if  Macrophage  29
…
      xenium           1 100
      xenium           2  28
```

Xenium cell types are Xenium Ranger's graph clusters (`1`, `2`, …) until they are mapped to the
hierarchy (workflow 6) or labelled by transfer (workflow 8).

## Workflow 3: compare cohorts

**Goal:** do AKI or CKD donors differ from the reference cohort in cell composition, and in
macrophage CD68? Details: [experiments.md](../experiments.md),
[statistics.md](../statistics.md).

The spec, [`examples/aki-vs-ref.yaml`](examples/aki-vs-ref.yaml):

```yaml
metaatlas_experiment_version: 1
name: aki-vs-ref
description: Immune cells in AKI and CKD against the reference cohort
release: r1
source: {objects: ingested}
select:
  cohorts: [REF, AKI, CKD]
  modality: [3d-cytometry, multiplex-if]
  qc: [passed]
design:
  unit: donor
  outcomes:
    - composition: {}
    - feature: {name: "objects: CD68 mean", types: [Macrophage]}
  contrasts: [[AKI, REF], [CKD, REF]]
  batch: [site]
  models: {composition: [propeller, dirichlet-multinomial]}
```

**1. Plan.** This shows what would be used and whether the batches are confounded with the
groups:

```console
$ metaatlas experiment plan store aki-vs-ref.yaml
aki-vs-ref on release r1: 77 dataset(s) selected, 20 donor(s) {'REF': 8, 'AKI': 6, 'CKD': 6}; 1 variant(s)
batch  cramers_v  flagged  limit
 site     0.3328    False    0.5
```

A Cramér's V above the limit means the site and the cohort cannot be told apart; the plan flags
it before you spend compute. `--csv plan.csv` lists every dataset with why it is or is not used.

**2. Run and analyse:**

```console
$ metaatlas experiment run store aki-vs-ref.yaml
$ metaatlas experiment analyse store aki-vs-ref
26 test(s), 0 warning(s), 0 model disagreement(s); report in …/experiments/aki-vs-ref/<run>/stats/report.html
```

**Executors:** `run` takes `--executor local --workers 8`, or `--executor slurm --slurm-config
cluster.yaml`.

**The report:** `stats/report.md` (and `.html`) holds one row per test:

| contrast | cell type | feature | model | estimate | 95 % CI | q |
|---|---|---|---|---:|---|---:|
| AKI vs REF | Macrophage | (share) | propeller | −0.071 | −0.44 to 0.30 | 0.88 |
| AKI vs REF | Macrophage | (share) | dirichlet-multinomial | −0.109 | −0.56 to 0.34 | 0.74 |
| AKI vs REF | Macrophage | objects: CD68 mean | mixed | 0.205 | 0.079 to 0.332 | 0.004 |
| CKD vs REF | Macrophage | objects: CD68 mean | mixed | −0.032 | −0.14 to 0.074 | 0.52 |

AKI macrophages express more CD68 (planted), while the macrophage share does not differ.

**Other files of the run:**
- `results.csv`: every test;
- `agreement.csv`: whether the composition models agree;
- `influence.csv`: how much each donor moves each estimate;
- `warnings.json`.

**How many donors?** `metaatlas power` simulates a design:

```console
$ metaatlas power composition --n 4 6 8 12 --effect 0.5 --sd 0.3
       kind     model  n_per_group  effect  donor_sd  reps  power  power_se
composition propeller            4     0.5       0.3   500  0.468    0.0223
composition propeller            6     0.5       0.3   500  0.756    0.0192
composition propeller            8     0.5       0.3   500  0.850    0.0160
composition propeller           12     0.5       0.3   500  0.984    0.0056
```

**In the desktop:** the **Experiment designer** builds the same spec step by step and runs it.
**Results** shows the forest, composition, volcano and donor plots; click a point to see the
donors and datasets behind it.

![The experiment designer](../../src/metaatlas/gui/manual/images/designer.png)
![Results of an experiment run](../../src/metaatlas/gui/manual/images/results.png)

## Workflow 4: Xenium QC and pseudobulk expression

**Goal:** check the Xenium sections, then compare PT injury genes between AKI and REF donors.
Details: [xenium.md](../xenium.md).

**QC** reads each bundle's metrics and checks them against limits:

```console
$ metaatlas xenium qc --store store
        dataset     qc  cells  genes  median_transcripts_per_cell  … negative_control_probe_rate  median_gene_fdr …
D0001-S1-xenium passed    184    300                         81.0  …                    0.000788         0.023077
D0002-S1-xenium failed    164   1000                         54.0  …                    0.013212         1.230000
D0003-S1-xenium passed    153    300                         80.0  …                    0.000642         0.018615
…
```

D0002 fails: its negative-control rate (0.013) is above the limit (0.01), and so is its median
gene FDR.

**QC options:**
- `--limits limits.yaml` changes the limits;
- `--json` prints the reasons;
- without `--store`, give the bundle folders.

**In the desktop:** the dataset's **QC** tab shows the same table.

![Xenium QC in the desktop](../../src/metaatlas/gui/manual/images/datasets-xenium-qc.png)

**Pseudobulk.** An `expression` outcome sums each donor's counts per cell type and fits
voom-limma (or edgeR-style NB QL) between the groups.
[`examples/xenium-pt-injury.yaml`](examples/xenium-pt-injury.yaml):

```yaml
select:
  cohorts: [REF, AKI]
  modality: [xenium]
  qc: [passed]
  where: "id != 'D0002-S1-xenium'"   # failed `metaatlas xenium qc`
design:
  unit: donor
  outcomes:
    - expression: {genes: [HAVCR1, LRP2], types: ["1"]}   # graph cluster 1: PT in the demo
  contrasts: [[AKI, REF]]
  batch: [panel.family]                                    # v1 and 5K panels
```

```console
$ metaatlas experiment run store xenium-pt-injury.yaml && metaatlas experiment analyse store xenium-pt-injury
```

**QC and selection:** `qc: [passed]` selects on the catalogue's QC field, which comes from the
manifest. `xenium qc` does not change that field, so leave a failed section out yourself:
- with `where`, as here;
- or by setting its `qc` to `failed` in the manifest's datasets sheet and importing again.

**Results:** 13 datasets were used, one per donor (REF 7, AKI 6).

| gene | log2 fold (AKI vs REF) | 95 % CI | q |
|---|---:|---|---:|
| HAVCR1 | 1.069 | 0.95 to 1.19 | 4.2e-30 |
| LRP2 | 0.006 | −0.13 to 0.14 | 0.93 |

HAVCR1 (KIM-1) is up in AKI PT cells, as planted, while LRP2 does not change.

**Batch keys:** `panel.family` makes the v1 and 5K panels a batch. Only the genes both panels
measure are compared.

![A Xenium section coloured by LRP2 counts](../../src/metaatlas/gui/manual/images/datasets-xenium.png)

## Workflow 5: Visium deconvolution, spatial statistics and domains

Details: [visium.md](../visium.md), [deconvolution.md](../deconvolution.md),
[unsupervised.md](../unsupervised.md#spatial-domains-e47).

**Deconvolution.** A Visium spot holds several cells, so cell types come from deconvolution
against an RNA reference.
- **Build the reference:** `metaatlas reference build store atlas-snrna.yaml`.
- **Deconvolve:** run RCTD, cell2location or ENIGMA as a pipeline (workflow 9), or import a
  table made elsewhere.
- **Import:** each result is checked (barcodes, proportions) and mapped onto the hierarchy:

```console
$ metaatlas deconvolution import store D0003-S1-glomerulus-visium rctd.csv --method rctd --reference atlas-snrna@1
$ metaatlas deconvolution list store
                   dataset             key    method reference        kind   origin  rows  spots  spots_without_row …
D0003-S1-glomerulus-visium synthetic@noisy synthetic     noisy proportions imported    45     45                  0
   D0004-S1-medulla-visium synthetic@noisy synthetic     noisy proportions imported    45     45                  0
…
```

![Visium spots coloured by their dominant deconvolved type](../../src/metaatlas/gui/manual/images/datasets-visium.png)

**Spatial statistics.** Datasets → a Visium dataset → **Spatial statistics** → **Compute**:
- **Moran's I:** each gene's spatial autocorrelation, with its z-score.
- **Enrichment:** for each pair of deconvolved types, whether the second is more common than
  chance around the first.

In experiments, the `autocorrelation` and `spatial` outcomes compare these between cohorts.

![Spatial statistics: Moran's I and neighbourhood enrichment](../../src/metaatlas/gui/manual/images/datasets-visium-stats.png)

**Spatial domains.** An analysis with a `domains:` block gives every spot a probability of
belonging to each of `n` domains. The model is a Gaussian mixture with a Potts neighbour prior.
[`examples/visium-domains.yaml`](examples/visium-domains.yaml):

```yaml
select: {cohorts: [REF, AKI, CKD], modality: [visium]}
features: {hvg: 500}
reduce: {pcs: 20, scale: false}     # keep the log scale for spots
integrate: {method: none}
cluster: {resolution: [0.3], stability: {seeds: 0, repeats: 0}}
domains: {n: 4, smoothing: 3.0, dims: 10, radius_um: 150, depth: regress}
```

Analyses run from Python (there is no `analysis` command yet):

```python
from metaatlas.catalog.api import Catalog
from metaatlas.unsupervised import Analyses, load
analyses = Analyses(Catalog.open("store"))
run = analyses.run(analyses.register(load("visium-domains.yaml")))   # "visium-domains@1"
# run["folder"]/domains.parquet: each spot's domain, p_max and p_0 … p_3
```

**On the demo store:**
- The run reads 585 spots in 13 sections.
- 574 of them fall in one domain. The demo's small Visium sections have no planted regions, so
  that is the right answer.
- On the S5 tier's sections, which have planted regions, VV-UNS-08 checks that the domains
  recover them.
- `gradients:` adds an axis between two domains, such as cortex → injury.
- With a `clusters` outcome (`of: domains`), an experiment compares domain proportions between
  cohorts.

## Workflow 6: integrate modalities and niches

**Goal:** put imaging and snRNA-seq on one cell type hierarchy, and see where they agree.
Details: [integration.md](../integration.md).

**1. A hierarchy** of cell types (Cell Ontology terms), and how each source's labels map onto
it. See [`examples/hierarchy.yaml`](examples/hierarchy.yaml):

```yaml
nodes:
- {name: Cell, cl: CL:0000000}
- {name: Epithelial, cl: CL:0000066, parent: Cell}
- {name: PT, cl: CL:0002306, parent: Epithelial}
…
mappings:
- {source: ibif-napari phenotype, label: PT, to: PT}
- {source: anndata:cell_type, label: PT-S1, to: PT}
- {source: anndata:cell_type, label: Doublet, to: null, reason: technical artefact (two nuclei)}
```

```console
$ metaatlas integrate check hierarchy.yaml
       name         cl     parent  depth                         path
       Cell CL:0000000        NaN      0                         Cell
 Epithelial CL:0000066       Cell      1            Cell > Epithelial
         PT CL:0002306 Epithelial      2       Cell > Epithelial > PT
…
9 nodes, 16 mappings (1 unmapped with a reason)
```

**2. The integration spec.** [`examples/imaging-vs-snrna.yaml`](examples/imaging-vs-snrna.yaml)
names the modality groups, the features, the pairs to compare, and the known biases:

```console
$ metaatlas integrate plan store imaging-vs-snrna.yaml
122 of 164 datasets used, 20 donors
modality_group  donors
       imaging      20
         snrna      20
$ metaatlas integrate run store imaging-vs-snrna.yaml
```

**What the run gives:**
- **Donor × modality table:** each donor's proportions per hierarchy node and modality. A
  modality the donor lacks is NA, never 0.
- **Concordance:** for each node, imaging against snRNA-seq per donor, with the bias and its
  interval. The known biases are noted beside them (snRNA-seq loses podocytes and
  over-recovers macrophages).

**In the desktop:** **Integration** has the hierarchy and mapping editor, with a Cell Ontology
lookup, and the results.

![The mapping editor](../../src/metaatlas/gui/manual/images/integration.png)
![Concordance between modalities](../../src/metaatlas/gui/manual/images/integration-results.png)

**Niches.** Windows of neighbouring cells, or Visium spots, are clustered into niche types by
composition, transferred to other datasets, and compared between cohorts as an experiment
outcome. The Visium spot bias is corrected against imaging. The demo's integration run includes
niches.

![Niches: composition, niches per donor, and a niche map](../../src/metaatlas/gui/manual/images/integration-niches.png)

## Workflow 7: clusters, cell states and trajectories

**Goal:** cluster snRNA-seq nuclei across donors, define PT injury states, fit the
healthy → repaired / failed trajectory, and ask whether AKI and CKD donors are further along it.
Details: [unsupervised.md](../unsupervised.md).

**1. The analysis.** The demo already has `kidney-states@1`; its spec is in
[unsupervised.md](../unsupervised.md#an-analysis-spec):

```yaml
select: {cohorts: [REF, AKI, CKD], modality: [snrnaseq]}
features: {hvg: 2000}
reduce: {pcs: 30}
integrate: {method: harmony, batch: [site]}
cluster: {resolution: [0.2, 0.5, 1.0], stability: {seeds: 3, leave_donors_out: 0.2, repeats: 3}}
states:
  PT: {labels: [PT]}
  PT healthy: {rule: "LRP2 > 3.6", within: PT}
  PT repaired: {rule: "PROM1 > 2.6", within: PT}
  PT failed: {rule: "CCL2 > 3.3", within: PT}
trajectories:
  - {name: pt, scope: PT, start: PT healthy, ends: [PT repaired, PT failed]}
```

A run writes `cells.parquet` (clusters, states, pseudotime), the embedding, markers, and
`quality.json`, which records batch mixing, label separation and stability.

**Batch keys:** choose keys that vary within donors. A key confounded with the donor also
removes the donor's biology.

**2. Look at it.** In the **Analyses** section, the demo run has 8 clusters of 14,000 cells.
- **Integration:** batch mixing by site (iLISI) went from 1.22 to 2.53 of 3.
- **Flag:** cluster 7 is flagged: 69 cells, all from one donor's dataset. It is a batch effect,
  not a cell type.

![The embedding coloured by cluster](../../src/metaatlas/gui/manual/images/analyses.png)
![Clusters: stability, markers, flags](../../src/metaatlas/gui/manual/images/analyses-clusters.png)
![The embedding coloured by PT pseudotime](../../src/metaatlas/gui/manual/images/analyses-pseudotime.png)

**3. Compare cohorts along the trajectory.** Embeddings describe cells, while cohort comparisons
stay at the donor level. [`examples/pt-progression.yaml`](examples/pt-progression.yaml):

```yaml
select: {cohorts: [REF, AKI, CKD], modality: [snrnaseq]}
design:
  unit: donor
  outcomes:
    - progression: {analysis: kidney-states@1, trajectory: pt}
    - along_pseudotime: {analysis: kidney-states@1, trajectory: pt, genes: [HAVCR1, SPP1, LRP2], bins: 5}
  contrasts: [[AKI, REF], [CKD, REF]]
```

```console
$ metaatlas experiment run store pt-progression.yaml
pt-progression on release r1: 45 dataset(s) selected, 20 donor(s) {'REF': 8, 'AKI': 6, 'CKD': 6}; 1 variant(s)
base: 45 dataset(s), 20 unit(s), 0 failed
$ metaatlas experiment analyse store pt-progression
12 test(s), 0 warning(s), 0 model disagreement(s); report in …
```

| contrast | feature | estimate | 95 % CI | q |
|---|---|---:|---|---:|
| AKI vs REF | mean pseudotime (pt) | 0.207 | 0.165 to 0.250 | 3.1e-08 |
| AKI vs REF | share PT failed (pt) | 0.110 | 0.054 to 0.167 | 7.5e-04 |
| CKD vs REF | mean pseudotime (pt) | 0.119 | 0.076 to 0.161 | 1.8e-05 |
| CKD vs REF | share PT failed (pt) | 0.167 | 0.110 to 0.223 | 1.5e-05 |
| AKI vs REF | SPP1 along pt (slope) | 1.43 | 1.12 to 1.73 | 6.0e-08 |
| AKI vs REF | HAVCR1 along pt (slope) | −0.23 | −0.48 to 0.03 | 0.12 |

**Reading the results:**
- AKI and CKD donors are further along the PT trajectory. More of their PT cells that leave the
  healthy state end in the failed state rather than the repaired one.
- SPP1 rises faster along pseudotime in AKI.
- **Outcome types:**
  - `progression` fits each donor's mean pseudotime and branch shares;
  - `along_pseudotime` fits each donor's slope of a gene over pseudotime bins;
  - `clusters` compares cluster (or domain) proportions with the composition models.

![Lineages: each donor's progression, and a gene along pseudotime](../../src/metaatlas/gui/manual/images/analyses-lineages.png)

**4. Curate what the clusters found.** Suppose cluster 6 is a population the hierarchy lacks,
such as myofibroblasts within Fibroblast (S5 plants one). Screen the clusters, propose the cluster
as a node, and have a second person review it:

```console
$ metaatlas analyses candidates store kidney-states --hierarchy kidney@1
$ metaatlas analyses propose store kidney-states 6 --node Myofibroblast --parent Fibroblast \
      --hierarchy kidney@1 --author curator-a
$ metaatlas analyses review store <proposal> accept --reviewer reviewer-b
accepted <proposal>: new hierarchy kidney@2
```

A state `{node: Myofibroblast}` in a spec with `hierarchy: kidney@2` now selects those cells. For
imaging, `features: {comparability: records}` pools only markers that a second person has
accepted as comparable across sites (`metaatlas markers propose / review / status`).

**5. At atlas scale.** Add `sketch: {cells: 200000}` to run on a stratified sketch and project
every other cell. Add `compute: {executor: slurm, device: gpu}` and run
`metaatlas analyses submit store spec.yaml --slurm-config slurm.yaml` to send it to the cluster.
The results are the same wherever it runs.

## Workflow 8: an atlas reference, label transfer and RNA–protein correspondence

**Goal:**
1. Put snRNA-seq and Xenium in one embedding.
2. Label the Xenium cells from the snRNA-seq reference.
3. Say which protein cluster of IF imaging is which RNA cluster.

Details: [unsupervised.md](../unsupervised.md#an-atlas-rna-reference-and-label-transfer-e48).

[`examples/atlas_reference.py`](examples/atlas_reference.py) runs all of it on the synthetic S5
tier (snRNA-seq, Xenium, and IF imaged on the Xenium sections afterwards):

```console
$ metaatlas-vv generate work/truth --quick
$ python docs/manual/examples/atlas_reference.py work          # about 2 minutes
transfer: per status {'assigned': 13996, 'low confidence': 4}
transfer: per label {'Endothelial': 2502, 'Fibroblast': 1715, 'Macrophage': 1074, 'PT': 6814, 'Podocyte': 1087, 'T cell': 804}
reference labelled from itself, one donor left out: accuracy 0.997, calibration error 0.002
links used: ['markers', 'cells']
 protein_cluster  match    score  confidence  disagree
               0      0 0.845206    0.490587     False
               1      1 0.948952    0.708021     False
               …
               5      2 0.795286    0.436965      True
               …
written to work/s5-store/analyses/correspondence/<protein run>--<RNA run>
```

**The atlas reference** is an analysis with a `transfer:` block:

```yaml
integrate: {method: harmony, batch: [panel_family, site]}   # snRNA-seq, Xenium v1, Xenium 5K
transfer:
  reference: {modality: [snrnaseq]}
  query: {modality: [xenium]}
  k: 15
  min_confidence: 0.5     # below it, a cell stays unlabelled ("low confidence")
  min_support: 0.1        # query cells in clusters the reference barely reaches are "novel"
```

**What each Xenium cell gets** (in `transfer.parquet`):
- **Label:** its k nearest reference cells vote, weighted by 1 / distance, and the winning
  label's share is the confidence.
- **Novel cells:** cells of a type the reference lacks are flagged `novel` instead of being
  given a confident wrong label.
- **What to expect:** `transfer.json` reports the reference labelled from itself, one donor
  left out at a time.

**The correspondence** links the protein clusters to the RNA clusters by up to three
independent links:

| Link | Needs |
|---|---|
| markers | imaging channels whose HGNC target the RNA run measures |
| labels | labelled cells in both runs |
| cells | post-Xenium IF: the same cells, through each object's Xenium `cell_id` |

**Reading the matches:**
- **Score:** each protein cluster's match is the RNA cluster with the best combined score.
- **Confidence:** the margin over the second best.
- **`disagree`:** the links point at different RNA clusters, so check that match.

## Workflow 9: pipelines

**Goal:** run a registered, versioned pipeline (IBIF napari, vtea-core, a deconvolution method,
or any command) over many datasets, with caching and provenance.
Details: [pipelines.md](../pipelines.md).

```console
$ metaatlas pipeline register store nuclei-cells.yaml --note "first version"
$ metaatlas pipeline check store nuclei-cells          # which datasets fit, and why the others do not
$ metaatlas pipeline run store nuclei-cells --plan-only    # what is cached and what would run
$ metaatlas pipeline try store nuclei-cells D0001-S1-cortex-3d-cytometry   # one dataset, now
$ metaatlas pipeline run store nuclei-cells --cohort AKI --executor local --workers 8
$ metaatlas pipeline list store
              name  version          adapter  steps             hash       registered_at note
external-threshold        1 external-command      1 5c2219443f081cb6 2026-12-13 18:06:53 demo
external-threshold        2 external-command      1 64892940e7b07dcb 2026-12-13 18:06:53 demo
```

**Versions and caching:**
- **Versions:** the same spec registers as the same version; a changed spec gets the next one.
  `pipeline diff` shows what changed.
- **Caching:** a result is reused when the dataset's files, the pipeline version and the seed
  are the same. `pipeline reproduce` reruns a run and compares the results.

**Experiments:** an experiment with `source: {pipeline: nuclei-cells@2}` runs the pipeline
over its datasets first. A `sweep:` block runs variants of the pipeline, such as thresholds or
expansion distances, for a sensitivity analysis. Steps the variants share are computed once
([experiments.md](../experiments.md#sweeps)).

**In the desktop:** **Pipelines** is the registry, and **Runs** shows progress per dataset, with
**Cancel**.

![The pipeline registry](../../src/metaatlas/gui/manual/images/pipelines.png)

---

## 13. The desktop application and the server

```bash
metaatlas gui store                                   # in-process
metaatlas serve store --host 0.0.0.0 --port 8765      # serve a store …
metaatlas gui --server http://that-computer:8765      # … and open it from another computer
```

The desktop's sections are Atlas, Cohorts, Datasets, Genes, Analyses, Pipelines, Experiment
designer, Runs, Results, Integration and Export. **?** opens the full
[GUI guide](../../src/metaatlas/gui/manual/README.md), with every section and screenshot.
Every view calls the same HTTP service, so a server's API (`/docs`) gives the same tables and
plot specifications.

**Two limits:** the server has no access control yet, so use it on a trusted network.
**Open in IBIF napari** needs napari on the computer that holds the data.

![Genes: a dot plot across datasets](../../src/metaatlas/gui/manual/images/genes.png)
![Export: figures, reports, RO-Crate](../../src/metaatlas/gui/manual/images/export.png)

## 14. Verification and validation

metaatlas checks itself against a synthetic atlas with planted effects. Each requirement
(VV-*) is a check with a numeric criterion. Examples:
- planted composition shifts are found, and null comparisons reject at 5 %;
- the pseudobulk models match limma and edgeR;
- trajectories recover the planted pseudotime;
- protein clusters match RNA clusters of the same planted type.

```bash
metaatlas-vv all vv --quick --strict          # generate, run every check, report: vv/results/report.html
metaatlas-vv run vv/truth vv/results --only UNS --skip VV-UNS-15   # one area, without one check
metaatlas-vv requirements                     # the requirements document
```

CI runs the suite in shards, on SQLite and on PostgreSQL. See [vv/README.md](../vv/README.md)
and [vv/requirements.md](../vv/requirements.md).

## 15. Command reference

`metaatlas <command> --help` gives every option.

| Command | What it does |
|---|---|
| `init STORE` | create an empty catalogue |
| `import STORE MANIFEST` | check and import a manifest (`--dry-run`, `--issues`, `--retire-missing`) |
| `query`, `datasets`, `cohort`, `coverage` | query the catalogue |
| `release freeze / list / diff / verify` | releases |
| `ontology` | the bundled ontology snapshots |
| `objects ingest / list / show / sql` | object tables |
| `pipeline register / list / show / diff / check / try / run / runs / reproduce / cancel` | pipelines |
| `cache verify / gc` | the pipeline result cache |
| `experiment plan / run / status / diff / analyse` | cohort comparisons |
| `power feature / composition` | power by simulation |
| `integrate check / plan / run / runs / plugins` | multimodal integration |
| `deconvolution import / list` | deconvolution results of spots |
| `reference build / list / show` | deconvolution references |
| `xenium qc` | Xenium bundle QC |
| `analyses run / submit / runs / jobs` | unsupervised analyses, here or as local / SLURM jobs |
| `analyses candidates / propose / review / proposals` | clusters as new hierarchy nodes, with review |
| `hierarchy register / list / show` | the versioned atlas hierarchy |
| `markers propose / review / status` | imaging marker comparability records |
| `annotations from-run / import-napari / list` | clusters and IBIF napari clusters as label sources |
| `gui`, `serve` | the desktop application and the HTTP service |

Niches, correspondence and progression concordance are Python APIs:
`metaatlas.integrate.niches`, `metaatlas.unsupervised.correspondence.correspond` and
`metaatlas.unsupervised.progression`.

**A PostgreSQL catalogue:** any `STORE` can be a database URL. Give the folder for files with
`--store-dir`:

```bash
metaatlas import postgresql+psycopg://user@host/atlas manifest/ --store-dir /data/atlas-files
```

## 16. Troubleshooting

| Symptom | Cause and fix |
|---|---|
| `WARNING [unverified_term] … no snapshot loaded` | That ontology has no bundled snapshot, so the term is not checked. Harmless; the record is imported. |
| `import` reports RRID errors | The antibody is not in `rrid_cache.tsv`. Add it to the cache (copied into the store). |
| `experiment plan` flags a batch | The batch (e.g. site) is confounded with the cohorts (Cramér's V above the limit). Add donors, or accept that site and cohort cannot be separated. |
| A dataset is "not used" | `experiment plan … --csv plan.csv` gives the reason per dataset: QC, modality, missing object table, missing counts. |
| A gene is refused on a Xenium section | The panel does not measure it. metaatlas never shows an unmeasured gene as 0. |
| A cluster is flagged as one donor's | It is probably a batch effect. Try a batch key that varies within donors, or leave the cluster out. |
| `harmonypy` missing on Windows | Install `harmonypy==0.0.10` by hand ([unsupervised.md](../unsupervised.md#setup)). |
| Long V&V runs | Set `METAATLAS_WORKERS` to the cores to use. The neighbour searches use them; results are identical. |
| Screenshots in this manual are out of date | `python scripts/make_manual_screenshots.py` regenerates them from the demo store. |
