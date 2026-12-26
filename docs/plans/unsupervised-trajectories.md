# Plan: unsupervised analysis, dimensionality reduction and trajectories across the atlas

metaatlas compares cohorts through **labels that already exist**:
- cell types from IBIF napari phenotypes;
- clusters made by Xenium Onboard Analysis or in an AnnData file;
- types mapped onto the atlas hierarchy (M6).

It does not yet find structure in the data itself. Three things are missing:
- **Dimensionality reduction across datasets:** today there is one donor-level PCA of compositions
  (the `pca` integration plug-in) and, planned in E2, the display of embeddings that files
  already carry.
- **Unsupervised clustering across datasets:** clustering exists per dataset in IBIF napari's
  Cytometry workbench and in vtea-core, but not over many donors and batches at once.
- **Trajectories:** IBIF napari's Trajectory tab fits Slingshot lineages and tradeSeq tests for one
  dataset. Nothing fits a trajectory over the atlas, or compares cohorts along one with the donor
  as the unit.

This plan adds all three at the atlas level, **for every technology**:
- single-nucleus and single-cell RNA-seq;
- Xenium (v1 and 5K panels);
- imaging cytometry: 3D cytometry, multiplex IF, CODEX, IMC;
- **Visium**.

It also adds **integrated deliverables** that combine technologies (§2D). Throughout, it keeps the
atlas's rule: embeddings, clusters and pseudotime describe the cells, but **every comparison
between cohorts is made on donor-level summaries**, with the models of M5 and E1.6 (PLAN §6).

**Status:** built on synthetic data (2026-12-22); requested on 2026-12-01. The requester's answers are recorded in §0
(2026-12-06). It is extension **E4**. It needs E1 (the expression store and the
pseudobulk model) and parts of E2 (the Visium import and the embedding views), and uses E3
(niches) where available.

**Built (E4 complete on synthetic data, 2026-12-22):** see [../unsupervised.md](../unsupervised.md).
- **Built:**
  - E4.0: the spec, versioned specs and run folders;
  - E4.2: PCA, Harmony and diffusion maps;
  - E4.3: Leiden over resolutions, stability and markers;
  - E4.4: iLISI, kBET, cLISI and silhouette, over-correction and dominated-cluster flags;
  - E4.6: Slingshot from vtea-core in diffusion space, and diffusion pseudotime;
  - E4.1: feature spaces for RNA, Xenium (per cell area; shared genes across panels) and imaging
    (markers by HGNC target, arcsinh, a quantile scale per site; morphology); k-means, Gaussian
    mixtures and BIC-k from vtea-core;
  - E4.7a: spatial domains for Visium spots as probabilities (a depth-aware Gaussian mixture with a
    mean-field Potts prior), with each donor's expected spots per domain as an experiment outcome;
  - E4.7b: spatial gradients between domains; trajectory states in deconvolution references, so
    spots get state fractions and a mean pseudotime;
  - E4.8: snRNA-seq and Xenium in one embedding, and label transfer with a confidence and a
    novelty flag from the joint clusters;
  - E4.9: RNA–protein cluster correspondence from shared markers, labels and the same cells
    (post-Xenium IF, in a provisional E1.12 format), with a confidence and disagreement flags;
  - E4.13: tier S5, as snRNA-seq, Xenium (v1 and 5K), 3D cytometry (site panels) and Visium
    (planted regions, an injury gradient, noisy spots) and post-Xenium IF;
  - E4.15: states from labels, clusters and marker rules, as versioned records;
  - E4.11: the progression, cluster and along-pseudotime outcomes;
  - E4.12: the Analyses section (embedding, clusters and stability, lineages, tissue maps of
    states, the correspondence view);
  - E4.0 (rest): sketching and projection; job submission (local, SLURM, GPU);
  - E4.2 (rest): scVI as an optional integration;
  - E4.5, E4.16: clusters and IBIF napari clusters as annotation sources; node proposals with
    review; the hierarchy as versioned records;
  - E4.10: one trajectory across technologies, progression concordance, trajectory × niche;
  - E4.15 (rest): states from hierarchy nodes and annotation sources;
  - E4.17: marker comparability records;
  - VV-UNS-01 to 06 and 11 on snRNA-seq; VV-UNS-03 and 05 also on Xenium and imaging; VV-UNS-08
    (domains, gradients and states) on Visium; VV-UNS-15 (label transfer) on snRNA-seq with
    Xenium; VV-UNS-07 (correspondence) on post-Xenium IF and 3D cytometry against Xenium and
    snRNA-seq; VV-UNS-09 (progression across technologies), 10 (reproducibility, sketching and
    scale), 12 (states of every kind), 13 (node proposals) and 14 (marker comparability).
- **Waiting on real data:** see [../real-data.md](../real-data.md). This covers the post-Xenium
  export format with IBIF napari (E1.12), the first real marker comparability records, and
  replicate sections for the technical variance in progression concordance. The R and Python
  reference fixtures (E4.14) cover Harmony, Leiden and Slingshot; tradeSeq is not ported.

## 0. Answers that shape this plan (2026-12-06)

| Question | Answer | What it changes |
|---|---|---|
| Harmony or scVI as the default batch correction? | **Harmony by default; scVI available** | As designed (§2A): Harmony is the default; scVI is an optional extra, run on a GPU where the engine has one |
| Which trajectories first: proximal tubule injury and repair? | **Generalised: based on cell states defined by the user** | Nothing is built around one lineage. **Cell states** are user-defined, versioned records, and trajectories run between them (§2F). Tier S5 plants two unrelated lineages, so V&V shows the code is general |
| May atlas-level clusters propose new hierarchy nodes? | **Yes: this is the power of the atlas** | A **node proposal** workflow (§2F): a cluster that is stable, not batch-driven, and distinct from its parent's other children can be proposed as a new node, then reviewed and accepted into a new hierarchy version, with its evidence |
| Which imaging markers are comparable across sites and years? | **User-defined, and adjudicated** | **Marker comparability records** (§2F): a curator proposes which markers are comparable across which panels, sites and years, with evidence; an adjudicator accepts or rejects. Only accepted markers enter a joint embedding; the others are analysed per panel |
| How many cells per technology? | **Millions** | Sketching is the default above 500,000 cells per run (§2A). Performance budgets are set for 5 × 10⁶ cells per technology (VV-UNS-10) |
| Is leaving out RNA velocity acceptable? | **Yes** | Out of scope (§2A) |
| Should Visium domains be spatially smoothed by default, and share a definition with E3's niches? | **Fitting Visium neighbourhoods is always probability-based; smoothing is a reasonable way to manage the noise of spatial sampling** | Spot domains are **probabilistic**: each spot gets a probability for each domain, not one label (§2B). **Spatial smoothing is on by default**, as a prior that neighbouring spots tend to share a domain, with its strength a setting and "off" an option. Whether E3's niches and E4's domains share one definition stays open (§6), restated more plainly

## 1. What a user does (journey J12)

1. **Choose the data and the feature space.**
   - Pick datasets by technology, cohort and region (as in an experiment).
   - Pick a feature space: genes (all, highly variable, or the genes shared by the panels used),
     protein markers (by HGNC target, so panels from different sites line up), morphology, or a
     combination.
2. **Reduce and integrate.**
   - The data are normalised, reduced by PCA, and corrected for batch: the dataset, site, run,
     panel family and technology are batch keys.
   - The batch correction is chosen (Harmony by default), and how well it worked is reported:
     batch mixing against biology kept (§2C).
3. **Cluster.**
   - Leiden on a k-nearest-neighbour graph, over a range of resolutions, with a stability score
     for each.
   - Clusters are named from their markers, and mapped onto the atlas hierarchy with M6's
     mapping editor, where they become labels like any others.
4. **Fit a trajectory.**
   - Choose the cells and the **cell states** to run between. States are defined by the user
     (§2F): from labels, clusters, hierarchy nodes or marker rules. For example, a start state
     "healthy PT" and end states "repaired PT" and "failed-repair PT", or any other lineage.
   - Slingshot lineages, or diffusion pseudotime, give every cell a pseudotime and lineage
     weights.
5. **Compare cohorts.** An experiment can use the new outcomes:
   - cluster proportions per donor;
   - each donor's position along the trajectory (the distribution of its pseudotime, and how
     its cells split between lineages);
   - expression along pseudotime, compared between cohorts.

   Each is tested with the donor as the replicate.
6. **Look across technologies.** The integrated deliverables (§2D) put the RNA and protein
   clusters side by side, place the trajectory in the tissue (Xenium, imaging, Visium), and
   report whether the technologies agree on each donor's progression.

Every analysis is a **versioned record** with a hash:
- its spec;
- its input datasets and their versions;
- the release;
- the seed;
- the software.

It is run by the engine (locally or on SLURM), as decided for deconvolution (E2), so its results
can be cited and re-run.

## 2. Design

### 2A. One framework, a feature space per technology

`metaatlas.unsupervised` has four stages:

| Stage | Methods |
|---|---|
| **Normalise** | depends on the technology (below) |
| **Reduce** | PCA by default; diffusion maps for trajectories. UMAP and t-SNE are only for display, never an input to clustering or tests |
| **Integrate** | **Harmony** by default (on the PCA); **scVI** for RNA when torch (and ideally a GPU) is available; *none* |
| **Cluster** | **Leiden** on a kNN graph by default; k-means, Gaussian mixture, or k-means with k chosen by BIC (from vtea-core) for imaging |

The feature space and normalisation for each technology:

| Technology | Features | Normalisation and batch keys |
|---|---|---|
| **snRNA-seq / scRNA-seq** | counts from the expression store (E1.3); highly variable genes chosen per batch, then combined | library-size log1p (CP10k) or analytic Pearson residuals; batch: dataset, site, chemistry |
| **Xenium** | panel genes. Across v1 and 5K, the **shared genes** only (D17); a 5K-only run may use all 5K genes | counts per cell area or library size, log1p; batch: run, slide, **panel family**; cells with too few transcripts are left out (QC, E1.4) |
| **Imaging cytometry** | object features: marker intensities (matched by `target_hgnc`, so panels from different sites line up), morphology (volume, shape), optionally neighbourhood composition | arcsinh (cofactor per marker) or log; scaled per dataset; batch: dataset, site, staining run, reagent lot (from the reagent records) |
| **Visium** | spot transcriptomes from the expression store; deconvolved composition (E2) as a second view | as RNA. Each spot is a **mixture**, so spot clusters are **tissue domains**, not cell states (§2B) |

**Scale.** Millions of cells per technology are expected (§0), so runs above 500,000 cells use
**sketching** by default:
1. A geometric sketch of the cells, with a quota per donor, is reduced, integrated and
   clustered.
2. The other cells are placed by nearest neighbours in the reduced space.

The sketch, the projection error on held-out cells, and the seed are recorded. Runs go through
the engine's executors, with a GPU for scVI where there is one. The IBIF facility GPU server is
not yet an executor (pipelines docs).

**RNA velocity** is out of scope (§0). Unspliced counts are not reliable in single-nucleus
and spatial data.

### 2B. Visium

Visium spots (55 µm) hold several cells each, so unsupervised analysis of Visium means three
things:
- **Spot domains, as probabilities:**
  - **The model:** a mixture model over spot transcriptomes, after reduction. Each spot gets a
    **probability for each domain**, not one label.
  - **Spatial smoothing, on by default:** a prior says neighbouring spots tend to share a domain
    (a Potts-type prior over the spot lattice). Its strength is a setting, and "off" is an
    option. It manages the noise of spatial sampling.
  - **The result:** tissue domains such as cortex, medulla, glomeruli and injured regions, with
    each spot's uncertainty.
  - **Between cohorts:** each donor's expected domain proportions (the sum of the spot
    probabilities) are compared.
  - **Maps:** they show the most likely domain and its probability.
- **Spatial axes and gradients:** pseudotime over spots, from a start domain (for example, healthy
  cortex) towards an injury domain, gives a tissue axis. It is labelled as a **spatial gradient
  of mixtures**, not a cell trajectory.
- **Cell states in spots:** once the atlas has trajectory states from the cell-resolved
  technologies (§2D-3), they join the deconvolution reference (E2). Each spot then gets its
  fraction of each state, such as early or late injured PT, so states can be placed in the Visium
  tissue.

E3 (niches) and E4 share the spot graph and the deconvolved compositions. E3's niches are
compositions; E4's domains are transcriptomes. Both are reported, and the overlap between them is
shown.

### 2C. Quality of integration and clusters

An embedding that has merged donors' biology away, or a cluster made by one batch, would mislead
every later step. So every run reports:
- **Batch mixing and biology kept:**
  - the mixing scores iLISI and kBET for batch;
  - cLISI and the silhouette for the labels it should keep (atlas types where known).

  A run that mixes batch by erasing types is flagged.
- **Donor- and batch-driven clusters:** a cluster with more than a set share (default 50%) of its
  cells from one donor, dataset or batch level is flagged as a possible artefact, not named as a
  type.
- **Stability:** for clusters, the adjusted Rand index (ARI) across seeds and across subsamples of
  donors (leave-donors-out); for trajectories, the pseudotime correlation.
- **Choice of resolution:** stability against resolution, shown as a curve; the chosen value is
  recorded.

### 2D. Integrated deliverables (several technologies together)

1. **An atlas RNA reference.**
   - **Joint embedding:** snRNA-seq, scRNA-seq and Xenium in one space, on the genes they share,
     with technology and panel family as batch.
   - **Clusters and labels:** consensus clusters, mapped onto the hierarchy; Xenium cells get
     labels by transfer (kNN, with a confidence) where the panel is too small to cluster alone.
   - **Reference for deconvolution:** the reference's finest clusters, and trajectory states,
     are offered to E2 as the Visium reference, beside the hierarchy's deepest level.
2. **RNA–protein cluster correspondence.**
   - **The table:** imaging clusters (protein and morphology) against RNA clusters, from three
     independent links:
     1. shared markers: each imaging channel's `target_hgnc` and the cluster's mean RNA of that
        gene;
     2. the M6 hierarchy, where both are mapped;
     3. **the same cells**, where post-Xenium IF (E1.12) measures protein in Xenium cells. This
        is the strongest bridge.
   - **What it gives:** a correspondence table with a confidence for each pair, and pairs that
     disagree flagged.
3. **One trajectory seen by several technologies.**
   - **Where it is fitted:** a trajectory (for example, PT repair) is fitted where it is best
     resolved, in snRNA-seq or Xenium.
   - **Mapping it elsewhere:**
     - to imaging, through the correspondence (2) and a protein-based pseudotime fitted on the
       same states;
     - to Visium, through state fractions (§2B).
   - **Per donor:** each technology gives the donor's **progression**: the share of its cells
     past the branch point, and its mean pseudotime per lineage.
   - **Concordance:** progression is compared between technologies like proportions in M6
     (CCC, Bland–Altman), with the expected agreement under sampling.
4. **Trajectories in the tissue.**
   - **Maps:** Xenium and imaging cells carry pseudotime and lineage, so maps show where each
     state sits.
   - **With niches:** where E3's niches exist, each niche's pseudotime distribution is reported
     (for example, failed-repair PT concentrated in the injury niche), per donor and cohort.
   - **Visium:** shows the same through state fractions per spot.
5. **Cohort comparisons along the trajectory, with the donor as unit.**
   - **Progression:** per donor, the share of cells past the branch point and its pseudotime
     quantiles. These are compared between cohorts with M5's models (a feature model for
     pseudotime, a composition model for lineage shares).
   - **Expression along pseudotime:** cells are binned by pseudotime per donor; pseudobulk counts
     per donor × bin are modelled with spline terms in pseudotime and their interaction with
     cohort, with the E1.6 machinery (voom).
   - **No cell-level shortcut:** a cell-level test of the same question (tradeSeq on pooled
     cells) is shown, with VV-STAT-02's warning; it is never the default.
   - **Imaging:** the same is done with marker intensities, using the feature models.

### 2E. Records and outputs

An **analysis** is a spec (YAML) that is registered, versioned and hashed like a pipeline or an
integration:

```yaml
metaatlas_analysis_version: 1
name: pt-repair
release: atlas-2026.12
select: {modality: [snrnaseq, xenium], cohorts: [REF, AKI, CKD], types: [PT]}
features: {genes: shared, hvg: 2000}
integrate: {method: harmony, batch: [dataset, panel_family, modality]}
cluster: {method: leiden, resolution: [0.4, 0.8, 1.2], stability: {seeds: 5, leave_donors_out: 0.2}}
trajectory: {method: slingshot, start: "PT healthy", ends: []}
sketch: {cells: 200000, per_donor_min: 500}
seed: 20261201
```

A run writes `store/analyses/<name>/<run>/`:

| File | Contents |
|---|---|
| `embedding.zarr` | PCA, integrated, UMAP, diffusion components |
| `clusters.parquet` | per resolution |
| `trajectory.parquet` | pseudotime and lineage weights |
| `markers.csv` | the markers of each cluster |
| `quality.json` | §2C |
| `run.json` | provenance |

Cluster labels and pseudotime are added to the object tables as an **annotation source**
(`cell_type_source = analysis:<name>@<run>`), so mapping, experiments and the GUI use them like
any other label.

### 2F. Cell states, new hierarchy nodes, and comparable markers

Three kinds of curated, versioned records (§0). Each has an author, a date, the evidence, and a
review status, like the catalogue's other records.

**Cell states (user-defined).** A state is a named set of cells, defined by any of:
- labels from a source;
- clusters of an analysis run;
- atlas hierarchy nodes;
- marker rules (IBIF napari phenotype rules), such as `HAVCR1 high and VCAM1 high within PT`.

Trajectories are specified between states: a start state, optional end states, and the cells
in scope. So any lineage can be studied, not only proximal tubule repair. States are reused as
experiment groups ("the share of each donor's cells in state X") and as Visium reference
states (§2B).

**New hierarchy nodes from clusters.** An atlas-level cluster can be **proposed** as a new node
under an existing one. The proposal carries its evidence:
- its stability across seeds and donors;
- that it is not batch- or donor-driven (§2C);
- its marker genes or proteins;
- that it is distinct from its siblings, by its separation in the embedding and by marker
  tests at donor level;
- the donors and technologies it is found in.

A reviewer accepts or rejects it. If it is accepted:
- a **new hierarchy version** is made (the hierarchy becomes a versioned catalogue record);
- the cluster's labels map to the new node;
- a Cell Ontology term is suggested where one fits, otherwise the node is marked as an atlas
  term.

Integrations and experiments name the hierarchy version they used.

**Comparable imaging markers (user-defined, adjudicated).** A **marker comparability record**
says that a marker, by HGNC target, is comparable across a set of panels, sites, staining runs
and years. It also says after which normalisation. Its evidence is:
- the distributions after normalisation;
- bridging samples or controls stained in both, where they exist;
- the agreement of cell-type-specific levels across sites.

A curator proposes the record, and an **adjudicator**, a different person, accepts or rejects
it. Only accepted markers enter a joint imaging embedding across panels. The others are
analysed per panel, and the analysis says which markers it left out and why.

## 3. Tasks

| Task | Description |
|---|---|
| E4.0 | Analysis records: spec, registry, hash, run folder; engine integration (local / SLURM / GPU); sketching and projection |
| E4.1 | Feature spaces and normalisation per technology (§2A), including the marker harmonisation for imaging by `target_hgnc` and the shared-gene rule for Xenium panels |
| E4.2 | Reduction and integration: PCA, Harmony (default), scVI plug-in (optional extra), diffusion maps; UMAP / t-SNE for display |
| E4.3 | Clustering: Leiden over resolutions, k-means / GMM / BIC-k for imaging (from vtea-core); stability (seeds, leave-donors-out); markers per cluster |
| E4.4 | Quality report (§2C): iLISI / cLISI, kBET, silhouette; donor- and batch-driven cluster flags |
| E4.5 | Cluster labels as an annotation source; clusters into M6's mapping editor; import of IBIF napari Cytometry clusters and trajectories as runs of the same kind |
| E4.6 | Trajectories: Slingshot (lineages, curves, pseudotime, weights) and diffusion pseudotime, sharing vtea-core's ports with IBIF napari's Trajectory tab (one implementation); start and end states from labels |
| E4.7 | Visium (§2B): spot domains with a spatially aware graph; spatial gradients; state fractions per spot through E2's deconvolution with trajectory states in the reference |
| E4.8 | Integrated deliverable 1: atlas RNA reference (snRNA / scRNA / Xenium on shared genes), label transfer with confidence |
| E4.9 | Integrated deliverable 2: RNA–protein cluster correspondence from markers, the hierarchy and post-Xenium IF (E1.12) |
| E4.10 | Integrated deliverables 3–4: one trajectory across technologies (imaging protein pseudotime; Visium states); per-donor progression and its concordance between technologies; trajectory × niche (E3) |
| E4.11 | Experiment outcomes: `clusters` (proportions, composition models), `progression` (pseudotime and lineage shares per donor), `along_pseudotime` (donor × bin pseudobulk with spline × cohort terms; intensities for imaging) |
| E4.12 | GUI, in a new Analyses section:<ul><li>embedding views, from E2.1, coloured by cluster, donor, batch, gene or pseudotime;</li><li>the cluster heat map and marker table, and the stability curve;</li><li>the quality report;</li><li>the lineage view, with features along pseudotime per cohort and donor bands;</li><li>the correspondence view;</li><li>tissue maps of states.</li></ul>It keeps the web path (D16) |
| E4.13 | Synthetic tier S5 (§4) |
| E4.15 | Cell state records (§2F): definitions from labels, clusters, nodes or marker rules; versions; use as trajectory endpoints, experiment groups and Visium reference states |
| E4.16 | Node proposals (§2F): evidence pack, review and acceptance; hierarchy as a versioned catalogue record; integrations and experiments name the hierarchy version |
| E4.17 | Marker comparability records (§2F): proposal with evidence, adjudication by a second person, use in imaging feature spaces (E4.1) |
| E4.14 | V&V VV-UNS-* (§4); user guide; reference fixtures from R (Slingshot, tradeSeq, Harmony) and Python (scanpy, leidenalg) |

## 4. Verification & validation

**Synthetic tier S5 (states and lineages).** For the synthetic donors:
- **Two unrelated planted lineages**, so that nothing depends on one biology:
  - a branching trajectory in proximal tubule: healthy → injured → either repaired or failed
    repair;
  - a linear one in another type, such as endothelial activation.

  Donors sit at known positions along each, and AKI donors are shifted by a planted amount.
- **A planted sub-type:** a sub-type that the hierarchy lacks, for the node proposal workflow.
- **Imaging panels from several sites:** some markers comparable after normalisation, and one
  that is not (a planted site-specific shift that normalisation cannot remove).
- **The same states in every technology:**
  - snRNA-seq: gene programmes along pseudotime;
  - Xenium: the panel genes of those programmes;
  - imaging: marker intensities and morphology, such as HAVCR1 (KIM-1), VCAM1 and PROM1, plus
    cell volume;
  - Visium: spots as mixtures, with a spatial gradient of injury.
- **Planted batch effects:** site, dataset, panel family and staining run.
- **A planted artefact cluster:** one donor-specific cluster.
- **Post-Xenium IF on some sections,** with known protein–RNA relationships, as the bridge.

| ID | Kind | Requirement | Acceptance (draft) |
|---|---|---|---|
| VV-UNS-01 | verification | Reduction and clustering are computed exactly | PCA equals NumPy's SVD (signs aside, 1e-8); Leiden equals leidenalg with the same graph and seed; Harmony agrees with the R package on fixtures (1e-4); results identical for the same seed |
| VV-UNS-02 | validation | Integration removes batch and keeps biology | On S5 with planted batches: iLISI and kBET reach the levels of a batch-free control; cLISI and silhouette for planted types stay within 0.05 of that control; a run that over-corrects (merging two planted types) is flagged |
| VV-UNS-03 | validation | Clusters recover the planted types and states, per technology | Adjusted Rand index against the truth: ≥ 0.85 for snRNA-seq and 5K Xenium, ≥ 0.75 for v1 Xenium and imaging (draft) |
| VV-UNS-04 | validation | Artefact and unstable clusters are flagged | The planted donor-specific cluster is flagged; stability is reported, and stable clusters reach ARI ≥ 0.9 across seeds |
| VV-UNS-05 | validation | Trajectories recover pseudotime and branches | Spearman correlation with the true pseudotime ≥ 0.9 (RNA), ≥ 0.8 (imaging); branch assignment ≥ 90% correct past the branch point; agrees with R Slingshot on fixtures (verification) |
| VV-UNS-06 | validation | Cohort tests along trajectories are calibrated and powered | Under the null, progression and along-pseudotime tests hold their level (as VV-STAT-01); the planted AKI shift is detected with the expected power; the pooled-cell test's inflated error is shown (as VV-STAT-02) |
| VV-UNS-07 | validation | RNA–protein correspondence is right | The planted RNA ↔ protein cluster pairs are recovered; the post-Xenium IF bridge alone recovers them on its sections |
| VV-UNS-08 | validation | Visium domains and states | The most likely domains recover the planted domains (ARI ≥ 0.8); the domain probabilities are calibrated (spots given p ≈ 0.7 are right about 70% of the time, within sampling error); smoothing improves ARI on noisy spots and can be turned off; spot state fractions correlate with the truth (r ≥ 0.8) |
| VV-UNS-09 | validation | Technologies agree on donor progression | Per-donor progression concordance between technology pairs within the expected range under sampling (as VV-INT-03) |
| VV-UNS-10 | verification | Analyses are reproducible and traceable at scale | The same spec, seed and release give identical results; every result names its analysis version; for 5 × 10⁶ cells per technology, the sketch-and-project run finishes within budget, and the projected labels agree with a full run on ≥ 95% of cells (checked on 10⁶ cells, where a full run is possible) |
| VV-UNS-11 | verification | The GUI views keep their web path | As VV-GUI-04 |
| VV-UNS-12 | validation | Trajectories work between any user-defined states | Both planted lineages are recovered from states defined in each of the four ways (labels, clusters, nodes, marker rules); results are identical whichever way defines the same cells |
| VV-UNS-13 | validation | Clusters propose the right new nodes | The planted sub-type is proposed with complete evidence; the planted artefact and batch clusters are not; an accepted proposal makes a new hierarchy version, and results name it |
| VV-UNS-15 | validation | An atlas RNA reference labels Xenium cells by transfer | Labelled Xenium cells ≥ 95 % right (each panel family ≥ 90 %), ≥ 90 % labelled; the confidence calibrated (ECE ≤ 0.05); cells of a type the reference lacks ≥ 85 % flagged novel, others ≤ 2 % |
| VV-UNS-14 | verification | Only adjudicated markers are pooled | Markers without an accepted comparability record stay per panel and are listed; a proposal cannot be accepted by its own author; the planted non-comparable marker is shown as such by its evidence |

## 5. Dependencies and order

- **Needs:**
  - E1.3 and E1.6: the expression store and the pseudobulk model, already built;
  - M5 and M6: the donor-level models, the hierarchy and concordance;
  - E2: the Visium import and deconvolution (for E4.7) and the embedding views (for E4.12).
- **Uses where available:**
  - E3's niches (trajectory × niche);
  - E1.12's post-Xenium IF (the RNA–protein bridge);
  - IBIF napari's and vtea-core's clustering and trajectory code (shared, not duplicated).
- **Order:**
  1. E4.0–E4.6 with snRNA-seq, Xenium and imaging; these can start now on tier S5.
  2. E4.11, so cohorts can be compared early.
  3. Visium (E4.7) after E2.
  4. The integrated deliverables (E4.8–E4.10).
  5. The GUI (E4.12) alongside.
- **Python packages, as optional extras:**
  - `unsupervised`: scanpy, leidenalg, harmonypy, umap-learn;
  - `scvi`: scvi-tools and torch.

  They are pinned like the others.

## 6. Open questions

- **Domains and niches: one definition or two?**
  - **The two definitions:**
    - E3 defines **niches** by **which cell types** are in a spot (its composition, from
      deconvolution).
    - E4 defines **domains** by the spot's **whole transcriptome**, including genes that mark
      states, not types.
  - **Separate, so far:** often they will agree, but not always. An injured region can have the
    same cell types as healthy cortex in different states. So the plan keeps them separate, both
    probabilistic and both smoothed, and reports how they overlap.
  - **The alternative:** one joint definition, using composition and transcriptome together, so
    the atlas has a single set of spatial units. Which is wanted?
- **Who adjudicates:** who may accept marker comparability records and node proposals? One
  named adjudicator per atlas, or any curator other than the author?

(Answered on 2026-12-06 and recorded in §0:
- Harmony by default;
- user-defined states;
- node proposals;
- adjudicated markers;
- millions of cells;
- no RNA velocity;
- probabilistic, smoothed Visium domains.)

## References

- Traag VA, Waltman L, van Eck NJ. From Louvain to Leiden: guaranteeing well-connected
  communities. *Sci Rep* 9:5233 (2019).
- Korsunsky I, et al. Fast, sensitive and accurate integration of single-cell data with
  Harmony. *Nat Methods* 16:1289–1296 (2019).
- Lopez R, et al. Deep generative modeling for single-cell transcriptomics (scVI). *Nat Methods*
  15:1053–1058 (2018).
- Street K, et al. Slingshot: cell lineage and pseudotime inference for single-cell
  transcriptomics. *BMC Genomics* 19:477 (2018).
- Van den Berge K, et al. Trajectory-based differential expression analysis for single-cell
  sequencing data (tradeSeq). *Nat Commun* 11:1201 (2020).
- Haghverdi L, et al. Diffusion pseudotime robustly reconstructs lineage branching. *Nat Methods*
  13:845–848 (2016).
- Büttner M, et al. A test metric for assessing single-cell RNA-seq batch correction (kBET).
  *Nat Methods* 16:43–49 (2019).
- Hie B, et al. Geometric sketching compactly summarizes the single-cell transcriptomic
  landscape. *Cell Syst* 8:483–493 (2019).
- Asghari et al. *Sci Adv* (2025): the per-dataset trajectory analysis that IBIF napari's
  Trajectory tab implements.
