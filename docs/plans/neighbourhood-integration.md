# Plan: neighbourhood-based integration, anchored on spot-based spatial transcriptomics

M6 integrates modalities through **cell types**: each modality's labels map onto one
hierarchy, and donors' proportions are compared. This plan adds a second meeting point,
**tissue neighbourhoods** (niches): small areas of tissue with a characteristic mix of cell
types.

Spot-based spatial transcriptomics (10x Visium) is the natural anchor. Each spot (55 µm
across) is already a neighbourhood: a small piece of tissue with a measured transcriptome and,
after deconvolution (E2: ENIGMA, cell2location, RCTD), an estimated cell type composition. The
cell-resolved modalities can be cut into neighbourhoods of the **same size and shape**:
- 3D cytometry and multiplex IF (objects with positions);
- Xenium, in v1 and 5K panels (E1).

Neighbourhoods of all modalities can then be described by the same thing: their cell type
composition on the atlas hierarchy. That gives the following:

1. **One set of niche types for the atlas.** These are defined on Visium spots, then
   recognised in imaging and Xenium.
2. **Niche abundance per donor, in every modality.** It is compared like cell type proportions
   (M6 concordance), and between cohorts (M5 composition models: is the injury niche more
   common in AKI?).
3. **Niche-level molecular profiles.** Visium gives each niche's transcriptome per donor
   (pseudobulk over its spots). Imaging gives the same niche's protein levels and morphology,
   and Xenium its single-cell transcriptomes. So the niche, not only the cell type, links
   protein, RNA and morphology across donors.
4. **A check on deconvolution.** Xenium and imaging *virtual spots* have a known composition
   (the cells in them). Comparing them with deconvolved Visium spots of the same donors and
   regions measures each method's bias at the niche level.

IBIF napari already computes neighbourhoods on cell-resolved data:
- windows of a radius around each object, their composition, and k-means neighbourhood types;
- *spatial levels*, where neighbourhoods become objects of their own.

metaatlas reads those, and computes the spot-matched windows itself so that every modality
uses the same geometry.

**Status:** built on synthetic data, with the open items named below (extension **E3**). It extends M6, after E2 (Visium import and
deconvolution) and E1.3 / E1.6 (expression store, pseudobulk). The requester's answers are
recorded in §0.

**Step 1 is built** (2026-12-07):
- E3.1, the window engine (`integrate.neighbourhoods`): Visium-lattice and per-cell windows,
  whole, single or stacked slabs, exact edge coverage, compositions at a hierarchy depth;
- E3.9, the niche tier (`vv.synth.niches`): imaging sections and 50 µm volumes in planted
  niches;
- VV-NBH-01, 02 and 11.

**Step 2 is built** (2026-12-07):
- E3.3 and E3.4 on cell-resolved windows (`integrate.niches`): CLR features, k-means with
  bootstrap stability, joint definition across modalities, transfer with confidence and a
  G-test for unassigned windows, and a versioned `NicheRegistry`;
- VV-NBH-03, 04 and 08.
- Gene-programme features came later (E3.3's second part, below); Xenium windows are still open.

**Step 3 is built** (2026-12-10):
- the niche definition is refined as a multinomial mixture, and transfer uses its posterior
  (the nearest CLR centroid over-counted injury by about 0.1 per donor);
- E3.6: niche abundance per donor × modality in integrations (`niches:`), in the donor table,
  and niche concordance between modality pairs;
- E3.7, the composition part: a `niche` outcome in experiments, fitted with the composition
  models;
- the window engine's edge coverage is now exact in closed form, and windowing is vectorised
  (about 15× faster);
- VV-NBH-05 (the imaging half) and VV-NBH-06.

**The Visium parts are built** (2026-12-10): E3.2 and E3.5 (`integrate.spots`).
- **E3.2:** spots are niche windows, from deconvolution (run as a pipeline or imported). The
  composition is a probability: a spot carries expected counts, its proportions × cells per
  spot (a setting, or the abundance result's total). Smoothing over lattice neighbours is
  optional. `Integrations.windows` gives spots for a joint definition.
- **E3.5:** an optional bias correction. Its factors are either calibrated against a
  cell-resolved modality of the same donors (a fixed point on the corrected spots' mean, not a
  ratio of means) or given. Each factor has a donor-bootstrap interval, and is "supported"
  only when the interval excludes 1. Results are reported with and without the correction
  (`<modality>:corrected`).
- VV-NBH-13, the Visium half of VV-NBH-05.
- **What the validation found:** a factor calibrated against different sections also carries
  those sections' differences. With 10 donors, podocytes get 0.43 with no bias planted, and
  no factor is supported. Use factors from a study built to measure them, or many donors.
- See [`../integration.md`](../integration.md#visium-spots-as-neighbourhoods-e32-e35).

**The GUI is built** (E3.8, VV-NBH-09): Integration → Results → Neighbourhoods. It shows the
niche × type composition (click a niche for its concordance), niche proportions per donor for
each modality, with and without the correction (click a donor for its section's niche map), the
niche map (spots over the H&E for Visium, window centres for imaging), niche concordance with
Bland–Altman, and the bias factors with their intervals. All of it comes through one endpoint,
`GET /integrations/{name}/runs/{run}/niches`, with contract cases. Marker genes per niche wait
for the expression parts (E3.7).

**Adjacent sections are built** (E3.11, 2026-12-11; VV-NBH-10 and VV-NBH-14):
- **The link:** the catalogue's `adjacent`, `adjacent_distance_um` and optional
  `adjacent_transform` (an affine JSON, e.g. IBIF napari's).
- **Registration:** the H&E's darkness against the adjacent cells' density (NCC). It runs a
  rotation search, then a similarity, then an affine. The uncertainty comes from the NCC's
  curvature. Lucas–Kanade refinement on blocks is optional.
- **Spot by spot:** comparisons against the deconvolution, within the study's `flag_um` /
  `refuse_um`.
- See [`../integration.md`](../integration.md#adjacent-sections-e311).
- **What the validation found:** the residual beyond the planted 6 µm warp is 7.0 µm on
  average (worst 10.0). That misses this plan's spot radius / 4 (6.9 µm), so the limit is a
  spot radius / 3. It costs nothing at the spot level: per-spot errors equal those with the
  cells' true positions (×0.99). The reported uncertainty covers the residual (largest ratio
  0.95). The synthetic tissue's interior has uniform density, so only the outline and the niche
  borders steer the fit. The non-rigid step cannot help there, and is off by default.

**Niche-level expression is built** (E3.7, VV-NBH-07, 2026-12-11): niche pseudobulk (Visium)
and niche protein profiles (imaging) are experiment outcomes (`expression` / `feature` with
`by: niche`), over an integration run's niches; see [`../experiments.md`](../experiments.md).
- **What the validation found:** the planted HAVCR1 ×3 in PT of the injury niche (AKI) gives
  ×1.73 in the injury niche's pseudobulk, p 0.029. Other cells dilute it. The other niches show
  nothing (p ≥ 0.14). The null rejection rate is 0.042.
- **Limitation:** the quick atlas has one AKI donor with Visium, so the planted test is the
  single pre-specified one, not a genome-wide discovery.
- **Fixed along the way:** a cell type, or niche, absent from one of a donor's sections
  wrongly set the donor's pseudobulk missing.

**Gene programmes are built** (E3.3's second part, VV-NBH-12, 2026-12-12):
- **Programmes:** versioned records (`integrate.programmes`); a spot's score is log1p of the
  mean CP10k of the genes; NA when less than half the weight is measured.
- **In the definition:** the planned joint clustering (composition and scores together) failed
  the validation, and a hierarchical split replaced it:
  - **What failed:** at programme weight 1, the mixture merged healthy and injured cortex even
    when started from the true labels. At heavier weights, other niches broke.
  - **The split:** the composition niches are kept as they were. Each is split in two where its
    composition-adjusted scores form two populations (BIC, the smaller ≥ 15%, the means ≥ 1.5 sd
    apart).
  - **Imaging:** both halves keep the niche's composition, so imaging gets the pair's
    composition-equivalent group ("A | B"), flagged in `equivalent_group`.
  - **Not a setting:** the programme weight is not a clustering weight, as §2B planned, because
    the split makes it unnecessary.
- **What the validation found:** on 203 pure Visium spots, healthy against injured cortex was
  told apart with a balanced accuracy of 89% (the best threshold on the true labels: 95%).
  Composition alone merges them. All 427 imaging windows of the pair got the group label, and no
  other niche was grouped or split.
- **Still open:** Xenium windows with programme scores (they need E1.13); programmes `found`
  from the atlas snRNA-seq.

## 0. Answers that shape this plan (2026-11-29)

| Question | Answer | What it changes |
|---|---|---|
| Should a joint niche definition become the default when Visium misses small niches? | **Yes** | The **joint definition** is the default (§2B): Visium spots and the cell-resolved windows are clustered together, with modality as a batch. A Visium-only definition stays available |
| Is a 10 µm slab the right match for thick 3D cytometry volumes? | **Selectable; volumes are usually about 50 µm thick** | Slab thickness is a setting per dataset. The default is the whole volume (usually about 50 µm). A Visium-matched slab (10 µm), or a stack of slabs each its own window, are options (§2A). Thickness is recorded with every window, and windows of different thickness are not compared without saying so |
| Are any Visium sections adjacent to imaged or Xenium sections? | **They may be; make it selectable** | A selectable **adjacent-section mode** (E3.11): where the curator links a Visium section to an adjacent imaging or Xenium section, they are registered and compared spot by spot, beside the per-donor comparison |
| Should metaatlas run deconvolution itself, and with which reference? | **As part of a workflow / pipeline** | Deconvolution is a **pipeline step** (E2.5). Its method, settings and single-cell **reference** are inputs of the pipeline spec, so they are versioned and hashed with it. Results made elsewhere can still be imported (E3.2). The default reference is the atlas's snRNA-seq at the deepest level of the hierarchy (E2, §0) |
| Gene programmes in the niche features? | **Yes** (2026-11-29) | Niches are described by composition **and** gene-programme scores where a modality measures RNA (§2B). Transfer to imaging, which has no transcriptome, uses composition alone, and says which niches it cannot tell apart |
| Past what section distance is spot-by-spot comparison refused? | **User-definable** (2026-11-29) | The adjacent-section mode (E3.11) has two user-set limits, recorded with every result: a **flag** distance and a **refuse** distance |

## 1. What a user does (journey J11)

1. **Define the niche types.** In Integration → **Neighbourhoods**:
   - choose the Visium datasets, the deconvolution run (method and reference; or several,
     compared), the cell-resolved datasets and their slab thickness, and the hierarchy depth;
   - cluster the compositions of spots and virtual spots together into niche types (the
     default joint definition; Visium-only is an option);
   - name each niche (e.g. *healthy cortex*, *injured PT with macrophages*, *fibrotic
     interstitium*, *glomerular*) from its composition heatmap and its marker genes
     (pseudobulk over its spots);
   - save the niche definitions as a versioned record, like the cell type hierarchy.
2. **Recognise the niches in imaging and Xenium.** Their datasets get virtual spots at the same
   size, and each window is assigned the nearest niche type by composition, with a confidence.
   IBIF napari neighbourhood levels can be brought in too, and mapped to the niches the way
   labels map to cell types.
3. **Compare.** The donor × modality table gains niche abundance:
   - **Concordance:** imaging against Visium per niche, with the known biases stated.
   - **Experiments:** compare niche proportions between cohorts, with covariates and batch.
   - **Niche-level expression:** a gene's pseudobulk in a niche, compared between cohorts,
     with the donor as the unit.
4. **Look.** Niches are drawn as maps:
   - on the Visium H&E (spots coloured by niche);
   - on imaging and Xenium cells (each cell coloured by its window's niche).

   Clicking a niche on a donor's bar leads to that donor's spots and windows.

## 2. Design

### 2A. One geometry for all modalities

| Modality | Neighbourhood | Composition from |
|---|---|---|
| Visium | the spot: a 55 µm disc in a 10 µm section | deconvolution (per method), mapped through the hierarchy |
| Visium HD | 2–16 µm bins, aggregated to 55 µm discs | as Visium |
| Xenium (v1 / 5K) | virtual spots: 55 µm discs on the Visium lattice (100 µm apart), or around each cell | the cells whose centroids fall inside, by their mapped type |
| Multiplex IF (2D) | virtual spots, as Xenium | as Xenium |
| 3D cytometry | virtual spots: 55 µm cylinders through a **slab of selectable thickness**. The default is the whole volume, usually about 50 µm. The options are a Visium-matched 10 µm slab, or consecutive slabs, each a window of its own (§0) | the cells inside, by type |
| IBIF napari levels | imported windows / regions with their composition and type | IBIF napari's export of a level's table |

- **Size, lattice and slab:** these are settings, recorded with each result. Disc size and
  lattice default to Visium's. Slab thickness defaults to the whole 3D volume (usually about
  50 µm), and is selectable per dataset (§0).
- **Thickness matters:** a 50 µm cylinder holds about five times the cells of a 10 µm one, and
  small or rare types are found more reliably. So a window's thickness is recorded:
  - niche transfer uses compositions (fractions), not counts;
  - concordance between a 50 µm window and a 10 µm Visium spot is reported with the thickness
    stated;
  - a sensitivity check (whole volume against 10 µm slabs of the same volume) shows how much
    the choice changes each niche's abundance.
- **Window size:** a window's composition depends on its size, so neighbourhoods of different
  sizes are never compared directly. IBIF napari levels with another radius are recomputed at
  the spot size when their objects are available. When they are not, they are kept apart.
- **Edges:** windows that reach past the tissue or the image are dropped, or kept with their
  covered fraction recorded.

### 2B. The niche definition

- **Features (§0):** two parts.
  - **The composition vector** at a chosen hierarchy depth. This is the one currency all
    modalities share.
  - **Gene-programme scores**, where a modality measures RNA: Visium spots, and Xenium windows
    when the programme's genes are on the panel (E1.13; a programme with too few of its genes
    on a panel is NA there, not 0). Programmes are gene sets with weights:
    - **found:** learnt from the atlas's snRNA-seq (for example NMF on pseudobulk per donor and
      type);
    - **curated:** for example injury or fibrosis signatures;
    - **imported.**

    Each programme is a versioned record, like the hierarchy.
- **Clustering with both parts:** composition and the programme scores together, each part
  scaled so neither dominates. The weight of the programmes is a setting, recorded with the
  niche version.
- **Transfer to imaging,** which has no transcriptome, uses composition alone. Niches that
  differ only in their programmes (the same cells, a different state, such as injured or not)
  cannot be told apart there. They are merged into a **composition-equivalent group** for
  imaging, and the group is reported as such, never silently split.
- **Clustering:** k-means or a Gaussian mixture on Visium spot compositions. A centred
  log-ratio transform is used, with a pseudocount. The number of types is chosen by stability
  across resamples and by the curator.
- **Transfer to other modalities:** the nearest centroid in the same transform, with a
  distance-based confidence. Windows far from every centroid are *unassigned*, not forced into
  a type.
- **Batch and bias:** deconvolution biases a spot's composition in known ways, for example
  under-recovered fragile types (M6 concordance measures this per method). An optional
  correction removes the per-type bias measured by concordance before transfer. Results are
  reported with and without it.
- **Joint definition (the default, §0):** spots and virtual spots are clustered together, with
  the modality as a batch (centred per modality before clustering, or a batch-aware mixture),
  so niches smaller than a spot, which the cell-resolved data show, are not missed. Each niche
  records the share of its members from each modality. A niche found only in cell-resolved
  data is marked as such. A **Visium-only** definition stays available.
- **The niche record:** niches are versioned records in the catalogue. Each holds its
  centroids, transform, depth, the source datasets and method, and the curator's names. Every
  result cites the niche version it used.

### 2C. Outputs

- **Per window:** modality, dataset, position, composition, niche type, confidence, and the
  covered fraction.
- **Per donor × modality × niche:** window count, proportion, and the mean composition within
  the niche. These join the donor × modality table as niche columns, where missing is NA.
- **Niche concordance:** Lin's CCC, Bland–Altman and hierarchical bias tests, between modality
  pairs, as M6 does for cell types.
- **Niche pseudobulk (Visium):** counts summed per donor × niche over its spots, for the
  pseudobulk model (E1.6). Niche marker genes, and cohort differences within a niche.
- **Niche protein profiles (imaging):** per donor × niche, the mean of each marker per cell
  type inside the niche's windows. For example, CD68 in macrophages of the injury niche against
  the healthy niche.
- **Experiments:** a new outcome, `{niche: {definition: <name@version>, modality: …}}`, whose
  composition model is M5's (propeller-style by default) over niche counts per donor.

## 3. Tasks

| Task | Description |
|---|---|
| E3.1 | Window engine (`metaatlas.integrate.neighbourhoods`): spot-matched discs, cylinders and slabs on a lattice or around cells. Composition at any hierarchy depth, with edge handling. DuckDB over object tables, so millions of cells are windowed in chunks |
| E3.2 | Visium spots as neighbourhoods: composition from deconvolution, run as a pipeline step (E2.5) or imported, per method and reference; spot transcriptomes from the expression store |
| E3.3 | Niche definition: composition and gene-programme scores (programmes as versioned records: found from the atlas snRNA-seq, curated, or imported), with their transform and weighting; clustering with stability-based choice of k; naming; versioned niche records in the catalogue; optional joint definition |
| E3.4 | Niche transfer to imaging and Xenium windows (nearest centroid with confidence, unassigned windows), and mapping of imported IBIF napari neighbourhood types to atlas niches (a mapping table, as for labels) |
| E3.5 | Optional deconvolution-bias correction from M6 concordance, reported with and without |
| E3.6 | Niche abundance in the donor × modality table; niche concordance between modality pairs |
| E3.7 | Niche outcome in experiments (composition models over niche counts per donor); niche pseudobulk (Visium) and niche protein profiles (imaging) as feature outcomes |
| E3.8 | GUI, in Integration → Neighbourhoods:<ul><li>niche composition heatmap and marker genes;</li><li>niche maps on the Visium H&E and on imaging / Xenium cells;</li><li>niche proportions per donor, with drill-down to spots and windows;</li><li>concordance views.</li></ul>Each view is a plot specification with an endpoint and a contract case |
| E3.9 | Synthetic truth: planted niches (§4) |
| E3.10 | V&V VV-NBH-* (§4); user guide section; web-readiness note |
| E3.11 | **Adjacent sections (selectable).**<ul><li>**Linking:** the curator links a Visium section to an adjacent imaging or Xenium section of the same specimen (manifest field: the adjacent dataset and the distance between sections).</li><li>**Registration:** H&E or DAPI, affine then optional non-rigid, using IBIF napari's registration, or a transform imported from it.</li><li>**Per spot:** each spot gets the composition of the cells under its footprint in the adjacent section. Spot-by-spot comparisons then come beside the per-donor ones: per-spot concordance, and the agreement of niche types.</li><li>**Uncertainty:** registration error and section distance are recorded; spots near an edge or a large residual are flagged.</li><li>**User-definable limits (§0):** a *flag* distance, beyond which the comparison is shown with a warning, and a *refuse* distance, beyond which no spot-by-spot comparison is made and only the per-donor comparison remains. They are set per study (with defaults to be agreed from the first data), stored with the adjacent-section link, and recorded with every result.</li></ul> |

## 4. Verification & validation

**Synthetic truth.** S1's spatial process places cells by planted **niche types**. Each niche
type has a known composition and size. Examples:
- an *injury* niche of injured PT cells with macrophages and T cells;
- a *fibrotic* niche rich in fibroblasts;
- a *glomerular* niche of podocytes and endothelial cells;
- *healthy cortex*.

Each donor's niche proportions are drawn per cohort. Planted effects: the injury niche is
×1.5 in AKI, and the fibrotic niche is ×1.5 in CKD. The other synthetic tiers sample these
layouts:
- Visium spots (S3b) are made over them, with known compositions and spot counts;
- imaging (S1) and Xenium (S4) cells come from the same layouts, at their own sampling;
- some spots and windows straddle two niches, as real tissue does.

| ID | Kind | Requirement | Acceptance (draft) |
|---|---|---|---|
| VV-NBH-01 | verification | Window compositions are exact | Every window's counts equal an independent count of the cells inside its disc / cylinder; covered fraction exact for windows on edges |
| VV-NBH-02 | verification | Virtual spots match the Visium geometry | Lattice spacing, diameter and slab thickness as set; a window's cells are those within the radius (no off-by-one at the boundary) |
| VV-NBH-03 | validation | Niche types are recovered from Visium spots | With the perfect deconvolution: ARI ≥ 0.8 between found and planted niche types of spots wholly inside one niche; with each method's noisy deconvolution: ARI reported per method |
| VV-NBH-04 | validation | Niches transfer to imaging and Xenium windows | ≥ 90 % of windows wholly inside one planted niche get its type; windows unlike any niche are unassigned, not forced |
| VV-NBH-05 | validation | Niche abundance agrees across modalities | Per niche, the planted per-donor proportions are recovered in each modality within sampling error; concordance between Visium and imaging recovers a planted deconvolution bias within 0.02 |
| VV-NBH-06 | validation | Cohort differences in niches are found and calibrated | The planted ×1.5 injury niche in AKI is detected with the expected power; type I error under the null within VV-STAT-01's band |
| VV-NBH-07 | validation | Niche-level expression | A gene planted as up in the injury niche, in AKI only, is found by the niche pseudobulk model; no false niche effect under the null (type I error within band) |
| VV-NBH-08 | verification | Niche versions and provenance | Every result names its niche definition version; changing the definition gives a new version and leaves earlier results reproducible |
| VV-NBH-09 | verification | The GUI views keep their web path | As VV-GUI-04 |
| VV-NBH-10 | validation | Adjacent-section mode | Synthetic adjacent sections (the same layout, a known shift and warp, and a known change between sections): registration residual ≤ 1 spot radius / 4 (built: / 3 beyond the warp, see above); per-spot composition recovered within sampling error; niche agreement per spot ≥ 85 % away from niche borders |
| VV-NBH-11 | validation | Slab thickness | For synthetic 50 µm volumes, niche abundance from the whole volume and from 10 µm slabs both recover the truth; the reported difference matches the expected effect of thickness on rare types |
| VV-NBH-12 | validation | Gene programmes in niches | Synthetic niches that share a composition but differ in a planted programme (injured against healthy PT): found as two niches in Visium and Xenium, merged into one composition-equivalent group in imaging and reported as such; a programme with too few of its genes on a panel is NA there |
| VV-NBH-14 | verification | User-defined distance limits | Adjacent pairs below the flag distance are compared; between flag and refuse, compared with a warning; beyond refuse, not compared spot by spot; the limits used are recorded with each result |

## 5. Dependencies and order

- **Needs:**
  - E2.4–E2.5: Visium geometry and image; deconvolution import (ENIGMA, cell2location, RCTD);
  - E1.3 and E1.6: the expression store and the pseudobulk model;
  - M6: hierarchy, donor table and concordance;
  - for Xenium windows, E1.
- **Uses, but does not need:** IBIF napari's neighbourhood levels. A level's table, exported
  from the hierarchy map, is read as a dataset's neighbourhoods.
- **Order:** E3.1–E3.4 can be built with the synthetic tiers before real Visium data are
  imported.

## 6. Open questions

- **Default distance limits:** the flag and refuse distances for adjacent sections are
  user-defined (§0). What should the shipped defaults be, until the first real data suggest
  values?

(Answered on 2026-11-29 and recorded in §0: the joint definition as default; slab thickness;
adjacent sections and their user-defined distance limits; deconvolution as a pipeline step;
gene programmes in the niche features.)

## References

- Schürch CM, Bhate SS, Barlow GL, et al. Coordinated cellular neighborhoods orchestrate
  antitumoral immunity at the colorectal cancer invasive front. *Cell* 182:1341–1359 (2020).
- Winfree S, et al. Integrated cytometry with machine learning applied to high-content imaging
  of human kidney tissue for in situ cell classification and neighborhood analysis. *Lab
  Invest* 103:100104 (2023).
- Kleshchevnikov V, Shmatko A, Dann E, et al. Cell2location maps fine-grained cell types in
  spatial transcriptomics. *Nat Biotechnol* 40:661–671 (2022).
- Cable DM, Murray E, Zou LS, et al. Robust decomposition of cell type mixtures in spatial
  transcriptomics. *Nat Biotechnol* 40:517–526 (2022) (RCTD).
- Wang W, Yao J, et al. ENIGMA: estimating cell-type-specific gene expression by deconvolution
  of bulk tissue with matrix completion (the publication and version to cite are pinned when
  E2.5 starts).
