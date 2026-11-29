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

**Status:** a plan, requested on 2026-11-29. It is proposed as extension **E3**, after E2
(Visium import and deconvolution) and E1.3 / E1.6 (expression store, pseudobulk). It
extends M6.

## 1. What a user does (journey J11)

1. **Define the niche types.** In Integration → **Neighbourhoods**:
   - choose the Visium datasets, the deconvolution method (or several, compared), and the
     hierarchy depth;
   - cluster the spots' compositions into niche types;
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
| 3D cytometry | virtual spots: 55 µm cylinders through a **slab of set thickness** (default 10 µm, the Visium section), or the whole stack (stated) | the cells inside, by type |
| IBIF napari levels | imported windows / regions with their composition and type | IBIF napari's export of a level's table |

- **Size, lattice and slab:** these are settings, recorded with each result. The defaults match
  Visium, so that compositions are comparable.
- **Window size:** a window's composition depends on its size, so neighbourhoods of different
  sizes are never compared directly. IBIF napari levels with another radius are recomputed at
  the spot size when their objects are available. When they are not, they are kept apart.
- **Edges:** windows that reach past the tissue or the image are dropped, or kept with their
  covered fraction recorded.

### 2B. The niche definition

- **Features:** the composition vector at a chosen hierarchy depth. This is the one currency
  all modalities share; marker genes and protein panels differ between them. Optionally, for
  Visium, a few expression programmes too.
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
- **Joint definition (an option):** cluster spots and virtual spots together, with the
  modality as a batch, when Visium alone does not show a niche.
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
| E3.2 | Visium spots as neighbourhoods: composition from imported deconvolution (E2.5), per method; spot transcriptomes from the expression store |
| E3.3 | Niche definition: features and transform; clustering with stability-based choice of k; naming; versioned niche records in the catalogue; optional joint definition |
| E3.4 | Niche transfer to imaging and Xenium windows (nearest centroid with confidence, unassigned windows), and mapping of imported IBIF napari neighbourhood types to atlas niches (a mapping table, as for labels) |
| E3.5 | Optional deconvolution-bias correction from M6 concordance, reported with and without |
| E3.6 | Niche abundance in the donor × modality table; niche concordance between modality pairs |
| E3.7 | Niche outcome in experiments (composition models over niche counts per donor); niche pseudobulk (Visium) and niche protein profiles (imaging) as feature outcomes |
| E3.8 | GUI, in Integration → Neighbourhoods:<ul><li>niche composition heatmap and marker genes;</li><li>niche maps on the Visium H&E and on imaging / Xenium cells;</li><li>niche proportions per donor, with drill-down to spots and windows;</li><li>concordance views.</li></ul>Each view is a plot specification with an endpoint and a contract case |
| E3.9 | Synthetic truth: planted niches (§4) |
| E3.10 | V&V VV-NBH-* (§4); user guide section; web-readiness note |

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

- **Which modality defines the niches?** Visium is the proposed default, as asked. Should a
  joint definition (Visium with imaging and Xenium) be the default when Visium misses a niche
  that the cell-resolved data show (e.g. a rare immune aggregate smaller than a spot)?
- **Thick imaging volumes:** for 3D cytometry, is a 10 µm slab the right match to a Visium
  section, or should several slabs per volume be windows of their own?
- **Same or adjacent sections:** are any Visium sections adjacent to imaged or Xenium sections
  of the same specimen? If so, registration (H&E to DAPI) would allow spot-by-spot comparison,
  not only per donor and region. That would be a later task.
- **Expression programmes in the niche features:** should Visium niches use gene programmes
  (beyond composition), with the transfer to imaging relying on composition alone?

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
