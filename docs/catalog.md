# The catalogue

The catalogue is the one place where every cohort, donor, specimen, tissue region, dataset,
file, reagent and channel of an atlas is recorded, with checksums and versions (goal G1,
milestone M1). Curators describe an atlas in a **manifest**, import it, check it, and freeze
**releases** that later experiments refer to.

```bash
pip install -e .                                   # or: pip install -e ".[postgres]"
metaatlas init atlas-store                         # a folder; the database is catalog.sqlite
metaatlas check atlas-store manifest/              # validate only, write nothing
metaatlas import atlas-store manifest/             # validate and import (nothing on error)
metaatlas counts atlas-store
metaatlas coverage atlas-store                     # donors × modalities
metaatlas datasets atlas-store "donor.diagnosis == 'AKI' and modality == '3d-cytometry'"
metaatlas cohort atlas-store AKI
metaatlas release freeze atlas-store kidney-atlas atlas-2026.11 --note "first release"
metaatlas verify-files atlas-store                 # re-check every file's SHA-256
```

`STORE` can also be a PostgreSQL URL, e.g. `postgresql+psycopg://user@host/atlas`, for a shared
server (decision D2). The same commands and Python API work on both.

## The manifest

A manifest is a **folder of CSV files** or **one Excel workbook**, with one sheet per kind.
One manifest describes one atlas. The first row of each sheet names the columns. Empty cells
mean "not given". Sheets may be left out, and a manifest may be partial: entities imported
earlier stay in the catalogue, and rows may refer to them.

| Sheet | One row per | Key |
|---|---|---|
| `atlas` | the atlas (exactly one row) | `id` |
| `cohorts` | cohort | `id` |
| `donors` | donor (participant) | `id` |
| `specimens` | specimen (biopsy, block, section…) | `id` |
| `regions` | tissue region of a specimen | `id` |
| `datasets` | acquisition in one modality | `id` |
| `files` | file of a dataset | `dataset` + `path` |
| `reagents` | antibody, stain, lectin or probe | `id` |
| `panels` | gene panel of a targeted spatial transcriptomics assay (Xenium; extension E1) | `id` |
| `channels` | channel of a dataset | `dataset` + `index` |

IDs may contain letters, digits, `.`, `_` and `-`, and start with a letter or digit.

### Columns

**atlas**: `id`, `name`, `description`.

**cohorts**: `id`, `name`, `description`, `donors` (a list: `D0001;D0002`), `query` (a
condition over donor columns, e.g. `cov.egfr < 45`). A cohort's donors are the union of its
`donors` list, the donors whose `cohorts` column names it, and the donors matching its query.

**donors**: `id` (a pseudonymous code), `site`, `sex` (`female`, `male`, `other`, `unknown`),
`age_band` (`40-49`, … , `90+`), `age` (0 to 89 only; older donors are `90+`), `diagnosis`,
`cohorts` (a list), and any covariate as a column starting with `cov.`, e.g. `cov.egfr`.

**specimens**: `id`, `donor`, `type` (`biopsy`, `nephrectomy`, `resection`, `autopsy`,
`block`, `section`, `other`), `preservation` (`fresh-frozen`, `ffpe`, `fixed`, `oct`,
`other`), `notes`.

**regions**: `id`, `specimen`, `uberon` (an UBERON term, e.g. `UBERON:0001225` for the cortex
of kidney), `defined_by` (`whole-specimen`, `annotation`, `segmentation`, `other`).

**datasets**: `id`, `specimen`, `region` (must belong to the same specimen), `modality`
(`3d-cytometry`, `multiplex-if`, `codex`, `imaging-mass-cytometry`, `histology`, `visium`,
`xenium`, `merfish`, `snrnaseq`, `scrnaseq`, `lmd-proteomics`, `other`), `assay` (an OBI or
EFO term), `imaging_method` (an FBbi term), `instrument`, `voxel_z_um`, `voxel_y_um`,
`voxel_x_um`, `qc` (`pending`, `passed`, `failed`), `panel` (a gene panel's id, for Xenium),
`source_release` (the atlas data release it came from, e.g. `v21`), `adjacent`,
`adjacent_distance_um` and `adjacent_transform` (an adjacent section of the same specimen,
the distance between them, and an optional affine JSON file; see
[integration.md](integration.md#adjacent-sections-e311)), and batch keys as columns starting with
`batch.`, e.g. `batch.site`, `batch.run`.

**files**: `dataset`, `path` (relative to the manifest folder, or absolute; a file or a
folder such as an IBIF workspace or a SpatialData store), `role` (`raw`, `labels`, `table`,
`workspace`, `omics`, `other`), `format` (which reader opens it: `ibif-workspace`,
`ibif-table`, `vtea-table`, `anndata`, `spatialdata`, `xenium`, `visium`, `10x-matrix`, `h5seurat`,
`table`, `image`, `other`; see [objects.md](objects.md)), `sha256` (optional: if given, the file must match it). The
catalogue measures every file's size and SHA-256 at import. A folder's checksum covers every
file in it (path and content), so adding, removing or changing any file changes it.

**reagents** (decision D3): `id`, `type` (`antibody`, `stain`, `lectin`, `probe`, `other`),
`name`, `rrid` (required for antibodies, e.g. `RRID:AB_2314167`), `chebi` (dyes, e.g.
`CHEBI:51231` for DAPI), `uniprot`, `pr`, `clone`, `host`, `isotype`, `vendor`,
`catalog_number`, `lot`, `conjugate`, `conjugate_fpbase`, `conjugate_chebi`.

**panels** (E1): `id`, `name`, `family` (`xenium-v1`, `xenium-prime-5k`, `xenium-custom`,
`other`), `version`, `vendor`, `genes_file` (10x's `gene_panel.json`, a CSV / TSV with a `gene`
column, or one symbol per line), `addons_file`. The import stores the genes with their HGNC ids
and the file's checksum. See [xenium.md](xenium.md).

**channels**: `dataset`, `index` (from 0), `name` (as in the file), `reagent`, `target_hgnc`
(an HGNC ID such as `HGNC:1693`, not the symbol `CD68`), `target_uniprot`, `fluorophore`,
`dilution`, `marker` (the canonical marker name; defaults to the approved HGNC symbol of the
target). Two antibody clones against the same gene are two reagents with the same target,
so their results can be told apart.

## What is checked

`metaatlas check` and `import` report every problem at once, each with its sheet, spreadsheet
row (the header is row 1) and column. `--issues issues.csv` writes them to a file. Nothing is
imported while there is any error; warnings do not stop an import.

| Check | Error code |
|---|---|
| Unknown sheet or column; wrong value or type; value outside the allowed list | `unknown_sheet`, `unknown_column`, pydantic codes such as `literal_error`, `greater_than` |
| An ID defined twice | `duplicate_id` |
| A reference to something that does not exist (donor, specimen, cohort, region, reagent, panel) | `unknown_reference` |
| A dataset's region, or its adjacent section, belonging to another specimen | `inconsistent_reference` |
| A cohort query that does not parse or uses unknown donor columns | `invalid_query` |
| A malformed ontology or reagent identifier | `invalid_term` |
| A well-formed term that is not in the snapshot, or is obsolete (with its replacement, if any); an RRID not in the resolved-RRID cache | `unknown_term` |
| A term checked by format only (no snapshot loaded); an RRID with no cache | `unverified_term` (warning) |
| A missing file; a file that does not match the manifest's checksum | `file_not_found`, `checksum_mismatch` |
| A panel's gene file that is empty or unreadable; a gene listed twice | `invalid_panel`, `duplicate_gene` |
| A panel gene that is not an approved HGNC symbol | `unknown_gene_symbol` (warning) |
| Anything that looks like a direct identifier: name, date-of-birth, MRN, address, phone or e-mail columns; e-mail addresses, phone numbers or SSNs in values; exact dates in donor or specimen records; ages over 89 | `possible_identifier` |

The identifier check is a safety net (requirement VV-SEC-01). It does not replace
de-identification before import.

### Ontology snapshots

CL, UBERON and HGNC are bundled as pinned snapshots (`metaatlas ontology` lists their
versions; `scripts/build_ontology_snapshots.py` rebuilds them). A release records the
snapshots it was validated against. ChEBI, FBbi, OBI, EFO, PR, UniProt and FPbase IDs are
checked by format, and reported as unverified, unless a snapshot is loaded with
`Ontologies.load(kind, path)`.

Antibody RRIDs cannot be resolved offline. Put the RRIDs a curator has resolved in
`rrid_cache.tsv` (columns `rrid`, `name`) in the store folder; RRIDs are then checked against
it. Without the file, RRIDs are format-checked and reported as unverified.

## Queries

`query`, `datasets` and query-defined cohorts use one small filter language:

```
diagnosis == 'CKD' and cov.egfr < 45
modality in ['3d-cytometry', 'codex'] and not qc == 'failed'
donor.sex == 'female' or donor.age_band in ['60-69', '70-79']
voxel_z_um >= 0.5 and batch.site != 'SITE-B'
```

Comparisons (`==`, `!=`, `<`, `<=`, `>`, `>=`, `in`, `not in`), `and`, `or`, `not`,
parentheses, strings, numbers, `True` / `False` / `None` and lists. Nothing else is allowed (no
function calls or arithmetic), so a saved query can never run code. A comparison with a
missing value is false, as in SQL.

`metaatlas datasets` joins each dataset with its specimen (`specimen.*`), region (`region.*`)
and donor (`donor.*`) and adds `cohorts`, so one query can combine every level. `--cohort`
keeps datasets of donors in the given cohorts.

## Versions and releases

Every entity is stored as a version. Importing the same manifest again changes nothing; a
changed row adds a new version, and the old one is kept (`Catalog.history`). A file that
moves counts as changed, because its location is part of its record.

**Records a manifest no longer lists.** A manifest may be partial, so records missing from it
are kept. The import lists them for the sheets the manifest has ("N record(s) … not in this
manifest"). `metaatlas import STORE MANIFEST --retire-missing` retires them instead. Each gets a
final version marked retired, leaves the current catalogue, and is absent from the next release.
This is how a new data release drops a run (E1.11). Earlier releases keep it, and its history
shows the retirement.

Retiring is refused, and nothing is written, if a record that stays still refers to one being
retired (`retired_still_referenced`), such as a panel that datasets still name. A retired
record that appears again in a later manifest continues its version numbers.

`metaatlas release freeze STORE ATLAS TAG` freezes the current catalogue of an atlas. A
release can never change: the database refuses any write to it or to the record versions it
lists (by triggers on SQLite and PostgreSQL, and in the code). `release verify` recomputes its
hash; `release diff A B` lists what was added, removed or changed. `release diff A B --datasets`
gives one row per dataset that was added, removed or changed, with what changed:
- the dataset's fields, such as `source_release`;
- its files, by checksum;
- for Xenium bundles, the software version, the cell count and the clustering.

The Xenium details come from a summary of each bundle taken at import (`xenium` in the file
record). So releases can be compared after the old bundles are gone. Xenium file records
imported before this change get one new version, with the summary, at their next import. Queries take `--release TAG`
to read a release instead of the current catalogue.

## Python

```python
from metaatlas.catalog import Catalog

with Catalog.open("atlas-store") as cat:
    report = cat.import_manifest("manifest/")
    print(report.summary())
    for issue in report.issues:
        print(issue)
    donors = cat.table("donor")                       # covariates as cov.* columns
    aki = cat.datasets("qc == 'passed'", cohorts=["AKI"])
    cat.freeze("kidney-atlas", "atlas-2026.11")
    old = cat.table("donor", release="atlas-2026.11")
```
