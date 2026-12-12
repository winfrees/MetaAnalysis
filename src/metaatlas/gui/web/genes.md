# Web readiness: genes

Genes across datasets (E2.2): a dot plot and a heat map of marker genes, one gene per type and
cohort with one point per donor and its pseudobulk test, and a gene or deconvolved proportion per
annotated region and donor (the region summary).

**View-model:** `metaatlas.gui.viewmodels.GenesVM` (no Qt).

## Endpoints

| Method | Path | What |
|---|---|---|
| GET | `/genes` | Gene search: approved HGNC symbols, genes measured in the store first. |
| POST | `/dotplot` | Per gene × type over a selection: the fraction of cells detecting the gene and its mean log1p CP10k, scaled per gene. |
| POST | `/heatmap` | Genes × types (scaled means), or genes × donors within one type (pseudobulk log2 CPM). |
| POST | `/violin` | A gene per type × cohort: cell quartiles, one mean per donor, a sample of cells, and the pseudobulk test (voom) of a contrast. |
| POST | `/region-summary` | A gene (log1p CP10k, pooled over each donor's spots or cells in a region) or a deconvolved type's mean proportion (`result`, `type`) per annotated region (UBERON) and donor; datasets without it are named in the notes. |

The selection body is the same for all: `release`, `cohorts`, `modality`, `where`, `datasets`,
`types`, and optionally `integration` {name, run} with `depth` for atlas types.

## Plot specifications

- `plotspec.dotplot`: circles at gene × type, `size` = fraction detected (domain 0–1), colour =
  scaled mean.
- `plotspec.heatmap`: rects at gene × type (or donor), colour = value.
- `plotspec.violin`: layers of rules (min–max), ticks (quartiles, median) and points (donor
  means). A web client may draw true violins from the same data; the donor points stay.
- `plotspec.region_summary`: one point per donor at each region (its UBERON label), coloured by
  cohort; select `donor`.

## Desktop-only

none
