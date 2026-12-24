# Cell typing

Many datasets arrive with measurements and no cell types: VTEA objects from CODEX and 3D images, and often Xenium and single-cell data. The `cell-typing` pipeline adapter types them inside MetaAnalysis. It reads each dataset's ingested object table, so the segmentation can come from anywhere.

The methods are run by [celltype-runner](https://github.com/winfrees/celltype-runner), a separate program that keeps each R or Python method in its own environment.

| Method | Data | Needs |
|---|---|---|
| `celesta`, `tacit` | Protein images | A marker table |
| `trees` | Protein images | A table of labelled cells, to learn from |
| `singler`, `rctd`, `rctd_py` | Single-cell and single-nucleus RNA, Xenium | A registered reference |

Visium spots are mixtures of cells. Use [deconvolution](deconvolution.md) for them.

```bash
pip install "git+https://github.com/winfrees/celltype-runner"
celltype-runner install celesta                 # needs conda, mamba or micromamba

metaatlas objects ingest store
metaatlas pipeline register store celesta-codex.yaml
metaatlas pipeline run store celesta-codex
```

## A pipeline

```yaml
metaatlas_pipeline_version: 1
name: celesta-codex
version: 1
adapter: cell-typing
requires: {modality: [codex], qc: [passed]}
steps:
  - method: celesta
    markers: kidney-markers.csv          # or  reference: atlas-snrna@1,  or  labelled: known-cells.csv
    settings: {high_anchor: 0.8}         # celltype-runner list shows each method's settings
```

| Key | Meaning |
|---|---|
| `markers` | A `.csv` file: `type`, `parent`, then one column per marker with 1, 0 or nothing. Its content becomes part of the pipeline, so a changed table needs a new version. See [the format](https://github.com/winfrees/celltype-runner/blob/main/docs/contract.md) |
| `reference` | `name@version`, built with `metaatlas reference build`. A dataset that is in the reference is refused |
| `labelled` | A `.csv` file beside the pipeline's file: `cell`, `type`, `sample`, then one column per marker. See below |
| `objects`, `stat` | Whose intensities to use, when cells and nuclei are both measured, and which statistic (default `mean`) |
| `cl` | Cell Ontology terms for the types, such as `{macrophage: "CL:0000235"}` |
| `env` | The method's environment, if not `celltype-<method>` |
| `runner` | How to start celltype-runner, if it is not on the path, such as `[conda, run, -n, tools, celltype-runner]` |
| `timeout` | Seconds (default 14400) |

### Learning from labelled cells

`trees` learns from cells that already have a type, such as those published with a paper. `metaatlas pipeline register` copies the table to the store's `labelled` folder. The pipeline holds only its SHA-256, so a changed table needs a new name and a new pipeline version. When a pipeline is registered another way, copy the table there yourself.

celltype-runner's `examples/kidney_codex_labels.R` makes such a table for kidney CODEX from published data.

Do not type a dataset whose own cells are in the table. MetaAnalysis cannot detect that.

Marker names must match the dataset's channel records. A dataset whose panel lacks one of the table's markers is refused, and the message names the marker. Panels that differ need a table each.

## The result

The ingested table is not changed. Each pipeline version has its own object tables with `cell_type`, `cell_type_cl` and `cell_type_source` (`typing:<pipeline>@<version>`), so several methods can be kept and compared.

- **Experiments:** `source: {pipeline: celesta-codex@1}`.
- **Integration:** `typing: {imaging: celesta-codex@1}`, with mappings whose `source` is `typing:celesta-codex@1`. A dataset the pipeline did not type is left out, with the reason.
- **Unsupervised analyses:** the label source `typing:celesta-codex@1`.

Cells without a type are `unassigned`. In an experiment that is a group of its own, so the other groups' shares are of all cells. In an integration it has no mapping, so it is left out of the totals and listed in `labels.csv`.

What a method reports about each cell is kept in columns named `typing: …`. These numbers are not probabilities and cannot be compared between methods, so `confidence` stays empty.

After a dataset is ingested again, its labels are refused until the pipeline has been run again.

## Before using the types

- **Look at the mean of each marker in each type.** A wrong marker table or a weak stain shows there at once.
- Run two methods and compare them. In [the checks on real data](https://github.com/winfrees/celltype-runner/blob/main/docs/checks.md), `celesta` and `tacit` agreed with experts on 52% to 71% of cells, and made different mistakes.
- Types follow the panel. A type whose markers were not stained cannot be found.

## Limits

- The package versions in a method's environment are recorded with each result, but they are not part of the cache key. After updating an environment, register a new pipeline version.
- CELESTA uses x and y only, also for 3D data. It is not given positions when a table holds several time points or fields.
