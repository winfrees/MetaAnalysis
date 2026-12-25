# Pipelines

Milestone M3 runs a dataset-level analysis (segmentation, secondary objects, measurements,
phenotypes) across many datasets: defined once, checked against each dataset, cached step by
step, run locally or on a SLURM cluster, and recorded so every result can be traced and
re-created.

```bash
pip install -e ".[pipelines]"
pip install --no-deps "ibif-napari @ git+https://github.com/CU-IBIF/Napari_Cellpose"   # IBIF's processing code, not napari
# for vtea-core protocols:
pip install "vtea-core @ git+https://github.com/winfrees/vtea-python#subdirectory=packages/vtea-core"

metaatlas pipeline register store nuclei-cells.yaml
metaatlas pipeline check store nuclei-cells                     # which datasets fit, and why not
metaatlas pipeline run store nuclei-cells --plan-only           # what is cached / would run
metaatlas pipeline try store nuclei-cells D0001-S1-cortex-3d-cytometry
metaatlas pipeline run store nuclei-cells --cohort AKI --executor local --workers 8
metaatlas pipeline run store nuclei-cells --executor slurm --slurm-config cluster.yaml
metaatlas objects sql store "…"                                  # see below for the results' location
```

## A pipeline

```yaml
metaatlas_pipeline_version: 1
name: nuclei-cells
version: 1
description: threshold + watershed nuclei, grown into cells, measured
adapter: ibif-napari
requires:                                 # the input contract
  modality: [3d-cytometry]
  qc: [passed]
  channels: {nuclei: DAPI}                # role: marker (or a list: any of them)
  voxel_size_um: {z: [0.3, 2.0], xy: [0.1, 0.6]}
steps:
  - {step: segment, name: nuclei, method: classic, channel: nuclei,
     settings: {threshold: otsu, min_size: 20, smooth: 1.0}}
  - {step: secondary, name: cells, from: nuclei, kind: expand, distance: 2.0}
  - {step: measure, objects: [nuclei, cells]}
outputs: {objects: nuclei}                # the primary objects of the object table (optional)
```

A registered pipeline version never changes. Registering the same content again does
nothing; a change must be registered as a new `version`. `pipeline diff A B` lists what
differs. The **hash** covers the adapter, the contract and the steps in canonical form (keys
sorted; `2.0` and `2` are the same). The name, version and description are labels, so
relabelling reuses cached results.

## Adapters and steps

### `ibif-napari`

Runs IBIF napari's own processing functions headless (no viewer, no GUI). These are the same
functions the panels call, so results match what IBIF napari gives (VV-PIPE-01).

| Step | Parameters |
|---|---|
| `segment` | `method`: `classic` (threshold + watershed; `settings` are the Threshold + watershed tab's fields: `threshold`, `smooth`, `split`, `diameter`, `min_size`, `clahe`, …), `cellpose` (`settings`: `model`, `diameter`, `flow_threshold`, `cellprob_threshold`, `gpu`, …; `nuclei_channel` for a second channel; anisotropy from the voxel size) or `labels-file` (an existing segmentation: the dataset's file with role `labels`). `channel`: a role from `requires.channels`, a channel name or marker, or an index. `mode`: `3d` (default) or `planes` (2D per plane, stitched) |
| `secondary` | `from` (a segmentation), `kind`: `expand` (`distance` µm), `ring` / `rim` (`width`, `gap` µm), `whole_cells` (`channel`, `kind: membrane / cytoplasm / distance`, `threshold`, `max_distance`, …), `structures` (`channel`, `kind: spots / filaments / regions`, `size`, …), `cytoplasm` (`cells`, `nuclei`) |
| `measure` | `objects` (segmentations; several are joined by label, as *All objects*), `channels` (`all`, or a list), `pieces` (object sets whose pieces are counted) |
| `phenotype` | `tree`: a vtea-core phenotype tree (as saved by Cytometry); needs vtea-core |

Every step needs a unique `name` (except `measure` and `phenotype`, named after themselves).
Distances are in µm; the voxel size comes from the catalogue.

### `vtea-core`

One step, a vtea-core protocol: `{protocol: file.vtea.json}` (the file's content is inlined at
registration, without its informational `created`, `environment` and `source` fields) or the
protocol as a mapping. Options: `table` (the context key of the measurement table, default
`measurements`), `labels` (the segmentation to keep), and `channel` (for a single-channel
protocol). The dataset's voxel size is given to the protocol as its `spacing`, so a protocol
built on one image measures every dataset in its own µm.

### `deconvolution`

Deconvolves Visium spots against a registered single-cell reference: the built-in `nnls`, or
RCTD, cell2location or ENIGMA through shipped wrappers. See
[deconvolution.md](deconvolution.md).

### `cell-typing`

Types the cells of ingested object tables, with a marker table (CELESTA, TACIT) or a reference
(SingleR, RCTD), or labelled cells to learn from (trees). See [cell-typing.md](cell-typing.md).

### `external-command`

Any program, on a file contract:

```yaml
adapter: external-command
steps:
  - command: [python, my_segmenter.py, "{input}", "{output}"]
    timeout: 3600
    output_format: table                  # or ibif-table, vtea-table
    columns: {id: {role: object_id}, x: {role: centroid, axis: x, unit: px}, …}
```

`{input}` holds `image.npy` (axes T, C, Z, Y, X) and `dataset.json` (dataset record, voxel
size, channel records, roles). The program writes `objects.csv` or `objects.parquet` (and
optionally `labels.npz`) into `{output}`. Its standard output and error are kept.

## Images

Pipelines read the dataset's file with role `raw`: TIFF (ImageJ and OME-TIFF axes are read
from the file), `.npy` or `.npz`. Use `--axes CZYX` when a file does not say. ND2, CZI and LIF
open in IBIF napari; for a pipeline, export them as OME-TIFF for now.

## The input contract

A dataset is run only if:
- its modality and QC state are allowed;
- its voxel size is in range;
- every channel role is matched by a channel record's marker.

Every reason a dataset does not fit is listed (`pipeline check`, and `excluded` in the run
record). Nothing is run with a guessed channel.

## Caching, runs and provenance

Every step of every dataset has a **cache key**, the SHA-256 of:
- the step's spec;
- the keys of the steps it reads;
- the dataset's inputs: image and labels checksums, voxel size, channel records and roles;
- the seed;
- the versions of the tools it runs (IBIF napari, scikit-image, SciPy, NumPy, Cellpose, vtea-core).

A step whose key is in the cache is not run again. So after a change, exactly the affected
steps re-run (VV-EXEC-01). Each step is written in a temporary folder and moved into place
when complete, so a killed run resumes cleanly (VV-EXEC-02). Output files are deterministic:
the same inputs give byte-identical outputs (VV-EXEC-04).

```
store/cache/<key[:2]>/<key>/          labels.npz and / or table.parquet, record.json
store/runs/<run id>/                  plan.csv, tasks/*.json, results/*.json, run.json
store/pipelines/<name>@<version>/objects/<dataset>/   the object tables (docs/objects.md)
```

**What a step's provenance record (`record.json`) holds:**
- the pipeline spec and its hash, and the step;
- the dataset record, channel records and roles;
- the input files with their checksums, and the keys of the steps it read;
- the tool versions, the environment, host, seed, start and finish times;
- captured output, and the checksum of every output file.

**Commands that use it:**
- `pipeline reproduce STORE KEY` re-runs a step from its record alone and compares the outputs (VV-EXEC-05).
- `cache verify` re-checks every entry against its record.
- `cache gc` removes entries no run refers to.

Query a pipeline's results together with the catalogue:

```python
from metaatlas.catalog import Catalog
from metaatlas.engine import Engine

with Catalog.open("store") as cat:
    eng = Engine(cat)
    con = eng.objects("nuclei-cells@1").connect(cat)
    con.sql('SELECT d."donor.diagnosis", count(*) FROM objects o JOIN datasets d ON o.dataset_id = d.id GROUP BY ALL').df()
```

## Executors

| Executor | Where | Use |
|---|---|---|
| `serial` | this process, one dataset after another | small runs, `pipeline try`, debugging |
| `local` | a pool of worker processes on this machine (`--workers N`) | a workstation |
| `slurm` | a SLURM array job, one task per dataset | a cluster |

All three run the same worker code on the same task files, and give identical results
(VV-EXEC-03).

**SLURM.** Submit from a host with `sbatch` (usually the login node) whose store folder is on a
file system the compute nodes share. The task files, results and cache are all in the store, so
the nodes need no database access. `--slurm-config cluster.yaml`:

```yaml
partition: gpu
time: "08:00:00"
mem: 32G
cpus: 8
gpus: 1                  # for Cellpose steps
max_parallel: 40         # at most 40 array tasks at once
account: my-lab
extra: ["--qos=normal"]
setup: ["module load cuda/12", "source ~/envs/metaatlas/bin/activate"]
python: /home/me/envs/metaatlas/bin/python
poll_seconds: 30
```

Not yet built:
- **The IBIF facility GPU server:** it is not yet an executor; Cellpose steps can use a SLURM GPU partition meanwhile.
- **Submitting from a laptop over SSH:** this would use IBIF napari's cluster profiles, and is planned with M4's scheduler.
