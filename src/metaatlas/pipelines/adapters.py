"""Pipeline adapters (tasks M3.2–M3.4): run one pipeline step on one dataset.

Each step reads its inputs (the image, earlier steps' outputs) and writes its outputs to its
own folder: `labels.npz` (one labels array per time point / position, keyed `t<T>_p<P>`)
and/or `table.parquet`. The engine (`metaatlas.engine`) caches each step's folder under a key
computed from the step, its inputs and the tool versions, so a step that did not change is
never run again.

- `ibif-napari` runs IBIF napari's own processing functions headless (no viewer): `segment`
  (threshold + watershed, Cellpose, or an existing labels file), `secondary` (expand, ring,
  rim, whole cells from seeds, cytoplasm, structures), `measure` (IBIF's measure_block and
  combine) and `phenotype` (a vtea-core phenotype tree). It needs IBIF napari's processing code
  (`pip install --no-deps ibif-napari`, plus scikit-image), not napari itself.
- `vtea-core` runs a whole `.vtea.json` protocol as one step, with the dataset's voxel size.
- `external-command` runs any program on a file contract (see `ExternalCommand`).
- `deconvolution` deconvolves Visium spots against a registered reference (E2.5; see
  `metaatlas.pipelines.deconvolve`).
- `cell-typing` types the cells of ingested object tables with a marker table or a reference
  (see `metaatlas.pipelines.typing`).
"""
from __future__ import annotations

import json
import os
import subprocess
import sys
from dataclasses import dataclass, field
from importlib import metadata
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd

from ..io.images import read_image


class StepError(RuntimeError):
    pass


def _version(pkg):
    try:
        return metadata.version(pkg)
    except metadata.PackageNotFoundError:
        return None


@dataclass
class StepContext:
    """What a step runs with."""

    dataset: dict
    channels: list[dict]            # the dataset's channel records
    roles: dict[str, int]           # channel role -> channel index (from the input contract)
    image_path: Path | None
    image_axes: str | None
    inputs: dict[str, Path]         # earlier step name -> its output folder
    out: Path                       # this step's output folder (empty, written by the step)
    files: list[dict] = field(default_factory=list)
    store: Path | None = None       # the store folder (references, E2.5)
    _image: Any = None

    @property
    def spacing(self):
        d = self.dataset
        z, y, x = d.get("voxel_z_um"), d.get("voxel_y_um"), d.get("voxel_x_um")
        return (float(z or 1.0), float(y or 1.0), float(x or 1.0))

    def image(self):
        """The image with axes T, C, Z, Y, X."""
        if self._image is None:
            if self.image_path is None:
                raise StepError(f"{self.dataset['id']}: no image file (role raw)")
            self._image, _ = read_image(self.image_path, self.image_axes)
        return self._image

    def channel(self, ref):
        """A channel index: a role from the contract, a channel record name or marker, or an index."""
        if isinstance(ref, int):
            return ref
        if ref in self.roles:
            return self.roles[ref]
        for c in self.channels:
            if ref in (c["name"], c.get("marker")):
                return int(c["index"])
        raise StepError(f"{self.dataset['id']}: no channel {ref!r} (roles: {', '.join(self.roles) or 'none'})")

    def channel_name(self, index):
        for c in self.channels:
            if int(c["index"]) == index:
                return c["name"]
        return f"ch{index}"


# ---- output files ---------------------------------------------------------------------


def write_labels(folder: Path, blocks: dict[tuple[int, int], np.ndarray]):
    """labels.npz, byte-identical for identical labels: numpy's savez stamps each entry with
    the current time, so the zip is written here with a fixed timestamp (np.load reads it)."""
    import io
    import zipfile
    with zipfile.ZipFile(folder / "labels.npz", "w", compression=zipfile.ZIP_DEFLATED) as zf:
        for (t, p), v in sorted(blocks.items()):
            buf = io.BytesIO()
            np.lib.format.write_array(buf, np.ascontiguousarray(v), allow_pickle=False)
            info = zipfile.ZipInfo(f"t{t}_p{p}.npy", date_time=(1980, 1, 1, 0, 0, 0))
            info.compress_type = zipfile.ZIP_DEFLATED
            zf.writestr(info, buf.getvalue())


def read_labels(folder: Path) -> dict[tuple[int, int], np.ndarray]:
    path = folder / "labels.npz"
    if not path.exists():
        raise StepError(f"{folder.name} has no labels")
    with np.load(path, allow_pickle=False) as z:
        out = {}
        for k in z.files:
            t, p = k[1:].split("_p")
            out[(int(t), int(p))] = z[k]
        return out


def write_table(folder: Path, table: pd.DataFrame):
    table.to_parquet(folder / "table.parquet", index=False)


def read_table(folder: Path) -> pd.DataFrame:
    return pd.read_parquet(folder / "table.parquet")


def _blocks(image):
    """(t, p) -> nothing: the time points of an image (positions are not an axis yet)."""
    return [(t, 0) for t in range(image.shape[0])]


def _plane(arr):
    """A (Z, Y, X) block with Z = 1 becomes (Y, X): 2D data is measured as 2D."""
    return arr[0] if arr.shape[0] == 1 else arr


def _spacing_for(block, spacing):
    return spacing if block.ndim == 3 else spacing[1:]


# ---- IBIF napari ----------------------------------------------------------------------


def _ibif(module):
    try:
        import importlib
        return importlib.import_module(f"ibif_napari.{module}")
    except ImportError as e:
        raise StepError("the ibif-napari adapter needs IBIF napari's processing code: "
                        'pip install --no-deps "ibif-napari @ git+https://github.com/CU-IBIF/Napari_Cellpose" '
                        "scikit-image") from e


class IbifNapari:
    name = "ibif-napari"
    STEPS = ("segment", "secondary", "measure", "phenotype")

    def versions(self):
        return {"ibif-napari": _version("ibif-napari"), "scikit-image": _version("scikit-image"),
                "scipy": _version("scipy"), "numpy": _version("numpy"), "cellpose": _version("cellpose"),
                "vtea-core": _version("vtea-core")}

    def steps(self, spec):
        """(step name, index) in order; every step needs a unique name."""
        names = []
        for i, s in enumerate(spec.steps):
            kind = s.get("step")
            if kind not in self.STEPS:
                raise StepError(f"step {i + 1}: unknown step {kind!r} (steps: {', '.join(self.STEPS)})")
            name = s.get("name") or (kind if kind in ("measure", "phenotype") else None)
            if not name:
                raise StepError(f"step {i + 1} ({kind}) needs a name, e.g. name: nuclei")
            if name in names:
                raise StepError(f"two steps are named {name!r}")
            names.append(name)
        return names

    def depends(self, spec, index):
        """Names of the earlier steps this step reads."""
        s = spec.steps[index]
        kind = s["step"]
        if kind == "segment":
            return []
        if kind == "secondary":
            return [n for n in (s.get("from"), s.get("cells"), s.get("nuclei")) if n]
        if kind == "measure":
            return list(s.get("objects") or [])
        if kind == "phenotype":
            return [s.get("table", "measure")]
        return []

    def run(self, spec, index, ctx: StepContext):
        s = dict(spec.steps[index])
        kind = s.pop("step")
        s.pop("name", None)
        getattr(self, f"_{kind}")(s, ctx)

    def _segment(self, s, ctx):
        method = s.get("method", "classic")
        image = ctx.image()
        blocks = {}
        if method == "labels-file":
            want = s.get("file")
            files = [f for f in ctx.files if f.get("role") == "labels" and (not want or f["path"] == want)]
            if not files:
                raise StepError(f"{ctx.dataset['id']}: no labels file (role labels) for method labels-file")
            from ..catalog.manifest import uri_to_path
            labels, _ = read_image(uri_to_path(files[0]["uri"]), s.get("axes"))
            for t, p in _blocks(image):
                blocks[(t, p)] = _plane(labels[min(t, labels.shape[0] - 1), 0])
            write_labels(ctx.out, blocks)
            return
        c = ctx.channel(s.get("channel", "nuclei"))
        settings = dict(s.get("settings") or {})
        for t, p in _blocks(image):
            block = _plane(image[t, c])
            sp = _spacing_for(block, ctx.spacing)
            if method == "classic":
                mod = _ibif("_classic")
                if s.get("mode", "3d") == "planes" and block.ndim == 3:
                    labels, _ = mod.segment_planes(block, sp, **settings)
                else:
                    labels, _ = mod.segment(block, sp, **settings)
            elif method == "cellpose":
                mod = _ibif("_cellpose")
                nuc = s.get("nuclei_channel")
                nuclei = _plane(image[t, ctx.channel(nuc)]) if nuc else None
                kw = dict(settings)
                if block.ndim == 3:
                    kw.setdefault("anisotropy", sp[0] / sp[-1])
                    kw.setdefault("do_3D", s.get("mode", "3d") == "3d")
                labels = mod.segment(block, nuclei, **kw)
            else:
                raise StepError(f"unknown segmentation method {method!r} (classic, cellpose, labels-file)")
            blocks[(t, p)] = np.asarray(labels)
        write_labels(ctx.out, blocks)

    def _secondary(self, s, ctx):
        mod = _ibif("_secondary")
        kind = s.get("kind")
        blocks = {}
        if kind == "cytoplasm":
            cells, nuclei = read_labels(ctx.inputs[s["cells"]]), read_labels(ctx.inputs[s["nuclei"]])
            for k in cells:
                blocks[k] = mod.cytoplasm(cells[k], nuclei[k])
            write_labels(ctx.out, blocks)
            return
        seeds = read_labels(ctx.inputs[s["from"]])
        for (t, p), lab in seeds.items():
            sp = _spacing_for(lab, ctx.spacing)
            if kind == "expand":
                out = mod.expand(lab, float(s["distance"]), sp)
            elif kind in ("ring", "rim"):
                out = mod.ring(lab, float(s["width"]), float(s.get("gap", 0.0)), sp, inside=kind == "rim")
            elif kind in ("whole_cells", "structures"):
                img = _plane(ctx.image()[t, ctx.channel(s["channel"])])
                opts = {k: v for k, v in s.items() if k not in ("from", "kind", "channel")}
                fn = mod.seeded_cells if kind == "whole_cells" else mod.structures
                out = fn(lab, img, sp, **opts)
                out = out[0] if isinstance(out, tuple) else out
            else:
                raise StepError(f"unknown secondary kind {kind!r} (expand, ring, rim, whole_cells, cytoplasm, structures)")
            blocks[(t, p)] = np.asarray(out)
        write_labels(ctx.out, blocks)

    def _measure(self, s, ctx):
        meas = _ibif("_measure")
        image = ctx.image()
        want = s.get("channels", "all")
        idx = list(range(image.shape[1])) if want == "all" else [ctx.channel(c) for c in want]
        tables = {}
        for name in s.get("objects") or []:
            parts = []
            for (t, _p), lab in sorted(read_labels(ctx.inputs[name]).items()):
                chans = {ctx.channel_name(c): _plane(image[t, c]) for c in idx}
                tab = meas.measure_block(lab, chans, spacing=_spacing_for(lab, ctx.spacing), units="µm",
                                         pieces=name in (s.get("pieces") or []))
                if image.shape[0] > 1:
                    tab.insert(0, "T", t)
                parts.append(tab)
            tables[name] = pd.concat(parts, ignore_index=True) if parts else pd.DataFrame()
        if not tables:
            raise StepError("measure needs objects: [name, …]")
        table = next(iter(tables.values())) if len(tables) == 1 else meas.combine(tables)
        write_table(ctx.out, table)
        (ctx.out / "objects.json").write_text(json.dumps(list(tables)), encoding="utf-8", newline="\n")

    def _phenotype(self, s, ctx):
        try:
            from vtea_core.classes import PhenotypeTree
        except ImportError as e:
            raise StepError("the phenotype step needs vtea-core") from e
        src = ctx.inputs[s.get("table", "measure")]
        table = read_table(src)
        assignment = PhenotypeTree.from_dict(s["tree"]).assign(table)
        for col in assignment.columns:
            table[col] = assignment[col].to_numpy()
        write_table(ctx.out, table)
        if (src / "objects.json").exists():
            (ctx.out / "objects.json").write_text((src / "objects.json").read_text(encoding="utf-8"),
                                                  encoding="utf-8", newline="\n")

    def objects(self, spec, folders: dict[str, Path], dataset, channels):
        """The last table of the pipeline, as the atlas object table."""
        from ..io import ibif as ibif_io
        from ..io.normalize import normalize
        names = self.steps(spec)
        tables = [n for n, s in zip(names, spec.steps, strict=True) if s["step"] in ("measure", "phenotype")]
        if not tables:
            return None
        folder = folders[tables[-1]]
        frame = read_table(folder)
        layers = json.loads((folder / "objects.json").read_text(encoding="utf-8")) if (folder / "objects.json").exists() else []
        primary = spec.outputs.get("objects") or (layers[0] if layers else None)
        cols, prim, ndim = ibif_io.describe(frame, primary if len(layers) > 1 else None)
        if len(layers) == 1:
            prim = layers[0]
            for c in cols.values():
                if not c.objects and c.role != "object_id":
                    c.objects = prim
        from ..io import RawTable
        raw = RawTable(frame, cols, prim, ndim, source=f"pipeline {spec.ref}")
        return normalize(raw, dataset, channels, adapter=f"pipeline:{self.name}")


# ---- vtea-core ------------------------------------------------------------------------


class VteaCore:
    name = "vtea-core"

    def versions(self):
        return {"vtea-core": _version("vtea-core"), "numpy": _version("numpy"),
                "scikit-image": _version("scikit-image"), "scikit-learn": _version("scikit-learn")}

    def steps(self, spec):
        if len(spec.steps) != 1 or "protocol" not in spec.steps[0]:
            raise StepError("a vtea-core pipeline has one step: {protocol: <the .vtea.json content or file>}")
        return [spec.steps[0].get("name", "protocol")]

    def depends(self, spec, index):
        return []

    def run(self, spec, index, ctx: StepContext):
        try:
            from vtea_core.data.spacing import Spacing
            from vtea_core.workflow.io import protocol_from_dict
        except ImportError as e:
            raise StepError("the vtea-core adapter needs vtea-core") from e
        step = spec.steps[index]
        protocol = protocol_from_dict(step["protocol"])
        image = ctx.image()
        key = step.get("table", "measurements")
        labels_key = step.get("labels")
        tables, blocks = [], {}
        for t, p in _blocks(image):
            vol = image[t]                       # (C, Z, Y, X)
            if vol.shape[1] == 1:
                vol = vol[:, 0]                  # 2D
            spatial = vol.shape[1:]
            axis = protocol.channel_axis
            if axis is None:
                c = ctx.channel(step.get("channel", 0))
                data = vol[c]
            else:
                data = np.moveaxis(vol, 0, axis)
            sp = ctx.spacing if len(spatial) == 3 else ctx.spacing[1:]
            context = {"volume": data, "intensity": data, "channel_axis": axis,
                       "spacing": Spacing(tuple(sp), unit="µm")}
            out = protocol.analysis.run(protocol.processing.run(context, channel_axis=axis), channel_axis=axis)
            if key not in out:
                raise StepError(f"the protocol produced no {key!r} table (keys: {', '.join(k for k in out if isinstance(out[k], pd.DataFrame))})")
            tab = out[key].copy()
            if image.shape[0] > 1:
                tab.insert(0, "T", t)
            tables.append(tab)
            seg = [s.name for s in protocol.processing.steps if s.category == "segmentation"]
            lk = labels_key or (seg[-1] if seg else None)
            if lk and lk in out and isinstance(out[lk], np.ndarray):
                blocks[(t, p)] = out[lk]
        write_table(ctx.out, pd.concat(tables, ignore_index=True))
        if blocks:
            write_labels(ctx.out, blocks)

    def objects(self, spec, folders, dataset, channels):
        from ..io import vtea as vtea_io
        from ..io.normalize import normalize
        frame = read_table(next(iter(folders.values())))
        dictionary = None
        try:
            from vtea_core.export.table import data_dictionary
            dictionary = data_dictionary(frame.drop(columns=[c for c in ("T",) if c in frame.columns]))
        except ImportError:
            pass
        raw = vtea_io.describe(frame, dictionary, spec.outputs)
        raw.source = f"pipeline {spec.ref}"
        return normalize(raw, dataset, channels, adapter=f"pipeline:{self.name}")


# ---- external command -----------------------------------------------------------------


class ExternalCommand:
    """Any program, on a file contract. Step:

        {command: [python, segment.py, "{input}", "{output}"], timeout: 3600,
         output_format: ibif-table | vtea-table | table, columns: {…}}

    `{input}` is a folder with `image.npy` (axes T, C, Z, Y, X) and `dataset.json` (the dataset
    record, voxel size, channel records and roles); `{output}` is an empty folder in which the
    program writes `objects.csv` (or `objects.parquet`) and, optionally, `labels.npz`. The
    output is read with the reader `output_format` names. Standard output and error are kept.
    """

    name = "external-command"

    def versions(self):
        return {"python": sys.version.split()[0]}

    def steps(self, spec):
        if len(spec.steps) != 1 or "command" not in spec.steps[0]:
            raise StepError("an external-command pipeline has one step: {command: [...]}")
        return [spec.steps[0].get("name", "command")]

    def depends(self, spec, index):
        return []

    def run(self, spec, index, ctx: StepContext):
        step = spec.steps[index]
        work = ctx.out / "input"
        work.mkdir()
        np.save(work / "image.npy", ctx.image())
        (work / "dataset.json").write_text(json.dumps({"dataset": ctx.dataset, "channels": ctx.channels,
                                                       "roles": ctx.roles, "voxel_um": ctx.spacing},
                                                      default=str, indent=1), encoding="utf-8", newline="\n")
        outdir = ctx.out / "output"
        outdir.mkdir()
        cmd = [str(a).replace("{input}", str(work)).replace("{output}", str(outdir)) for a in step["command"]]
        proc = subprocess.run(cmd, capture_output=True, text=True, timeout=step.get("timeout", 3600),
                              env={**os.environ, "METAATLAS_DATASET": ctx.dataset["id"]})
        (ctx.out / "stdout.txt").write_text(proc.stdout, encoding="utf-8")
        (ctx.out / "stderr.txt").write_text(proc.stderr, encoding="utf-8")
        if proc.returncode != 0:
            raise StepError(f"command exited with status {proc.returncode}: {proc.stderr.strip()[-500:]}")
        for name in ("objects.parquet", "objects.csv"):
            if (outdir / name).exists():
                table = pd.read_parquet(outdir / name) if name.endswith(".parquet") else pd.read_csv(outdir / name)
                write_table(ctx.out, table)
                break
        else:
            raise StepError("the command wrote no objects.csv or objects.parquet")
        if (outdir / "labels.npz").exists():
            os.replace(outdir / "labels.npz", ctx.out / "labels.npz")
        import shutil
        shutil.rmtree(work)

    def objects(self, spec, folders, dataset, channels):
        from ..io import adapters
        from ..io.normalize import normalize
        step = spec.steps[0]
        folder = next(iter(folders.values()))
        fmt = step.get("output_format", "ibif-table")
        reader = adapters()[fmt]
        path = folder / "table.parquet"
        options = {k: v for k, v in step.items() if k in ("columns", "objects", "ndim", "axes")}
        if fmt == "table":
            raw = reader.read(path, options)
        else:  # the IBIF / vtea readers take CSV; describe the parquet frame directly
            frame = read_table(folder)
            from ..io import ibif as ibif_io
            from ..io import vtea as vtea_io
            if fmt == "ibif-table":
                cols, prim, ndim = ibif_io.describe(frame, options.get("objects"))
                from ..io import RawTable
                raw = RawTable(frame, cols, prim, ndim)
            else:
                raw = vtea_io.describe(frame, None, options)
        raw.source = f"pipeline {spec.ref}"
        return normalize(raw, dataset, channels, adapter=f"pipeline:{self.name}")


from .deconvolve import DeconvolutionAdapter  # noqa: E402
from .typing import CellTypingAdapter  # noqa: E402

ADAPTERS = {a.name: a for a in (IbifNapari(), VteaCore(), ExternalCommand(), DeconvolutionAdapter(), CellTypingAdapter())}


def adapter(name):
    if name not in ADAPTERS:
        raise StepError(f"no pipeline adapter {name!r}")
    return ADAPTERS[name]
