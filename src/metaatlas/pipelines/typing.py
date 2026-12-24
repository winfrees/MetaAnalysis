"""Cell typing as a pipeline step: the `cell-typing` adapter.

    metaatlas_pipeline_version: 1
    name: tacit-codex
    version: 1
    adapter: cell-typing
    requires: {modality: [codex], qc: [passed]}
    steps:
      - method: tacit                      # a method of celltype-runner (celltype-runner list)
        markers: kidney-markers.csv        # a marker table; or  reference: atlas-snrna@1
                                           # or  labelled: kidney-codex-labelled.csv
        settings: {resolution: 10}         # passed to the method
        objects: cells                     # whose intensities (when the table has several object sets)
        cl: {macrophage: "CL:0000235"}     # optional: Cell Ontology terms of the types
        env: celltype-tacit                # optional: the method's environment (celltype-runner --env)

The step reads the dataset's **ingested object table** (and its counts), so it also types cells
that were segmented elsewhere and came with measurements only. A method that uses a marker table,
or learns from a table of labelled cells, gets the cells' marker intensities; one that uses a
reference gets their counts, for the genes the reference measures too. Methods run in their own environments through celltype-runner
(https://github.com/winfrees/celltype-runner), as separate programs.

The result is
- an object table like the ingested one, with `cell_type`, `cell_type_cl` and `cell_type_source`
  (`typing:<pipeline>@<version>`) filled in, in the pipeline's own object store. An experiment
  uses it with `source: {pipeline: tacit-codex@1}`, an integration with
  `typing: {codex: tacit-codex@1}`. The ingested table is not changed, so methods can be
  compared side by side;
- a label source of the same name in the annotation store, for the unsupervised analyses.

Cells the method does not type are `unassigned`, and so are cells it could not be given (a
missing marker value, no counts), which are counted in `typing.json`. What a method adds about
each cell is kept as `typing: <name>` columns. Methods' scores are not probabilities, so
`confidence` stays empty.

Spots are mixtures of cells: use the `deconvolution` adapter for them. See docs/cell-typing.md.
"""
from __future__ import annotations

import csv
import hashlib
import json
import os
import re
import shutil
import subprocess
import sys
from pathlib import Path

import numpy as np
import pandas as pd

UNASSIGNED = "unassigned"
MIN_GENES = 20
LABELLED = "labelled"        # the store's folder for tables of labelled cells
KEYS = {"name", "method", "markers", "markers_file", "labelled", "labelled_sha256", "reference", "settings", "objects", "stat", "cl", "env",
        "runner", "timeout"}


def read_markers(path) -> list[dict]:
    """A marker table (.csv: type, parent, then one column per marker holding 1, 0 or nothing) as
    rows for the pipeline step, so that the pipeline's hash covers it."""
    with open(path, newline="", encoding="utf-8-sig") as f:
        rows = list(csv.DictReader(f))
    out = []
    for r in rows:
        row = {"type": (r.get("type") or "").strip(), "parent": (r.get("parent") or "").strip()}
        for k, v in r.items():
            if k in ("type", "parent"):
                continue
            v = (v or "").strip() if isinstance(v, str) or v is None else v
            if k is None or v not in ("", "0", "1"):
                raise ValueError(f"{Path(path).name}: {row['type']}: marker values are 1, 0 or empty")
            if v:
                row[k.strip()] = int(v)
        out.append(row)
    return out


def file_digest(path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as f:
        while block := f.read(1 << 20):
            h.update(block)
    return h.hexdigest()


def keep_labelled(spec, folder, store_dir) -> None:
    """Copy the tables of labelled cells a spec names from the spec's folder to the store. They are
    too large to be part of the pipeline, which holds their names and SHA-256."""
    for s in spec.steps if spec.adapter == "cell-typing" and store_dir else []:
        if not s.get("labelled"):
            continue
        src, dst = Path(folder) / s["labelled"], Path(store_dir) / LABELLED / s["labelled"]
        if dst.exists():
            if file_digest(dst) != s.get("labelled_sha256"):
                raise ValueError(f"the store has another {LABELLED}/{s['labelled']}: give this one its own name")
        elif src.exists():
            dst.parent.mkdir(parents=True, exist_ok=True)
            shutil.copyfile(src, dst)


def _markers_of(rows) -> list[str]:
    return list(dict.fromkeys(k for r in rows for k in r if k not in ("type", "parent")))


class CellTypingAdapter:
    name = "cell-typing"

    def versions(self):
        return {"python": sys.version.split()[0], "numpy": np.__version__}

    def steps(self, spec):
        from .adapters import StepError
        if len(spec.steps) != 1:
            raise StepError("a cell typing pipeline has one step")
        s = spec.steps[0]
        unknown = set(s) - KEYS
        if unknown:
            raise StepError(f"unknown key(s) {', '.join(sorted(unknown))} (a step has: {', '.join(sorted(KEYS))})")
        if not re.fullmatch(r"[A-Za-z0-9_\-]+", str(s.get("method") or "")):
            raise StepError("method: the name of a celltype-runner method")
        if sum(bool(s.get(k)) for k in ("markers", "reference", "labelled")) != 1:
            raise StepError("give one of markers (a marker table), reference (name@version) and labelled (a table of "
                            "labelled cells)")
        if s.get("reference") and "@" not in s["reference"]:
            raise StepError("reference: name@version (the version keeps results reproducible)")
        if s.get("labelled"):
            if Path(str(s["labelled"])).name != s["labelled"] or not str(s["labelled"]).endswith(".csv"):
                raise StepError("labelled: the name of a .csv file beside the pipeline's file")
            if not re.fullmatch(r"[0-9a-f]{64}", str(s.get("labelled_sha256"))):
                raise StepError("labelled_sha256: the file's SHA-256 (filled in when the pipeline is read from its file)")
        if s.get("markers"):
            m = s["markers"]
            if not isinstance(m, list) or not all(isinstance(r, dict) and r.get("type") for r in m):
                raise StepError("markers: a .csv file, or rows of {type, parent, <marker>: 1 or 0}")
            types = [r["type"] for r in m]
            if len(set(types)) != len(types) or UNASSIGNED in types:
                raise StepError(f"markers: each type needs its own name, and none may be {UNASSIGNED!r}")
            if any(v not in (0, 1) for r in m for k, v in r.items() if k not in ("type", "parent")):
                raise StepError("markers: values are 1 (expected) or 0 (expected absent); leave the others out")
            stray = [t for t in (s.get("cl") or {}) if t not in types]
            if stray:
                raise StepError(f"cl names type(s) that are not in the marker table: {', '.join(stray)}")
        bad = [c for c in (s.get("cl") or {}).values() if not re.fullmatch(r"CL:\d{7}", str(c))]
        if bad:
            raise StepError(f"cl: {bad[0]!r} is not a Cell Ontology term (CL:0000000)")
        return [s.get("name", "type")]

    def depends(self, spec, index):
        return []

    def inputs(self, store: Path, spec, dataset: str) -> dict:
        """What the step reads besides the dataset's files: part of its cache key."""
        from ..expression import ExpressionStore
        from ..objects import ObjectStore
        meta = ObjectStore(Path(store) / "objects").meta(dataset) or {}
        out = {"objects": meta.get("ingest_key")}
        if spec.steps[0].get("reference"):
            e = ExpressionStore(Path(store) / "expression")
            out["counts"] = e.digest(dataset) if e.has(dataset) else None
        return out

    # ---- the step ---------------------------------------------------------------------------

    def run(self, spec, index, ctx):
        from ..objects import ObjectStore
        from .adapters import StepError
        s, ds = spec.steps[0], ctx.dataset["id"]
        if ctx.store is None:
            raise StepError("the step needs the store folder (for the object table)")
        store = ObjectStore(Path(ctx.store) / "objects")
        meta = store.meta(ds)
        if meta is None:
            raise StepError(f"{ds} has no object table: ingest it first (metaatlas objects ingest)")
        frame, dictionary = store.read(ds).reset_index(drop=True), store.read(ds, dictionary=True)
        if ctx.dataset.get("modality") == "visium" or "spots: barcode" in frame.columns:
            raise StepError(f"{ds}: spots are mixtures of cells; use the deconvolution adapter")
        work = ctx.out / "input"
        work.mkdir()
        if s.get("markers"):
            rows, markers = s["markers"], _markers_of(s["markers"])
            given, info = self._proteins(s, markers, frame, dictionary, work, ds)
            types, guide = [r["type"] for r in rows], ["--markers", str(work / "markers.csv")]
            with open(work / "markers.csv", "w", newline="", encoding="utf-8") as f:
                w = csv.writer(f)
                w.writerow(["type", "parent", *markers])
                w.writerows([r["type"], r.get("parent") or "", *[r.get(m, "") for m in markers]] for r in rows)
        elif s.get("labelled"):
            path, types, markers = self._labelled(s, ctx.store)
            given, info = self._proteins(s, markers, frame, dictionary, work, ds)
            guide = ["--labelled", str(path)]
        else:
            given, types, info, ref = self._cells(s, ctx, len(frame), work, ds)
            guide = ["--reference", str(ref)]
        (work / "job.json").write_text(json.dumps({"method": s["method"], "settings": s.get("settings") or {},
                                                   "dataset": ds}, indent=1), encoding="utf-8", newline="\n")
        table, versions = self._call(s, ctx, work, guide, given, types, ds)

        label = pd.Series(UNASSIGNED, index=frame.index, dtype=object)
        label[given] = table["label"].to_numpy(dtype=object)
        frame["cell_type"] = label
        cl = s.get("cl") or {}
        frame["cell_type_cl"] = label.map(lambda t: cl.get(t)).astype(object)
        frame["cell_type_source"] = f"typing:{spec.ref}"
        frame["confidence"] = np.nan
        added = []
        for c in table.columns.drop(["cell", "label"]):
            col, v = f"typing: {c}", pd.to_numeric(table[c], errors="coerce")
            numeric = v.notna().any() and not (v.isna() & (table[c] != "")).any()
            frame[col] = pd.Series(np.nan if numeric else None, index=frame.index, dtype=float if numeric else object)
            frame.loc[given, col] = v.to_numpy() if numeric else table[c].to_numpy(dtype=object)
            added.append({"column": col, "kind": "qc" if numeric else "class", "stat": c, "mapped": True,
                          "source_column": c, "adapter": f"pipeline:{self.name}",
                          "description": f"{s['method']}: {c}"})
        dictionary = dictionary[~dictionary["column"].isin([a["column"] for a in added])]
        dictionary = pd.concat([dictionary, pd.DataFrame(added)], ignore_index=True).reindex(columns=dictionary.columns)
        frame.to_parquet(ctx.out / "table.parquet", index=False)
        dictionary.to_parquet(ctx.out / "dictionary.parquet", index=False)
        n = label.value_counts()
        (ctx.out / "typing.json").write_text(json.dumps(
            {"dataset": ds, "source": f"typing:{spec.ref}", "method": s["method"], "versions": versions,
             "guide": {"reference": s["reference"]} if s.get("reference") else {"labelled": s["labelled"]}
             if s.get("labelled") else {"markers": s.get("markers_file")},
             "settings": s.get("settings") or {}, "ingest_key": meta["ingest_key"], "cells": len(frame),
             "not_given": int(len(frame) - len(given)), "labels": {k: int(v) for k, v in n.items()}, **info},
            indent=1) + "\n", encoding="utf-8", newline="\n")
        shutil.rmtree(work)
        shutil.rmtree(ctx.out / "output")

    def _labelled(self, s, store):
        """The table of labelled cells, if it is still the one the pipeline was registered with.
        Returns (path, types, markers)."""
        from .adapters import StepError
        path = Path(store).resolve() / LABELLED / s["labelled"]
        if not path.exists():
            raise StepError(f"the store has no {LABELLED}/{s['labelled']}: copy the table of labelled cells there")
        if file_digest(path) != s["labelled_sha256"]:
            raise StepError(f"{LABELLED}/{s['labelled']} is not the file the pipeline was registered with")
        head = list(pd.read_csv(path, nrows=0).columns)
        if head[:3] != ["cell", "type", "sample"] or len(head) < 4:
            raise StepError(f"{s['labelled']} needs the columns cell, type and sample, then one per marker")
        types = pd.read_csv(path, usecols=["type"], dtype=str, keep_default_na=False)["type"].unique()
        return path, sorted(t for t in types if t != UNASSIGNED), head[3:]

    def _proteins(self, s, markers, frame, dictionary, work, ds):
        """proteins/. Returns (rows given, what to record)."""
        from .adapters import StepError
        stat = s.get("stat", "mean")
        d = dictionary[(dictionary["kind"] == "intensity") & (dictionary["stat"] == stat)]
        if s.get("objects"):
            d = d[d["objects"] == s["objects"]]
        sets = sorted(d.loc[d["marker"].isin(markers), "objects"].dropna().unique())
        if len(sets) > 1:
            raise StepError(f"{ds} measures several object sets: say which with objects: ({', '.join(sets)})")
        col = d.drop_duplicates("marker").set_index("marker")["column"]
        if d.loc[d["marker"].isin(markers), "marker"].duplicated().any():
            twice = d.loc[d["marker"].isin(markers) & d["marker"].duplicated(), "marker"].iloc[0]
            raise StepError(f"{ds}: {twice} is measured in more than one channel")
        missing = [m for m in markers if m not in col.index]
        if missing:
            raise StepError(f"{ds} has no {stat} intensity for {', '.join(missing)}. Channels need marker records "
                            "with the names in the table")
        x = frame[[col[m] for m in markers]].apply(pd.to_numeric, errors="coerce").set_axis(markers, axis=1)
        given = np.flatnonzero(np.isfinite(x.to_numpy(float)).all(1))
        if not len(given):
            raise StepError(f"{ds}: no cell has a value for every marker in the table")
        p = work / "proteins"
        p.mkdir()
        x = x.iloc[given]
        x.insert(0, "cell", given)
        x.to_csv(p / "intensities.csv", index=False)
        xy = frame.iloc[given][["centroid_x_um", "centroid_y_um"]].apply(pd.to_numeric, errors="coerce")
        fields = frame[["t", "position"]].drop_duplicates()
        info = {"objects": sets[0], "stat": stat, "positions": False}
        if np.isfinite(xy.to_numpy(float)).all() and len(fields) == 1:   # several fields would overlie each other
            pd.DataFrame({"cell": given, "x_um": xy.iloc[:, 0].to_numpy(), "y_um": xy.iloc[:, 1].to_numpy()}
                         ).to_csv(p / "positions.csv", index=False)
            info["positions"] = True
        return given, info

    def _cells(self, s, ctx, n, work, ds):
        """cells/, for the genes the reference has too. Returns (rows given, types, what to record, reference)."""
        import gzip
        import io

        import scipy.io
        import scipy.sparse as sp

        from ..expression import GENE_TYPE, ExpressionStore
        from .adapters import StepError
        ref = Path(ctx.store) / "references" / s["reference"]
        if not (ref / "reference.json").exists():
            raise StepError(f"no reference {s['reference']!r} (build it: metaatlas reference build)")
        rec = json.loads((ref / "reference.json").read_text(encoding="utf-8"))
        obs = pd.read_csv(ref / "cells" / "obs.csv", dtype=str, keep_default_na=False)
        if "dataset" in obs.columns and (obs["dataset"] == ds).any():
            raise StepError(f"{ds} is part of the reference {rec.get('ref', s['reference'])}: its cells would be typed "
                            "with their own labels")
        e = ExpressionStore(Path(ctx.store) / "expression")
        if not e.has(ds):
            raise StepError(f"{ds} has no counts, which a reference method needs; use a marker table")
        m = e.matrix(ds)
        if m.shape[0] != n:
            raise StepError(f"{ds}: the counts have {m.shape[0]} cells and the object table {n}; ingest it again")
        f = e.features(ds)
        f = f[f["type"] == GENE_TYPE]
        once = f[~f["name"].duplicated(keep=False)]
        known = set((ref / "cells" / "genes.tsv").read_text(encoding="utf-8").splitlines())
        use = once[once["name"].isin(known)]
        if len(use) < MIN_GENES:
            raise StepError(f"only {len(use)} genes are measured in both {ds} and the reference")
        m = m[:, use.index.to_numpy()].tocsr()
        given = np.flatnonzero(np.asarray(m.sum(1)).ravel() > 0)
        c = work / "cells"
        c.mkdir()
        buf = io.BytesIO()
        scipy.io.mmwrite(buf, sp.coo_matrix(m[given].T))
        (c / "matrix.mtx.gz").write_bytes(gzip.compress(buf.getvalue(), mtime=0))
        (c / "genes.tsv").write_text("\n".join(use["name"]) + "\n", encoding="utf-8", newline="\n")
        (c / "barcodes.tsv").write_text("".join(f"{i}\n" for i in given), encoding="utf-8", newline="\n")
        return given, sorted(obs["type"].unique()), {"genes_used": len(use)}, ref

    def _call(self, s, ctx, work, guide, given, types, ds):
        from .adapters import StepError
        out = ctx.out / "output"
        runner = s.get("runner") or ["celltype-runner"]
        runner = [runner] if isinstance(runner, str) else [str(a) for a in runner]
        cmd = [*runner, "run", s["method"], "--input", str(work), "--output", str(out), *guide]
        if s.get("env"):
            cmd += ["--env", str(s["env"])]
        limit = s.get("timeout", 14400)
        try:
            p = subprocess.run(cmd, capture_output=True, text=True, timeout=limit,
                               env={**os.environ, "METAATLAS_DATASET": ds})
        except FileNotFoundError as e:
            raise StepError(f"{cmd[0]!r} not found: install celltype-runner (docs/cell-typing.md)") from e
        except subprocess.TimeoutExpired:
            raise StepError(f"{s['method']} was stopped after {limit} s") from None
        print(p.stdout, p.stderr)                       # kept in the step's log
        if p.returncode:
            raise StepError(f"{s['method']} exited with status {p.returncode}: {p.stderr.strip()[-800:]}")
        if not (out / "labels.csv").exists():
            raise StepError(f"{s['method']} wrote no labels.csv")
        t = pd.read_csv(out / "labels.csv", dtype=str, keep_default_na=False)
        if not {"cell", "label"} <= set(t.columns) or sorted(t["cell"]) != sorted(map(str, given)):
            raise StepError(f"{s['method']} did not return one label for each cell it was given")
        stray = set(t["label"]) - {*types, UNASSIGNED}
        if stray:
            raise StepError(f"{s['method']} returned type(s) it was not given: {', '.join(sorted(stray)[:5])}")
        t = t.set_index("cell").loc[[str(i) for i in given]].reset_index()
        run = out / "run.json"
        return t, (json.loads(run.read_text(encoding="utf-8")).get("versions") or {}) if run.exists() else {}

    # ---- the result -------------------------------------------------------------------------

    def objects(self, spec, folders, dataset, channels):
        from ..io import ObjectTable
        folder = next(iter(folders.values()))
        info = json.loads((folder / "typing.json").read_text(encoding="utf-8"))
        t = ObjectTable(dataset["id"], pd.read_parquet(folder / "table.parquet"),
                        pd.read_parquet(folder / "dictionary.parquet"), f"pipeline:{self.name}")
        t.typed_from = info["ingest_key"]        # its counts are the ingested table's
        return t

    def collect(self, catalog, spec, dataset, folder, step_key) -> dict:
        """Add the dataset's labels to the source `typing:<pipeline>@<version>`."""
        from ..unsupervised.annotations import AnnotationStore
        info = json.loads((Path(folder) / "typing.json").read_text(encoding="utf-8"))
        st, src = AnnotationStore.of(catalog), f"typing:{spec.ref}"
        label = pd.read_parquet(Path(folder) / "table.parquet", columns=["cell_type"])["cell_type"]
        new = pd.DataFrame({"dataset": dataset, "row": np.arange(len(label)), "label": label.to_numpy()})
        meta = {"kind": "typing", "pipeline": spec.ref, "pipeline_hash": spec.hash(), "datasets": {}}
        if src in st.sources():
            old = st.read(src)
            new = pd.concat([old[old["dataset"] != dataset], new], ignore_index=True)
            meta["datasets"] = st.meta(src).get("datasets", {})
        meta["datasets"][dataset] = {"step_key": step_key, "ingest_key": info["ingest_key"], "labels": info["labels"]}
        st.write(src, new, meta)
        return {"key": src}
