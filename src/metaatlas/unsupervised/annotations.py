"""Cluster labels as an annotation source (E4.5).

An analysis run's clusters become a **label source**, like an object table's `cell_type_source`:
`cluster:<analysis>/<run_id>@<resolution>`, with labels `"0"`, `"1"`, ... Its labels are mapped to
hierarchy nodes like any other source (M6's mapping editor; a node proposal's acceptance adds
the mapping, E4.16). A `node` state then finds a cell through any of its labels: its own, or a
cluster it is in.

Clusters made in IBIF napari's Cytometry workbench are imported the same way:
`import_napari` reads its saved `cytometry/derived.csv` (one row per object, keyed by T, P and
label, with a `<name> cluster` column per clustering; 0 = not clustered) and matches the objects
to the dataset's object table (t, position, object_id). Each clustering becomes the source
`napari:<dataset>/<name>`, and, with `as_run`, an analysis run of the same kind as one made
here (its clusters at resolution 0; trajectories from `<name> pseudotime` and optional
`<name> lineage` columns), so the `clusters` and `progression` outcomes read it.

Records: `<store>/annotations/<id>.parquet` (dataset, row, label) and `<id>.json` (the source,
where it came from); the id is the source with unsafe characters replaced.
"""
from __future__ import annotations

import datetime as dt
import json
import re
from pathlib import Path

import numpy as np
import pandas as pd

NAPARI_KEYS = {"T": "t", "P": "position", "label": "object_id"}


def _safe(source) -> str:
    return re.sub(r"[^A-Za-z0-9_.@\-]+", "_", source)


class AnnotationStore:
    def __init__(self, root):
        self.root = Path(root)

    @classmethod
    def of(cls, catalog):
        if not catalog.store_dir:
            raise ValueError("this catalogue has no store folder")
        return cls(Path(catalog.store_dir) / "annotations")

    def write(self, source, table: pd.DataFrame, meta: dict) -> str:
        t = table[["dataset", "row", "label"]].copy()
        t["label"] = t["label"].astype(str)
        self.root.mkdir(parents=True, exist_ok=True)
        t.to_parquet(self.root / f"{_safe(source)}.parquet", index=False)
        (self.root / f"{_safe(source)}.json").write_text(json.dumps({"source": source, **meta}, indent=1,
                                                                    default=str) + "\n", encoding="utf-8")
        return source

    def sources(self) -> list[str]:
        return sorted(json.loads(p.read_text(encoding="utf-8"))["source"] for p in self.root.glob("*.json")) \
            if self.root.exists() else []

    def meta(self, source) -> dict:
        return json.loads((self.root / f"{_safe(source)}.json").read_text(encoding="utf-8"))

    def read(self, source) -> pd.DataFrame:
        f = self.root / f"{_safe(source)}.parquet"
        if not f.exists():
            raise KeyError(f"no annotation source {source!r}")
        return pd.read_parquet(f)

    def labels(self, source) -> list[str]:
        return sorted(set(self.read(source)["label"]), key=lambda x: (len(x), x))


def cluster_source(run_folder, resolution=None) -> str:
    f = Path(run_folder)
    r = json.loads((f / "run.json").read_text(encoding="utf-8"))
    res = r["chosen_resolution"] if resolution is None else resolution
    return f"cluster:{r['analysis']}/{r['run_id']}@{float(res):g}"


def from_run(catalog, run_folder, resolution=None) -> str:
    """Register a run's clusters (at `resolution`, default its chosen one) as a label source."""
    f = Path(run_folder)
    r = json.loads((f / "run.json").read_text(encoding="utf-8"))
    res = float(r["chosen_resolution"] if resolution is None else resolution)
    cells = pd.read_parquet(f / "cells.parquet")
    col = f"cluster@{res:g}"
    if col not in cells.columns:
        raise ValueError(f"run {r['run_id']} has no clustering at resolution {res:g}")
    src = cluster_source(f, res)
    AnnotationStore.of(catalog).write(src, cells[["dataset", "row"]].assign(label=cells[col].astype(int).astype(str)),
                                      {"kind": "cluster", "analysis": r["analysis"], "run": r["run_id"],
                                       "ref": r.get("ref"), "resolution": res})
    return src


def cell_labels(catalog, sources, cells: pd.DataFrame) -> list[tuple[np.ndarray, np.ndarray]]:
    """For each source: (source per cell, label per cell; None where the source does not label
    the cell), aligned to `cells` (dataset, row)."""
    from ..objects import ObjectStore
    st, objects, here = AnnotationStore.of(catalog), ObjectStore.of(catalog), set(cells["dataset"])
    key = pd.MultiIndex.from_frame(cells[["dataset", "row"]].astype({"row": np.int64}))
    out = []
    for s in sources:
        meta = st.meta(s)
        for d, made in (meta.get("datasets") or {}).items() if meta.get("kind") == "typing" else ():
            # its rows are those of the table it typed
            if d in here and (objects.meta(d) or {}).get("ingest_key") != made["ingest_key"]:
                raise ValueError(f"{d} was ingested again after {s} typed it: run the pipeline again")
        a = st.read(s).astype({"row": np.int64}).set_index(["dataset", "row"])["label"]
        lab = a.reindex(key).to_numpy(dtype=object)
        lab = np.where(pd.isna(lab), None, lab)
        out.append((np.where(lab == None, None, s).astype(object), lab))   # noqa: E711
    return out


# ---- IBIF napari Cytometry ------------------------------------------------------------------

def _match(objects: pd.DataFrame, derived: pd.DataFrame) -> np.ndarray:
    """The object table's row of each derived row (−1 where none)."""
    keys = [k for k in NAPARI_KEYS if k in derived.columns]
    if "label" not in keys:
        raise ValueError("the napari table has no `label` column (the object's label id)")
    o = objects.reset_index(drop=True)
    left = pd.DataFrame({NAPARI_KEYS[k]: derived[k].to_numpy() for k in keys})
    on = []
    for k in keys:
        c = NAPARI_KEYS[k]
        if c not in o.columns:
            continue
        if o[c].isna().all() and left[c].nunique(dropna=True) <= 1:
            continue          # a key the object table does not carry (one time point, one position)
        on.append(c)
    right = o[on].copy()
    for c in on:
        right[c] = pd.to_numeric(right[c], errors="coerce")
        left[c] = pd.to_numeric(left[c], errors="coerce")
    right["_row"] = np.arange(len(o))
    m = left.reset_index().merge(right, on=on, how="left").sort_values("index")
    if m["index"].duplicated().any():
        raise ValueError(f"the napari objects match several rows of the object table on {on}")
    return m["_row"].fillna(-1).astype(int).to_numpy()


def import_napari(catalog, dataset, derived, workspace=None, as_run=None) -> dict:
    """Import IBIF napari's cytometry clusters (and trajectories) for one dataset.
    `derived`: the path of `cytometry/derived.csv` or its frame; `workspace`: the saved workspace's
    `analyses` (or the workspace JSON's path), to keep each clustering's settings. With `as_run`
    (an analysis name), also write an analysis run. Returns {"sources", "run", "unmatched"}."""
    from ..objects import ObjectStore
    d = pd.read_csv(derived) if not isinstance(derived, pd.DataFrame) else derived
    settings = {}
    if workspace is not None:
        w = json.loads(Path(workspace).read_text(encoding="utf-8")) if not isinstance(workspace, dict) else workspace
        settings = w.get("analyses", w) if isinstance(w, dict) else {}
    objects = ObjectStore.of(catalog).read(dataset)
    rows = _match(objects, d)
    ok = rows >= 0
    names = [c[: -len(" cluster")] for c in d.columns if c.endswith(" cluster")]
    if not names:
        raise ValueError("the napari table has no '<name> cluster' column")
    st = AnnotationStore.of(catalog)
    sources = []
    for n in names:
        v = d[f"{n} cluster"].fillna(0).astype(int).to_numpy()
        keep = ok & (v > 0)
        src = f"napari:{dataset}/{n}"
        st.write(src, pd.DataFrame({"dataset": dataset, "row": rows[keep], "label": v[keep].astype(str)}),
                 {"kind": "napari-cluster", "dataset": dataset, "clustering": n,
                  "settings": (settings.get(n) or {}).get("settings", settings.get(n)),
                  "objects": int(keep.sum()), "unclustered": int((ok & (v == 0)).sum())})
        sources.append(src)
    run = _napari_run(catalog, dataset, d, rows, names, as_run, objects) if as_run else None
    return {"sources": sources, "run": run, "unmatched": int((~ok).sum())}


def _napari_run(catalog, dataset, d, rows, names, analysis, objects) -> dict:
    """An analysis run folder from napari's clusters: cells.parquet (the first clustering at
    resolution 0, the others as `cluster:<name>`), quality.json, and trajectory tables from
    `<name> pseudotime` columns."""
    import hashlib
    rec = catalog.datasets().set_index("id")
    donor = rec.at[dataset, "donor"] if "donor" in rec.columns else None
    ok = rows >= 0
    first = d[f"{names[0]} cluster"].fillna(0).astype(int).to_numpy()
    lab = objects["cell_type"].astype(object).to_numpy() if "cell_type" in objects.columns else None
    cells = pd.DataFrame({"dataset": dataset, "row": rows[ok], "donor": donor, "cohort": None,
                          "label": lab[rows[ok]] if lab is not None else None, "cluster@0": first[ok] - 1})
    for n in names[1:]:
        cells[f"cluster:{n}"] = d[f"{n} cluster"].fillna(0).astype(int).to_numpy()[ok] - 1
    run_id = "napari-" + hashlib.sha256(pd.util.hash_pandas_object(d, index=False).values.tobytes()).hexdigest()[:10]
    folder = Path(catalog.store_dir) / "analyses" / analysis / "runs" / run_id
    folder.mkdir(parents=True, exist_ok=True)
    cells.to_parquet(folder / "cells.parquet", index=False)
    k = int(cells["cluster@0"].max() + 1) if len(cells) else 0
    (folder / "quality.json").write_text(json.dumps({"chosen": 0.0, "resolutions": [
        {"resolution": 0.0, "clusters": k, "ari_seeds": None, "ari_leave_donors_out": None}], "flags": [],
        "dominated": [], "imported": "IBIF napari Cytometry"}, indent=1) + "\n", encoding="utf-8")
    trajs = {}
    for c in d.columns:
        if c.endswith(" pseudotime"):
            n = c[: -len(" pseudotime")]
            pt = pd.to_numeric(d[c], errors="coerce").to_numpy()[ok]
            lin = d[f"{n} lineage"].to_numpy()[ok] if f"{n} lineage" in d.columns else np.ones(ok.sum(), int)
            t = pd.DataFrame({"dataset": dataset, "row": rows[ok], "donor": donor, "pseudotime": pt, "lineage": lin})
            t = t[np.isfinite(t["pseudotime"].to_numpy(float))]
            name = re.sub(r"[^A-Za-z0-9_.\-]+", "_", n)
            t.to_parquet(folder / f"trajectory_{name}.parquet", index=False)
            info = {"method": "imported", "source": "IBIF napari", "cells": int(len(t))}
            (folder / f"trajectory_{name}.json").write_text(json.dumps(info, indent=1) + "\n", encoding="utf-8")
            trajs[name] = info
    record = {"analysis": analysis, "version": 0, "ref": f"{analysis}@0", "run_id": run_id, "imported": "IBIF napari",
              "datasets": [{"id": dataset}], "cells": int(len(cells)), "chosen_resolution": 0.0, "clusters": k,
              "clusterings": names, "trajectories": trajs,
              "finished": dt.datetime.now(dt.timezone.utc).replace(microsecond=0).isoformat(),
              "folder": str(folder)}
    (folder / "run.json").write_text(json.dumps(record, indent=1, default=str) + "\n", encoding="utf-8")
    return record
