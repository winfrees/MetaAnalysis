"""The object store (task M2.7): every dataset's object table as Parquet, queryable together.

    <store>/objects/<dataset id>/objects.parquet     the normalised object table
    <store>/objects/<dataset id>/dictionary.parquet  its data dictionary
    <store>/objects/<dataset id>/meta.json           adapter, options, source checksums, rows

Ingesting is idempotent: a dataset is read again only when its source files (by checksum),
its catalogue record, its channel records, the adapter or the options changed. Each dataset
is written to a temporary folder and moved into place, so a reader never sees half a table.

    store = ObjectStore.of(catalog)
    store.ingest(catalog, ["D0001-S1-cortex-3d-cytometry"])
    con = store.connect(catalog)      # DuckDB: views `objects`, `dictionary`, `datasets`
    con.sql("SELECT d.\\"donor.diagnosis\\", o.cell_type, count(*) FROM objects o "
            "JOIN datasets d ON o.dataset_id = d.id GROUP BY ALL").df()
"""
from __future__ import annotations

import datetime
import json
import os
import shutil
import uuid
from dataclasses import dataclass
from pathlib import Path

import pandas as pd

from . import __version__
from .catalog.store import content_hash
from .io import AdapterError, adapters, read_dataset
from .io.normalize import CORE

STRING_CORE = {"dataset_id", "region_id", "cell_type", "cell_type_cl", "cell_type_source"}


@dataclass
class IngestResult:
    dataset: str
    status: str          # written | unchanged | failed | skipped
    rows: int = 0
    message: str = ""


class ObjectStore:
    def __init__(self, root):
        self.root = Path(root)

    @classmethod
    def of(cls, catalog):
        if catalog.store_dir is None:
            raise AdapterError("the catalogue has no store folder for object tables (open it with store_dir=…)")
        return cls(Path(catalog.store_dir) / "objects")

    def folder(self, dataset):
        return self.root / dataset

    def meta(self, dataset):
        p = self.folder(dataset) / "meta.json"
        return json.loads(p.read_text(encoding="utf-8")) if p.exists() else None

    def datasets(self):
        if not self.root.exists():
            return []
        return sorted(p.name for p in self.root.iterdir() if (p / "meta.json").exists())

    def list(self) -> pd.DataFrame:
        rows = []
        for d in self.datasets():
            m = self.meta(d)
            rows.append({"dataset": d, "adapter": m["adapter"], "rows": m["rows"],
                         "features": m["features"], "written": m["written"], "notes": len(m["notes"])})
        return pd.DataFrame(rows, columns=["dataset", "adapter", "rows", "features", "written", "notes"])

    def read(self, dataset, dictionary=False) -> pd.DataFrame:
        name = "dictionary.parquet" if dictionary else "objects.parquet"
        p = self.folder(dataset) / name
        if not p.exists():
            raise AdapterError(f"no object table for {dataset!r}; ingest it first")
        return pd.read_parquet(p)

    # ---- ingest -----------------------------------------------------------------------

    def _key(self, catalog, dataset, adapter, options):
        files = sorted((f["path"], f["sha256"]) for f in catalog.records("file") if f["dataset"] == dataset)
        ds = [d for d in catalog.records("dataset") if d["id"] == dataset]
        ch = sorted((c["_key"], content_hash({k: v for k, v in c.items() if not k.startswith("_")}))
                    for c in catalog.records("channel") if c["dataset"] == dataset)
        versions = {n: a.version for n, a in adapters().items()}
        clean = [{k: v for k, v in d.items() if not k.startswith("_")} for d in ds]
        return content_hash({"files": files, "dataset": clean, "channels": ch, "adapter": adapter,
                             "versions": versions, "options": options, "metaatlas": __version__})

    def ingest(self, catalog, datasets=None, options=None, adapter=None, force=False) -> list[IngestResult]:
        options = dict(options or {})
        all_ds = [d["id"] for d in catalog.records("dataset")]
        targets = all_ds if datasets is None else list(datasets)
        results = []
        for ds in targets:
            if ds not in all_ds:
                results.append(IngestResult(ds, "failed", message="no such dataset in the catalogue"))
                continue
            key = self._key(catalog, ds, adapter, options)
            meta = self.meta(ds)
            if meta and meta.get("ingest_key") == key and not force:
                results.append(IngestResult(ds, "unchanged", meta["rows"]))
                continue
            try:
                table = read_dataset(catalog, ds, options, adapter)
            except AdapterError as e:
                status = "skipped" if datasets is None and "no file an adapter can read" in str(e) else "failed"
                results.append(IngestResult(ds, status, message=str(e)))
                continue
            sources = [{"path": f["path"], "sha256": f["sha256"]} for f in catalog.records("file")
                       if f["dataset"] == ds]
            try:
                self.write(table, key, options, sources)
            except ImportError as e:      # an optional package the counts need (zarr)
                results.append(IngestResult(ds, "failed", message=f"{ds}: {e}"))
                continue
            results.append(IngestResult(ds, "written", len(table.frame), "; ".join(table.notes)))
        return results

    def write(self, table, key, options, sources, extra=None):
        """Write one dataset's object table (atomically: a temporary folder moved into place)."""
        self.root.mkdir(parents=True, exist_ok=True)
        tmp = self.root / f".tmp-{table.dataset}-{uuid.uuid4().hex[:8]}"
        tmp.mkdir()
        frame = _parquet_safe(table.frame)
        frame.to_parquet(tmp / "objects.parquet", index=False)
        from .expression import ExpressionStore
        expr = ExpressionStore(self.root.parent / "expression")
        expression_info = None
        if getattr(table, "expression", None) is not None:   # counts go to the expression store (E1.3)
            e = table.expression
            expression_info = expr.write(table.dataset, e["matrix"], e["features"], e["cell_ids"], e.get("meta"),
                                         e.get("embeddings"))
        else:
            expr.remove(table.dataset)
        _parquet_safe(table.dictionary).to_parquet(tmp / "dictionary.parquet", index=False)
        meta = {"dataset": table.dataset, "adapter": table.adapter, "options": options,
                "ingest_key": key, "sources": sources, "rows": len(frame),
                "features": len(frame.columns) - len(CORE), "notes": table.notes,
                "napari": table.napari, "labels": table.labels, "metaatlas": __version__,
                "expression": {k: expression_info[k] for k in ("shape", "genes", "gene_total")} if expression_info else None,
                "written": datetime.datetime.now(datetime.timezone.utc).isoformat(timespec="seconds"),
                **(extra or {})}
        (tmp / "meta.json").write_text(json.dumps(meta, indent=2, default=str) + "\n", encoding="utf-8", newline="\n")
        target = self.folder(table.dataset)
        old = None
        if target.exists():
            old = self.root / f".old-{table.dataset}-{uuid.uuid4().hex[:8]}"
            os.replace(target, old)
        os.replace(tmp, target)
        if old is not None:
            shutil.rmtree(old, ignore_errors=True)

    # ---- queries ----------------------------------------------------------------------

    def connect(self, catalog=None):
        """A DuckDB connection with views over every ingested dataset: `objects` (all object
        tables, columns unioned by name), `dictionary`, and `datasets` (the catalogue's joined
        dataset view) when a catalogue is given."""
        import duckdb
        con = duckdb.connect()
        if self.datasets():
            # forward slashes: DuckDB globs them on every OS, Windows included
            glob = (self.root.resolve().as_posix() + "/*/objects.parquet").replace("'", "''")
            dglob = (self.root.resolve().as_posix() + "/*/dictionary.parquet").replace("'", "''")
            con.execute(f"CREATE VIEW objects AS SELECT * FROM read_parquet('{glob}', union_by_name=true)")
            con.execute("CREATE VIEW dictionary AS SELECT *, regexp_extract(replace(filename, '\\', '/'), "
                        f"'([^/]+)/dictionary.parquet$', 1) AS dataset_id "
                        f"FROM read_parquet('{dglob}', union_by_name=true, filename=true)")
        if catalog is not None:
            view = catalog.datasets()
            if len(view):
                view = view.assign(cohorts=view["cohorts"].map(lambda c: ";".join(c)))
            con.register("datasets", view)
        return con


def _parquet_safe(frame: pd.DataFrame) -> pd.DataFrame:
    """Columns Parquet can store: text core columns as strings; mixed object columns as numbers
    when they all are, else as text."""
    out = frame.copy()
    for c in out.columns:
        if out[c].dtype != object:
            continue
        if c in STRING_CORE:
            out[c] = out[c].map(lambda v: None if v is None or (isinstance(v, float) and pd.isna(v)) else str(v))
            continue
        non_null = out[c].dropna()
        if len(non_null) and non_null.map(lambda v: isinstance(v, bool)).all():
            out[c] = out[c].astype("boolean")
            continue
        num = pd.to_numeric(non_null, errors="coerce")
        if len(non_null) and num.notna().all():
            out[c] = pd.to_numeric(out[c], errors="coerce")
        else:
            out[c] = out[c].map(lambda v: None if v is None or (isinstance(v, float) and pd.isna(v)) else str(v))
    return out
