"""Seurat objects saved with SeuratDisk: `.h5Seurat`, KPMP's annotated single-cell and
single-nucleus releases. Read with h5py; no R and no conversion.

One object per cell. Such a file holds many donors, and a dataset is one specimen, so each dataset
lists the same file and takes its own cells with option `where`, e.g. `{"specimen": "S-1908-009740"}`
(a column of `meta.data` and its value, or a list of values). Only those cells' counts are read.

- cell type: option `cell_type`, a `meta.data` column (default: as for AnnData, the first of
  `cell_type`, …, `subclass.l1`), `cell_type_cl`, its Cell Ontology term (default: `cell_type_ontology_term_id` when the type is
  `cell_type`), and `confidence`, a column with its score;
- QC: `nCount_<assay>`, `nFeature_<assay>` and `percent.mt`, as `total_counts`, `n_genes` and
  `pct_counts_mt`. Their values are the file's own;
- counts: the `counts` of the active assay (option `assay`) to the expression store;
- embeddings (UMAP, PCA …) that cover every cell;
- option `genes`: genes copied into the table as `rna: <gene> counts`.
"""
from __future__ import annotations

from pathlib import Path

import numpy as np
import pandas as pd

from . import AdapterError, Column, RawTable
from .labels import select
from .omics import TYPE_COLUMNS
from .tenx import add_genes
from .xenium import GENE_TYPE

R_NA_INT = -2147483648
SAMPLE_COLUMNS = ("kpmpid", "specimen", "specimenid", "specimen_id", "patient", "participant", "donor", "orig.ident", "library_id",
                  "library", "sample")


def _text(values):
    return [v.decode("utf-8") if isinstance(v, bytes) else str(v) for v in values]


def _attr(node, name) -> list[str]:
    return _text(np.atleast_1d(node.attrs[name])) if name in node.attrs else []


class SeuratFile:
    def __init__(self, handle, label):
        self.f, self.label = handle, label
        for part in ("cell.names", "meta.data", "assays"):
            if part not in handle:
                raise AdapterError(f"{label}: not a SeuratDisk file (no {part})")
        self.n = handle["cell.names"].shape[0]

    def columns(self) -> list[str]:
        meta = self.f["meta.data"]
        index = _attr(meta, "_index")
        return [c for c in (_attr(meta, "colnames") or list(meta)) if c in meta and c not in index]

    def column(self, name) -> pd.Series:
        """A column of the cells' metadata. A factor is stored as levels and 1-based codes."""
        if name not in self.columns():
            raise AdapterError(f"{self.label}: no column {name!r} in meta.data (columns: {', '.join(self.columns())})")
        node = self.f["meta.data"][name]
        if hasattr(node, "keys"):
            levels = np.array(_text(node["levels"][()]) + [None], dtype=object)
            codes = node["values"][()].astype("int64")
            codes[(codes < 1) | (codes > len(levels) - 1)] = len(levels)       # NA
            return pd.Series(levels[codes - 1])
        values = node[()]
        if values.dtype.kind in "OS":
            out = pd.Series(_text(values), dtype=object)
            return out.where(out != "NA", None)
        if values.dtype.kind == "i" and (values == R_NA_INT).any():
            return pd.Series(np.where(values == R_NA_INT, np.nan, values))
        return pd.Series(values)

    def counts(self, assay, rows):
        """(cells × genes CSR of the given cells, gene names). Stored by cell, so only these are read."""
        import scipy.sparse as sp
        assays = self.f["assays"]
        if assay not in assays:
            raise AdapterError(f"{self.label}: no assay {assay!r} (assays: {', '.join(assays)})")
        node = assays[assay].get("counts")
        if node is None or not hasattr(node, "keys"):
            raise AdapterError(f"{self.label}: assay {assay!r} has no sparse counts")
        genes = _text(assays[assay]["features"][()])
        indptr = node["indptr"][()].astype("int64")
        if len(indptr) != self.n + 1:
            raise AdapterError(f"{self.label}: the counts of assay {assay!r} cover {len(indptr) - 1} of {self.n} cells")
        runs = np.split(rows, np.flatnonzero(np.diff(rows) != 1) + 1) if len(rows) else []
        spans = [slice(indptr[r[0]], indptr[r[-1] + 1]) for r in runs]
        size = np.diff(indptr)[rows]
        m = sp.csr_matrix((np.concatenate([node["data"][s] for s in spans]),
                           np.concatenate([node["indices"][s] for s in spans]),
                           np.concatenate([[0], np.cumsum(size)])), shape=(len(rows), len(genes)))
        return m, genes

    def embeddings(self, rows) -> dict[str, np.ndarray]:
        out = {}
        for name, node in self.f.get("reductions", {}).items():
            e = node.get("cell.embeddings")
            if e is not None and e.ndim == 2 and e.shape[1] == self.n and e.shape[0] >= 2:      # dims × cells
                out[name] = e[: min(e.shape[0], 50), :][:, rows].T.astype(np.float32)
        return out


class H5SeuratAdapter:
    name = "h5seurat"
    version = "1"

    def detect(self, path: Path) -> bool:
        p = Path(path)
        return p.is_file() and p.suffix.lower() == ".h5seurat"

    def read(self, path: Path, options) -> RawTable:
        try:
            import h5py
        except ImportError:
            raise AdapterError("reading .h5Seurat needs h5py (pip install 'metaatlas[omics]')") from None
        path = Path(path)
        try:
            handle = h5py.File(path, "r")
        except OSError as e:
            raise AdapterError(f"{path.name}: damaged or incomplete ({e})") from e
        with handle:
            return self._read(SeuratFile(handle, path.name), options)

    def _read(self, s: SeuratFile, options) -> RawTable:
        notes, have = [], s.columns()
        rows = np.arange(s.n)
        if options.get("where"):
            where = options["where"]
            table = pd.DataFrame({c: s.column(c) for c in where if c in have}) if isinstance(where, dict) else None
            if table is not None and (missing := [c for c in where if c not in have]):
                s.column(missing[0])                        # says which columns there are
            rows = np.flatnonzero(select(table, where, s.label))
            notes.append(f"{len(rows)} of the file's {s.n} cells, where " +
                         " and ".join(f"{k} = {v}" for k, v in where.items()))
        else:
            for c in (c for c in have if c.lower() in SAMPLE_COLUMNS):
                if (k := s.column(c).nunique()) > 1:
                    notes.append(f"the file holds {k} different values of {c}; choose this dataset's with where=…")
                    break
        objects = options.get("objects", "cells")
        names = [n for n in np.array(_text(s.f["cell.names"][()]), dtype=object)[rows]]
        frame = pd.DataFrame({"barcode": names})
        cols = {"barcode": Column("feature", objects, stat="barcode", kind="other",
                                  description="the cell's name in the Seurat object")}

        def take(name):
            return s.column(name).iloc[rows].reset_index(drop=True)

        ct = options.get("cell_type") or next((c for c in TYPE_COLUMNS if c in have), None)
        if ct and ct != "none":
            t = take(ct).astype(object)
            frame["_cell_type"] = t.where(t.notna(), None)
            cols["_cell_type"] = Column("cell_type", objects, description=f"meta.data['{ct}']")
        else:
            notes.append("no cell types" + ("" if ct else f" (give a column with cell_type=…: {', '.join(have)})"))
        # the CELLxGENE term belongs to its own cell_type column, not to another annotation
        cl = options.get("cell_type_cl") or ("cell_type_ontology_term_id" if ct == "cell_type"
                                             and "cell_type_ontology_term_id" in have else None)
        if cl:
            c = take(cl).astype(object)
            frame["_cell_type_cl"] = c.where(c.notna(), None)
            cols["_cell_type_cl"] = Column("cell_type_cl", objects)
        if options.get("confidence"):
            frame["_confidence"] = pd.to_numeric(take(options["confidence"]), errors="coerce")
            cols["_confidence"] = Column("confidence", objects)
        assay = options.get("assay") or (_attr(s.f, "active.assay") or ["RNA"])[0]
        for column, q in ((f"nCount_{assay}", "total_counts"), (f"nFeature_{assay}", "n_genes"),
                          ("percent.mt", "pct_counts_mt")):
            if column in have:
                frame[f"qc:{q}"] = pd.to_numeric(take(column), errors="coerce")
                cols[f"qc:{q}"] = Column("feature", objects, stat=q, kind="qc", description=f"meta.data['{column}']")
        matrix, genes = s.counts(assay, rows)
        if matrix.nnz and np.mod(matrix.data, 1).any():
            notes.append("the counts are not whole numbers (corrected for ambient RNA, perhaps): stored as they are")
        add_genes(frame, cols, matrix, genes, options.get("genes"), notes)
        raw = RawTable(frame, cols, objects, None, source=f"h5seurat:{ct or 'none'}", notes=notes)
        raw.expression = {"matrix": matrix, "cell_ids": names, "embeddings": s.embeddings(rows),
                          "features": pd.DataFrame({"id": genes, "name": genes, "type": GENE_TYPE}),
                          "meta": {"file": s.label, "assay": assay}}
        return raw
