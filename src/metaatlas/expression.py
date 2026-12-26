"""The expression store (extension E1, task E1.3): count matrices kept beside the object tables.

The object table is for per-object values that models and plots use. A full count matrix
does not belong there: 5,000 genes for 10⁶ cells of a Xenium Prime 5K section, or an
snRNA-seq matrix. So adapters that read counts (Xenium, AnnData) hand them over, and ingest
writes them here, one folder per dataset:

    <store>/expression/<dataset>/counts.zarr   sparse CSC (cells × features; columns = features), so a
                                               few genes are read without the rest
    <store>/expression/<dataset>/features.parquet   id, name (symbol), type ("Gene Expression", controls …)
    <store>/expression/<dataset>/cells.parquet      the object table's row order (cell ids)
    <store>/expression/<dataset>/meta.json          shape, totals, the bundle's metadata
    <store>/expression/<dataset>/embedding_<name>.npy   an embedding from the file (UMAP, PCA …), cells × dims (E2.1)

**A gene that a dataset does not measure is missing (NA), never 0** (E1.13). `genes()` gives
NaN columns for such genes, and `pseudobulk()` leaves those sums missing and counts only the
cells of datasets that measure each gene.

Works with Zarr 2 and 3.
"""
from __future__ import annotations

import json
import shutil
import uuid
from pathlib import Path

import numpy as np
import pandas as pd

GENE_TYPE = "Gene Expression"


def _create(group, name, data, chunk=1_000_000):
    data = np.asarray(data)
    chunks = (max(1, min(len(data), chunk)),) if data.ndim == 1 and len(data) else None
    for method in ("create_array", "create_dataset"):
        f = getattr(group, method, None)
        if f is None:
            continue
        try:
            return f(name, data=data, chunks=chunks) if chunks else f(name, data=data)
        except TypeError:
            continue
    group[name] = data
    return group[name]


def _zarr():
    try:
        import zarr
    except ImportError:
        raise ImportError("the expression store needs zarr (pip install 'metaatlas[omics]')") from None
    return zarr


class ExpressionStore:
    def __init__(self, root):
        self.root = Path(root)

    @classmethod
    def of(cls, catalog):
        if catalog.store_dir is None:
            raise ValueError("the catalogue has no store folder")
        return cls(Path(catalog.store_dir) / "expression")

    def folder(self, dataset):
        """The dataset's counts. A table made by a cell-typing pipeline has the ingested table's
        cells, so it has no counts of its own: the ingested ones are read."""
        own = self.root / dataset
        typed = self.root.parent / "objects" / dataset / "meta.json"
        if own.exists() or self.root.parent.parent.name != "pipelines" or not typed.exists():
            return own
        made_from = json.loads(typed.read_text(encoding="utf-8")).get("typed_from")
        if not made_from:
            return own
        store = self.root.parent.parent.parent
        now = json.loads((store / "objects" / dataset / "meta.json").read_text(encoding="utf-8"))["ingest_key"]
        if now != made_from:
            raise ValueError(f"{dataset} was ingested again after {self.root.parent.name} typed it: run the pipeline again")
        return store / "expression" / dataset

    def datasets(self):
        return sorted(p.name for p in self.root.iterdir() if (p / "meta.json").exists()) if self.root.exists() else []

    def has(self, dataset):
        return (self.folder(dataset) / "meta.json").exists()

    # ---- writing ---------------------------------------------------------------------------

    def write(self, dataset, matrix, features: pd.DataFrame, cell_ids, meta=None, embeddings=None):
        """Write one dataset's counts (cells × features, rows in the object table's order) and
        any embeddings (name -> cells × dims), atomically (a temporary folder moved into place)."""
        import scipy.sparse as sp
        zarr = _zarr()
        m = sp.csc_matrix(matrix)
        if m.shape != (len(cell_ids), len(features)):
            raise ValueError(f"{dataset}: matrix {m.shape} vs {len(cell_ids)} cells × {len(features)} features")
        self.root.mkdir(parents=True, exist_ok=True)
        tmp = self.root / f".tmp-{dataset}-{uuid.uuid4().hex[:8]}"
        tmp.mkdir()
        g = zarr.open_group(str(tmp / "counts.zarr"), mode="w")
        dtype = np.int32 if np.issubdtype(m.dtype, np.integer) or np.all(np.mod(m.data, 1) == 0) else np.float32
        _create(g, "data", m.data.astype(dtype))
        _create(g, "indices", m.indices.astype(np.int32))
        _create(g, "indptr", m.indptr.astype(np.int64))
        feats = features.reset_index(drop=True)[["id", "name", "type"]].astype(str)
        feats["name"] = _unique_names(feats)
        feats.to_parquet(tmp / "features.parquet", index=False)
        pd.DataFrame({"cell_id": [str(c) for c in cell_ids]}).to_parquet(tmp / "cells.parquet", index=False)
        names = []
        for name, arr in (embeddings or {}).items():
            arr = np.asarray(arr, np.float32)
            if arr.shape[0] != len(cell_ids):
                raise ValueError(f"{dataset}: embedding {name!r} has {arr.shape[0]} rows for {len(cell_ids)} cells")
            safe = "".join(ch if ch.isalnum() or ch in "-_" else "_" for ch in str(name))
            np.save(tmp / f"embedding_{safe}.npy", arr)
            names.append(safe)
        is_gene = feats["type"].to_numpy() == GENE_TYPE
        col_sums = np.asarray(m.sum(0)).ravel()
        info = {"dataset": dataset, "shape": [int(m.shape[0]), int(m.shape[1])], "nnz": int(m.nnz),
                "genes": int(is_gene.sum()), "gene_total": float(col_sums[is_gene].sum()),
                "total": float(col_sums.sum()), "meta": meta or {}, "embeddings": sorted(names)}
        info["sha256"] = _digest(tmp)
        (tmp / "meta.json").write_text(json.dumps(info, indent=1, default=str) + "\n", encoding="utf-8")
        target = self.root / dataset
        if target.exists():
            shutil.rmtree(target)
        tmp.rename(target)
        return info

    def remove(self, dataset):
        if (self.root / dataset).exists():
            shutil.rmtree(self.root / dataset)

    # ---- reading ---------------------------------------------------------------------------

    def meta(self, dataset) -> dict:
        p = self.folder(dataset) / "meta.json"
        if not p.exists():
            raise KeyError(f"no counts for dataset {dataset!r} in the expression store")
        return json.loads(p.read_text(encoding="utf-8"))

    def digest(self, dataset) -> str:
        """The SHA-256 of a dataset's counts, features and cell ids (recorded when written;
        computed here for counts stored before E4.0 recorded it)."""
        m = self.meta(dataset)
        return m.get("sha256") or _digest(self.folder(dataset))

    def features(self, dataset) -> pd.DataFrame:
        self.meta(dataset)
        return pd.read_parquet(self.folder(dataset) / "features.parquet")

    def cell_ids(self, dataset) -> list[str]:
        return pd.read_parquet(self.folder(dataset) / "cells.parquet")["cell_id"].tolist()

    def _group(self, dataset):
        return _zarr().open_group(str(self.folder(dataset) / "counts.zarr"), mode="r")

    def matrix(self, dataset):
        """The whole matrix (cells × features, CSC)."""
        import scipy.sparse as sp
        g = self._group(dataset)
        shape = tuple(self.meta(dataset)["shape"])
        return sp.csc_matrix((g["data"][:], g["indices"][:], g["indptr"][:]), shape=shape)

    def genes(self, dataset, genes) -> pd.DataFrame:
        """Cells × the given genes (by symbol), reading only those columns. A gene the dataset
        does not measure is a column of NaN (missing), not 0."""
        feats = self.features(dataset)
        g = self._group(dataset)
        n = self.meta(dataset)["shape"][0]
        indptr = g["indptr"][:]
        name_to_col = {nm: i for i, nm in enumerate(feats["name"]) if feats["type"].iat[i] == GENE_TYPE}
        out = {}
        for gene in genes:
            j = name_to_col.get(gene)
            if j is None:
                out[gene] = np.full(n, np.nan)
                continue
            a, b = int(indptr[j]), int(indptr[j + 1])
            col = np.zeros(n)
            if b > a:
                col[g["indices"][a:b]] = g["data"][a:b]
            out[gene] = col
        return pd.DataFrame(out)

    def embeddings(self, dataset) -> list[str]:
        return list(self.meta(dataset).get("embeddings", []))

    def embedding(self, dataset, name) -> np.ndarray:
        """cells × dims, in the object table's order."""
        if name not in self.embeddings(dataset):
            raise KeyError(f"{dataset} has no embedding {name!r} (it has: {', '.join(self.embeddings(dataset)) or 'none'})")
        return np.load(self.folder(dataset) / f"embedding_{name}.npy")

    def library_sizes(self, dataset) -> np.ndarray:
        """Per cell, the total counts over its genes (for normalised values: log1p CP10k)."""
        m = self.matrix(dataset).tocsr()
        is_gene = self.features(dataset)["type"].to_numpy() == GENE_TYPE
        return np.asarray(m[:, np.flatnonzero(is_gene)].sum(1)).ravel()

    def measured(self, dataset) -> set[str]:
        f = self.features(dataset)
        return set(f.loc[f["type"] == GENE_TYPE, "name"])

    def pseudobulk(self, cells: pd.DataFrame, genes=None) -> pd.DataFrame:
        """Counts summed per unit × cell type × gene (E1.6's input).

        cells: rows (dataset_id, row, unit, cell_type), `row` being the cell's position in its
        dataset's object table. Returns long rows: unit, cell_type, gene, counts, n_cells,
        library_size, datasets. For each gene only datasets that measure it contribute.
        `counts` is NaN when none of the unit's datasets measure the gene, so a gene off a
        panel is missing, never 0. `library_size` is the total gene counts of those cells
        (all measured genes)."""
        import scipy.sparse as sp
        parts = []
        for ds, part in cells.groupby("dataset_id", sort=True):
            m = self.matrix(ds).tocsr()
            feats = self.features(ds)
            is_gene = feats["type"].to_numpy() == GENE_TYPE
            names = feats["name"].to_numpy()
            keep = np.flatnonzero(is_gene if genes is None else (is_gene & np.isin(names, list(genes))))
            rows = part["row"].to_numpy(int)
            keys = part[["unit", "cell_type"]].astype(str).agg("\x1f".join, axis=1).to_numpy()
            uk, inv = np.unique(keys, return_inverse=True)
            ind = sp.csr_matrix((np.ones(len(rows)), (inv, rows)), shape=(len(uk), m.shape[0]))
            sums = ind @ m[:, keep]
            lib = np.asarray((ind @ m[:, np.flatnonzero(is_gene)]).sum(1)).ravel()
            n_cells = np.bincount(inv, minlength=len(uk))
            dense = np.asarray(sums.todense())
            for i, k in enumerate(uk):
                unit, ctype = k.split("\x1f")
                parts.append(pd.DataFrame({"unit": unit, "cell_type": ctype, "gene": names[keep],
                                           "counts": dense[i], "n_cells": n_cells[i], "library_size": lib[i],
                                           "dataset": ds}))
        if not parts:
            return pd.DataFrame(columns=["unit", "cell_type", "gene", "counts", "n_cells", "library_size", "datasets"])
        long = pd.concat(parts, ignore_index=True)
        out = (long.groupby(["unit", "cell_type", "gene"], sort=True)
               .agg(counts=("counts", "sum"), n_cells=("n_cells", "sum"), library_size=("library_size", "sum"),
                    datasets=("dataset", "nunique")).reset_index())
        # genes a unit's datasets never measure: present as missing rows when asked for
        if genes is not None:
            grid = pd.MultiIndex.from_product([sorted(cells["unit"].astype(str).unique()),
                                               sorted(cells["cell_type"].astype(str).unique()), sorted(set(genes))],
                                              names=["unit", "cell_type", "gene"])
            present = cells.astype({"unit": str, "cell_type": str}).groupby(["unit", "cell_type"]).size()
            out = out.set_index(["unit", "cell_type", "gene"]).reindex(grid).reset_index()
            out = out[[(u, c) in present.index for u, c in zip(out["unit"], out["cell_type"], strict=True)]]
            out["datasets"] = out["datasets"].fillna(0).astype(int)
        return out.reset_index(drop=True)


def _unique_names(feats) -> list[str]:
    """Gene names with repeats told apart as Seurat does: TBCE, TBCE.1. About ten symbols of a human
    genome annotation belong to two Ensembl genes, which must not be read or summed as one."""
    gene = feats["type"].to_numpy() == GENE_TYPE
    names = feats["name"].tolist()
    taken, seen = {n for n, g in zip(names, gene, strict=True) if g}, set()
    for i in np.flatnonzero(gene):
        base, name, k = names[i], names[i], 0
        while name in seen or (k and name in taken):
            k += 1
            name = f"{base}.{k}"
        seen.add(name)
        names[i] = name
    return names


def _digest(folder) -> str:
    """SHA-256 over the stored arrays (data, indices, indptr, chunk by chunk) and the feature and
    cell tables, so equal counts give equal digests whatever the zarr chunking."""
    import hashlib

    import zarr
    h = hashlib.sha256()
    g = zarr.open_group(str(Path(folder) / "counts.zarr"), mode="r")
    for name in ("data", "indices", "indptr"):
        a = g[name]
        step = max(1, 1 << 22)
        h.update(f"{name}:{a.dtype}:{a.shape[0]}".encode())
        for i in range(0, a.shape[0], step):
            h.update(np.ascontiguousarray(a[i: i + step]).tobytes())
    for tab in ("features.parquet", "cells.parquet"):
        df = pd.read_parquet(Path(folder) / tab)
        h.update(df.to_csv(index=False).encode())
    return h.hexdigest()

