"""Single-cell and spatial omics (task M2.4): AnnData `.h5ad` and SpatialData stores.

One object per cell (or nucleus, spot). Read from `obs`:
- the cell type: option `cell_type` (default: the first of `cell_type`, `celltype`,
  `cell_type_label`, `annotation`, `subclass.l1`, `leiden`), and its CL term from
  `cell_type_ontology_term_id` (the CELLxGENE schema) or option `cell_type_cl`;
- a confidence (option `confidence`, e.g. a reference-mapping score);
- numeric QC columns (`n_genes_by_counts`, `total_counts`, `pct_counts_mt` …) as QC features.

Gene expression is not copied wholesale (tens of thousands of columns per cell). Option
`genes` (a list of gene symbols, or `;`-separated) adds those genes' values from `X`
(or from layer `layer`) as expression features named `rna: <gene> expression`.

Coordinates: `obsm["spatial"]` (x, y[, z]) when present, in the unit of option
`spatial_unit` (default `um`; Visium full-resolution pixels need `px` and the dataset's
voxel size). SpatialData stores are read without the spatialdata package: the table
element (`tables/<name>`, option `table`, default the only one) is an AnnData in Zarr.

Needs the optional `anndata` package (`pip install "metaatlas[omics]"`).
"""
from __future__ import annotations

from pathlib import Path

import numpy as np
import pandas as pd

from . import AdapterError, Column, RawTable

TYPE_COLUMNS = ("cell_type", "celltype", "cell_type_label", "annotation", "subclass.l1", "leiden")
QC_COLUMNS = ("n_genes", "n_genes_by_counts", "total_counts", "n_counts", "pct_counts_mt",
              "pct_counts_ribo", "doublet_score")


def _anndata():
    try:
        import anndata
    except ImportError as e:
        raise AdapterError('reading AnnData needs the anndata package: pip install "metaatlas[omics]"') from e
    return anndata


def _from_anndata(adata, options, objects, prefix):
    """`prefix:<obs column of the cell type>` becomes the objects' cell_type_source, so label
    mappings (M6) can tell one annotation from another."""
    obs = adata.obs
    frame = pd.DataFrame(index=range(adata.n_obs))
    cols: dict[str, Column] = {}
    frame["obs_name"] = list(map(str, adata.obs_names))
    cols["obs_name"] = Column("feature", objects, stat="obs_name", kind="other",
                              description="the cell's name in the AnnData object")
    ct = options.get("cell_type") or next((c for c in TYPE_COLUMNS if c in obs.columns), None)
    notes = []
    if ct:
        if ct not in obs.columns:
            raise AdapterError(f"no obs column {ct!r}")
        frame["_cell_type"] = obs[ct].astype(object).where(obs[ct].notna(), None).to_numpy()
        cols["_cell_type"] = Column("cell_type", objects, description=f"obs['{ct}']")
    else:
        notes.append("no cell type column in obs (give one with cell_type=…)")
    cl = options.get("cell_type_cl") or ("cell_type_ontology_term_id" if "cell_type_ontology_term_id" in obs.columns else None)
    if cl:
        frame["_cell_type_cl"] = obs[cl].astype(object).to_numpy()
        cols["_cell_type_cl"] = Column("cell_type_cl", objects)
    if options.get("confidence"):
        frame["_confidence"] = pd.to_numeric(obs[options["confidence"]], errors="coerce").to_numpy()
        cols["_confidence"] = Column("confidence", objects)
    for q in QC_COLUMNS:
        if q in obs.columns and pd.api.types.is_numeric_dtype(obs[q]):
            frame[f"qc:{q}"] = obs[q].to_numpy()
            cols[f"qc:{q}"] = Column("feature", objects, stat=q, kind="qc")
    if "spatial" in adata.obsm:
        xy = np.asarray(adata.obsm["spatial"], float)
        unit = options.get("spatial_unit", "um")
        for i, axis in enumerate("xyz"[: xy.shape[1]]):
            frame[f"_spatial_{axis}"] = xy[:, i]
            cols[f"_spatial_{axis}"] = Column("centroid", objects, axis=axis, unit=unit)
    genes = options.get("genes") or []
    if isinstance(genes, str):
        genes = [g.strip() for g in genes.split(";") if g.strip()]
    if genes:
        names = list(map(str, adata.var_names))
        symbols = list(map(str, adata.var["feature_name"])) if "feature_name" in adata.var.columns else names
        X = adata.layers[options["layer"]] if options.get("layer") else adata.X
        for g in genes:
            idx = [i for i, s in enumerate(symbols) if s == g] or [i for i, s in enumerate(names) if s == g]
            if not idx:
                notes.append(f"gene {g!r} is not in var")
                continue
            col = X[:, idx[0]]
            col = np.asarray(col.todense()).ravel() if hasattr(col, "todense") else np.asarray(col).ravel()
            frame[f"expr:{g}"] = col
            cols[f"expr:{g}"] = Column("feature", "rna", stat=f"{g} expression", kind="expression")
    ndim = 3 if "spatial" in adata.obsm and np.asarray(adata.obsm["spatial"]).shape[1] == 3 else \
        (2 if "spatial" in adata.obsm else None)
    raw = RawTable(frame, cols, objects, ndim, source=f"{prefix}:{ct or 'none'}", notes=notes)
    if options.get("expression", True):           # counts for the expression store (E1.3)
        layer = options.get("counts_layer") or ("counts" if "counts" in getattr(adata, "layers", {}) else None)
        X = adata.layers[layer] if layer else adata.X
        if X is not None:
            import scipy.sparse as sp
            m = sp.csr_matrix(X.to_memory() if hasattr(X, "to_memory") else X)
            names = list(map(str, adata.var["feature_name"])) if "feature_name" in adata.var.columns \
                else list(map(str, adata.var_names))
            feats = pd.DataFrame({"id": list(map(str, adata.var_names)), "name": names,
                                  "type": ["Gene Expression"] * len(names)})
            emb = {}
            for key in getattr(adata, "obsm", {}).keys():          # embeddings for the views (E2.1)
                if key == "spatial":
                    continue
                arr = np.asarray(adata.obsm[key])
                if arr.ndim == 2 and arr.shape[0] == adata.n_obs and arr.shape[1] >= 2 and arr.dtype.kind in "fiu":
                    emb[key[2:] if key.startswith("X_") else key] = arr[:, : min(arr.shape[1], 50)].astype(np.float32)
            raw.expression = {"matrix": m, "features": feats, "cell_ids": list(frame["obs_name"]),
                              "meta": {"layer": layer or "X"}, "embeddings": emb}
            if m.nnz and not np.all(np.mod(m.data[: min(m.nnz, 10000)], 1) == 0):
                notes.append(f"{layer or 'X'} holds non-integer values: stored as they are, but they are not counts "
                             "(give counts_layer=… for raw counts)")
    return raw


class AnnDataAdapter:
    name = "anndata"
    version = "4"       # 2: cell_type_source names the obs column; 3: counts to the expression store; 4: embeddings

    def detect(self, path: Path) -> bool:
        return path.is_file() and path.suffix.lower() == ".h5ad"

    def read(self, path: Path, options) -> RawTable:
        adata = _anndata().read_h5ad(path)
        return _from_anndata(adata, options, options.get("objects", "cells"), "anndata")


class SpatialDataAdapter:
    name = "spatialdata"
    version = "4"

    def detect(self, path: Path) -> bool:
        return path.is_dir() and (path / "tables").is_dir() and (path / "zarr.json").exists() \
            or path.is_dir() and (path / "tables").is_dir() and (path / ".zgroup").exists()

    def read(self, path: Path, options) -> RawTable:
        tables = sorted(p.name for p in (path / "tables").iterdir() if p.is_dir())
        name = options.get("table") or (tables[0] if len(tables) == 1 else None)
        if name is None or name not in tables:
            raise AdapterError(f"{path.name}: choose a table with table=… (tables: {', '.join(tables) or 'none'})")
        adata = _anndata().read_zarr(path / "tables" / name)
        raw = _from_anndata(adata, options, options.get("objects", "cells"), f"spatialdata:{name}")
        attrs = adata.uns.get("spatialdata_attrs", {}) if hasattr(adata, "uns") else {}
        if attrs.get("instance_key") and attrs["instance_key"] in adata.obs.columns:
            raw.frame["_instance"] = pd.to_numeric(adata.obs[attrs["instance_key"]]).to_numpy()
            raw.columns["_instance"] = Column("object_id", "")
        return raw
