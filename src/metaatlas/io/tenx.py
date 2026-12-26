"""Single-cell and single-nucleus count matrices as Cell Ranger writes them: the `10x-matrix` format.

Reads, detected in this order:
- a .zip of the three Matrix Market files (how KPMP distributes each donor's matrix);
- a folder with those files, gzipped or not. A prefix or suffix on the names is accepted when all
  three share it (`barcodes-v2.tsv.gz`, `GSM123_matrix.mtx.gz`), and so is `genes.tsv`;
- a 10x `.h5` matrix.

One object per barcode, with `total_counts`, `n_genes` and `pct_counts_mt` as QC features. The
file has no positions and no cell types: give published ones with option `labels`
(`metaatlas.io.labels`), or type the cells afterwards (docs/cell-typing.md).

Only genes are kept. A multiome matrix also has about 200,000 ATAC peaks, which are left out with
a note. The barcodes are the ones Cell Ranger called as cells. In KPMP's single-cell files many of
them are damaged cells, with more than half of their counts mitochondrial. Options `min_genes` and
`max_pct_mt` leave such barcodes out; nothing is left out unless asked.

Other options: `labels`, `genes` (copied as `rna: <gene> counts`), `objects` (default `cells`),
`matrix` (which one, if there are several: the name of its matrix file).
"""
from __future__ import annotations

import re
from pathlib import Path, PurePosixPath

import numpy as np
import pandas as pd

from . import AdapterError, Column, RawTable
from .archives import members, unpacked
from .labels import read_labels
from .xenium import GENE_TYPE, read_10x_matrix, read_mex

PART = re.compile(r"^(?P<pre>.*?)(?P<part>matrix|features|genes|barcodes)(?P<suf>[^.]*)\.(?:mtx|tsv)(?:\.gz)?$")


def find_matrices(names) -> dict[str, dict[str, str]]:
    """Complete sets of matrix, features and barcodes among file names: matrix file -> the set."""
    sets: dict[tuple, dict[str, str]] = {}
    for n in names:
        p = PurePosixPath(n)
        if (m := PART.match(p.name)):
            part = "features" if m["part"] == "genes" else m["part"]
            sets.setdefault((str(p.parent), m["pre"], m["suf"]), {})[part] = n
    return {s["matrix"]: s for _, s in sorted(sets.items()) if len(s) == 3}


def _names(path: Path, strict=False) -> list[str]:
    return [f.name for f in path.iterdir() if f.is_file()] if path.is_dir() else members(path, strict)


def _is_10x_h5(path: Path) -> bool:
    if path.suffix.lower() != ".h5" or not path.is_file():
        return False
    try:
        import h5py
        with h5py.File(path, "r") as f:
            return "matrix/features/feature_type" in f and "matrix/barcodes" in f
    except (ImportError, OSError):
        return False


def cell_qc(matrix, names) -> dict[str, np.ndarray]:
    """Counts, genes and the mitochondrial share (%) of each cell of a cells × genes matrix."""
    total = np.asarray(matrix.sum(1)).ravel()
    mt = np.flatnonzero([str(n).upper().startswith("MT-") for n in names])
    out = {"total_counts": total, "n_genes": np.asarray((matrix > 0).sum(1)).ravel()}
    if len(mt):
        share = np.full(len(total), np.nan)
        np.divide(100.0 * np.asarray(matrix[:, mt].sum(1)).ravel(), total, out=share, where=total > 0)
        out["pct_counts_mt"] = share
    return out


def add_genes(frame, cols, matrix, names, option, notes):
    """Copy the genes of option `genes` into the table. A gene that is not measured is left out."""
    genes = [g.strip() for g in option.split(";") if g.strip()] if isinstance(option, str) else option or []
    first = {n: j for j, n in reversed(list(enumerate(names)))}
    for g in genes:
        if g not in first:
            notes.append(f"gene {g!r} is not in this matrix (left out, not 0)")
            continue
        frame[f"expr:{g}"] = np.asarray(matrix[:, [first[g]]].todense()).ravel()
        cols[f"expr:{g}"] = Column("feature", "rna", stat=f"{g} counts", kind="expression")


def _filter(matrix, barcodes, qc, options, label, notes):
    """Leave out barcodes by options `min_genes` and `max_pct_mt`. Without them, note a matrix
    with many damaged cells."""
    low, high = options.get("min_genes"), options.get("max_pct_mt")
    if high is not None and "pct_counts_mt" not in qc.columns:
        raise AdapterError(f"{label}: max_pct_mt needs mitochondrial genes (MT-…), and the matrix has none")
    if low is None and high is None:
        if "pct_counts_mt" in qc.columns and (share := float((qc["pct_counts_mt"] > 50).mean())) > 0.2:
            notes.append(f"{share:.0%} of barcodes have more than half of their counts from mitochondrial genes, a sign of "
                         "damaged cells (leave them out with min_genes=… and max_pct_mt=…)")
        return matrix, barcodes, qc
    keep = np.ones(len(qc), bool)
    if low is not None:
        keep &= qc["n_genes"].to_numpy() >= float(low)
    if high is not None:
        keep &= qc["pct_counts_mt"].to_numpy() <= float(high)      # no counts at all: NaN, left out
    if not keep.any():
        raise AdapterError(f"{label}: no barcode passes min_genes={low}, max_pct_mt={high}")
    notes.append(f"{int(keep.sum())} of {len(keep)} barcodes kept (min_genes={low}, max_pct_mt={high})")
    rows = np.flatnonzero(keep)
    return matrix[rows], [barcodes[i] for i in rows], qc.iloc[rows].reset_index(drop=True)


class TenxMatrixAdapter:
    name = "10x-matrix"
    version = "1"

    def detect(self, path: Path) -> bool:
        p = Path(path)
        return bool(find_matrices(_names(p))) or _is_10x_h5(p)

    def read(self, path: Path, options) -> RawTable:
        path = Path(path)
        if path.is_file() and path.suffix.lower() == ".h5":
            matrix, feats, barcodes = read_10x_matrix(path, path.parent / "-", path.name)
        else:
            sets = find_matrices(_names(path, strict=True))
            if options.get("matrix"):
                sets = {k: v for k, v in sets.items() if k == options["matrix"]}
            if len(sets) != 1:
                raise AdapterError(f"{path.name}: " + (f"several matrices; choose one with matrix=… ({', '.join(sets)})"
                                                       if sets else "no matrix.mtx, features.tsv and barcodes.tsv"))
            files = next(iter(sets.values()))
            with unpacked(path, set(files.values()).__contains__) as folder:
                matrix, feats, barcodes = read_mex(*(folder / files[k] for k in ("matrix", "features", "barcodes")),
                                                   path.name)
        notes = []
        gene = feats["type"].to_numpy() == GENE_TYPE
        if not gene.any():
            raise AdapterError(f"{path.name}: no {GENE_TYPE} features")
        if not gene.all():
            other = feats.loc[~gene, "type"].value_counts()
            notes.append("left out: " + ", ".join(f"{n} {t}" for t, n in other.items()))
            matrix, feats = matrix[:, np.flatnonzero(gene)], feats[gene].reset_index(drop=True)
        objects = options.get("objects", "cells")
        qc = pd.DataFrame(cell_qc(matrix, feats["name"]))
        matrix, barcodes, qc = _filter(matrix, barcodes, qc, options, path.name, notes)
        frame = pd.DataFrame({"barcode": barcodes})
        if frame["barcode"].duplicated().any():
            raise AdapterError(f"{path.name}: barcodes are not unique")
        cols = {"barcode": Column("feature", objects, stat="barcode", kind="other", description="10x barcode")}
        for q in qc.columns:
            frame[f"qc:{q}"] = qc[q].to_numpy()
            cols[f"qc:{q}"] = Column("feature", objects, stat=q, kind="qc")
        source = "none"
        if options.get("labels"):
            frame["_cell_type"], source, note = read_labels(options["labels"], barcodes)
            cols["_cell_type"] = Column("cell_type", objects, description=f"published labels, {source}")
            notes.append(note)
        else:
            notes.append("no cell types in a 10x matrix (give published ones with labels=…, or run a typing pipeline)")
        add_genes(frame, cols, matrix, feats["name"], options.get("genes"), notes)
        raw = RawTable(frame, cols, objects, None, source=f"10x-matrix:{source}", notes=notes)
        raw.expression = {"matrix": matrix, "features": feats, "cell_ids": barcodes, "meta": {"file": path.name}}
        return raw
