"""Published cell types for files that come without any: a table of barcode and type.

Option `labels` of the single-cell readers is a table's path, or

    {"file": "GSE183276_metadata.txt.gz",          # .csv, .tsv or .txt, gzipped or not
     "column": "subclass.l1",                      # the types; default: cell_type, celltype, … (as for AnnData)
     "cell": "barcode",                            # the barcodes; default: the first column
     "where": {"specimen": "S-1908-009740"}}       # the rows of this dataset, when the table holds several

Cells are matched on the 16-base (or longer) barcode inside each name, because every tool adds its
own prefix and suffix (`AAACCCAAGCCATTGT-1`, `KPMP_S-1908-009740_AAACCCAAGCCATTGT`).
"""
from __future__ import annotations

import re
from pathlib import Path

import pandas as pd

from . import AdapterError

BARCODE = re.compile(r"[ACGT]{14,}")


def barcodes_of(names) -> pd.Series:
    """The base sequence in each cell name; the name itself where there is none."""
    def one(name):
        found = BARCODE.findall(str(name))
        return found[-1] if found else str(name)
    return pd.Series([one(n) for n in names], dtype=object)


def select(table: pd.DataFrame, where, what) -> pd.Series:
    """Which rows of a table have the given values: {column: value or list of values}."""
    if not isinstance(where, dict):
        raise AdapterError(f"{what}: where is a map of column: value")
    keep = pd.Series(True, index=table.index)
    for col, value in where.items():
        if col not in table.columns:
            raise AdapterError(f"{what}: no column {col!r} (columns: {', '.join(map(str, table.columns))})")
        values = [str(v) for v in (value if isinstance(value, (list, tuple)) else [value])]
        hit = table[col].astype(str).isin(values)
        if not hit.any():
            some = sorted(table[col].dropna().astype(str).unique())
            raise AdapterError(f"{what}: no cell has {col} = {', '.join(values)} "
                               f"(values: {', '.join(some[:10])}{', …' if len(some) > 10 else ''})")
        keep &= hit
    if not keep.any():
        raise AdapterError(f"{what}: no cell has all of {where}")
    return keep


def read_labels(option, cells) -> tuple[list, str, str]:
    """The type of each cell (None where the table has none), the source, and a note."""
    from .omics import TYPE_COLUMNS
    spec = {"file": option} if isinstance(option, (str, Path)) else dict(option)
    unknown = set(spec) - {"file", "column", "cell", "where"}
    if unknown or not spec.get("file"):
        raise AdapterError("labels: a file, or {file, column, cell, where}"
                           + (f"; unknown: {', '.join(sorted(unknown))}" if unknown else ""))
    path = Path(spec["file"])
    if not path.is_file():
        raise AdapterError(f"labels: no file {path}")
    t = pd.read_csv(path, sep="," if ".csv" in path.suffixes else "\t", dtype=str)
    if not isinstance(t.index, pd.RangeIndex):      # R's write.table: the row names have no column name
        t = t.reset_index(names="cell")
    if spec.get("where"):
        t = t[select(t, spec["where"], path.name)]
    column = spec.get("column") or next((c for c in TYPE_COLUMNS if c in t.columns), None)
    cell = spec.get("cell") or t.columns[0]
    for c in (column, cell):
        if c not in t.columns:
            raise AdapterError(f"{path.name}: {'say which column holds the types' if c is None else f'no column {c!r}'}"
                               f" (columns: {', '.join(t.columns)})")
    t = t[t[column].notna()]
    key, mine = barcodes_of(t[cell]), barcodes_of(cells)
    if key.duplicated().any():
        raise AdapterError(f"{path.name}: {int(key.duplicated().sum())} barcodes occur more than once; choose this "
                           "dataset's rows with where")
    if mine.duplicated().any():
        raise AdapterError(f"labels: {int(mine.duplicated().sum())} barcodes occur more than once in the dataset, so a "
                           "barcode does not name one cell")
    found = mine.map(dict(zip(key, t[column], strict=True))).astype(object)
    n = int(found.notna().sum())
    if not n:
        raise AdapterError(f"{path.name}: none of its {len(t)} barcodes are in this dataset")
    note = f"{n} of {len(found)} cells have a type in {path.name}"
    if len(t) > n:
        note += f"; {len(t) - n} of its {len(t)} labelled cells are not in this dataset"
    return found.where(found.notna(), None).tolist(), f"{path.name}#{column}", note
