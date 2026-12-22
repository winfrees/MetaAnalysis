"""Feature spaces per technology (E4.1): what an analysis reduces and clusters, and the values
its marker rules read.

| Space | Features | Normalisation |
|---|---|---|
| `rna` (snRNA-seq, scRNA-seq, Visium spots) | counts from the expression store, genes shared by every dataset | log1p(CP10k); highly variable genes per dataset |
| `xenium` | panel genes; across v1 and 5K the **shared genes** | log1p(counts per 100 µm² of cell) or CP10k (`normalise`); cells with fewer than `min_counts` transcripts left out |
| `imaging` | object features: marker intensities matched by **HGNC target** (so panels from different sites line up), optionally morphology (`volume_um3`, `area_um2`) | arcsinh(x / cofactor) for intensities, log for sizes; then, per level of `scale_by` (default the site), centred on the median and divided by the spread between the median and the 99th percentile |

Imaging markers: by default every marker with an HGNC target measured in **every** selected
dataset (one column per target: a second channel for the same target, such as another clone, is
averaged in). A marker on some panels only is left out and listed (`excluded`), never imputed.
`features.markers` names them instead (by symbol). Comparability across panels is assumed unless
`features.comparability: records`: then only markers with an accepted marker comparability
record (E4.17, `comparability.py`) covering every site of the analysis are pooled; the others are
left out and listed ("no accepted comparability record").

`Space.feature(name)` gives a cell's value for a marker rule: log CP10k (RNA), the space's
normalised value (Xenium), or the scaled value (imaging, in units of each site's spread; the
rule thresholds are in those units).
"""
from __future__ import annotations

from dataclasses import dataclass, field

import numpy as np
import pandas as pd
import scipy.sparse as sp

from . import methods as M

RNA_MODALITIES = {"snrnaseq", "scrnaseq", "visium"}
IMAGING_MODALITIES = {"3d-cytometry", "multiplex-if", "codex", "imc"}
MORPHOLOGY = ("volume_um3", "area_um2")
AREA_UNIT = 100.0                    # counts per 100 µm²


def space_of(modalities, asked="auto") -> str:
    mods = set(modalities)
    if asked != "auto":
        return asked
    if mods <= IMAGING_MODALITIES:
        return "imaging"
    if mods == {"xenium"}:
        return "xenium"
    if mods & IMAGING_MODALITIES:
        raise ValueError(f"imaging and sequencing datasets in one analysis ({sorted(mods)}): analyse each "
                         "technology on its own and relate them through the integrated deliverables")
    return "rna"


@dataclass
class Space:
    kind: str
    names: list[str]
    values: object                    # cells × features: sparse (rna, xenium) or dense (imaging)
    excluded: list[dict] = field(default_factory=list)
    settings: dict = field(default_factory=dict)
    counts: object = None             # raw counts (cells × features), kept only for scVI

    @property
    def dense(self) -> bool:
        return not sp.issparse(self.values)

    def variable(self, rows, batches, n) -> np.ndarray:
        """Features to reduce: the `n` most variable genes (RNA, Xenium; all of a smaller panel),
        or every feature (imaging)."""
        if self.dense:
            return np.arange(len(self.names))
        return M.hvg(self.values[rows] if rows is not None else self.values, batches, n)

    def matrix(self, cols, rows=None, scale=True) -> np.ndarray:
        """The matrix PCA takes: z-scored (sequencing, unless `scale` is false: then centred
        only), or centred (imaging, already robust-scaled per marker)."""
        X = self.values if rows is None else self.values[rows]
        X = X[:, cols]
        if not self.dense and scale:
            return M.scale(X)
        X = X.toarray() if sp.issparse(X) else np.asarray(X, float)
        return X - X.mean(0)

    def feature(self, name) -> np.ndarray:
        if name not in self._index:
            return np.full(self.values.shape[0], np.nan)
        j = self._index[name]
        col = self.values[:, j]
        return np.asarray(col.todense()).ravel() if sp.issparse(col) else np.asarray(col, float)

    @property
    def _index(self):
        if not hasattr(self, "_idx"):
            self._idx = {g: j for j, g in enumerate(self.names)}
        return self._idx

    def markers(self, labels, top=10) -> pd.DataFrame:
        if not self.dense:
            return M.markers(self.values, labels, self.names, top=top)
        X = np.asarray(self.values, float)
        labels = np.asarray(labels)
        rows = []
        for c in sorted(set(labels.tolist())):
            m = labels == c
            if m.all() or not m.any():
                continue
            lin, lout = X[m].mean(0), X[~m].mean(0)
            fin, fout = (X[m] > 0.5).mean(0), (X[~m] > 0.5).mean(0)
            d = lin - lout
            for j in np.argsort(-d, kind="stable")[:top]:
                rows.append({"cluster": c, "gene": self.names[j], "log2_fold": float(d[j]), "mean_in": float(lin[j]),
                             "mean_out": float(lout[j]), "fraction_in": float(fin[j]),
                             "fraction_out": float(fout[j])})
        return pd.DataFrame(rows, columns=["cluster", "gene", "log2_fold", "mean_in", "mean_out", "fraction_in",
                                           "fraction_out"])


def log_per_area(counts, area, unit=AREA_UNIT) -> sp.csr_matrix:
    """log1p(count / area × unit), cells × genes (sparse); a cell with no area stays 0."""
    X = sp.csr_matrix(counts, dtype=float)
    a = np.asarray(area, float)
    inv = np.divide(unit, a, out=np.zeros_like(a), where=np.isfinite(a) & (a > 0))
    out = sp.diags(inv) @ X
    out.data = np.log1p(out.data)
    return out.tocsr()


def robust_scale(Y, groups) -> np.ndarray:
    """Per group and column: (y − median) / (q99 − median); a column with no spread stays centred."""
    Y = np.asarray(Y, float).copy()
    groups = np.asarray(groups)
    for g in sorted(set(groups.tolist())):
        m = groups == g
        med = np.nanmedian(Y[m], 0)
        hi = np.nanquantile(Y[m], 0.99, axis=0)
        spread = hi - med
        Y[m] = np.divide(Y[m] - med, spread, out=Y[m] - med, where=spread > 0)
    return Y


def imaging_columns(dictionaries: dict, stat="mean", objects=None, markers=(), allowed=None) -> tuple[dict, list[dict]]:
    """{symbol: {dataset: [columns]}} for the markers to use, and the excluded ones with why.
    `dictionaries`: dataset -> the object store's data dictionary; `allowed`: the markers with an
    accepted comparability record (None: every marker is taken as comparable)."""
    found: dict[str, dict[str, list[str]]] = {}
    for d, dic in dictionaries.items():
        rows = dic[(dic["kind"] == "intensity") & (dic["stat"] == stat)]
        if objects is not None:
            rows = rows[rows["objects"] == objects]
        for _, r in rows.iterrows():
            if not isinstance(r["target_hgnc"], str) or not r["target_hgnc"]:
                continue                     # a stain (DAPI) or a channel with no target
            found.setdefault(str(r["marker"]), {}).setdefault(d, []).append(r["column"])
    ds = sorted(dictionaries)
    excluded = []
    if markers:
        missing = [m for m in markers if m not in found or set(found[m]) != set(ds)]
        if missing:
            raise ValueError(f"markers not measured in every dataset: {missing}")
        if allowed is not None and set(markers) - set(allowed):
            raise ValueError(f"markers without an accepted comparability record: {sorted(set(markers) - set(allowed))}")
        use = list(markers)
    else:
        use = sorted(m for m, by in found.items() if set(by) == set(ds))
        for m, by in sorted(found.items()):
            if m not in use:
                excluded.append({"feature": m, "reason": "not on every panel", "datasets": sorted(by)})
        if allowed is not None:
            for m in [m for m in use if m not in allowed]:
                excluded.append({"feature": m, "reason": "no accepted comparability record", "datasets": ds})
            use = [m for m in use if m in allowed]
    return {m: found[m] for m in use}, excluded


def imaging_space(tables: list[pd.DataFrame], dictionaries: dict, cells: pd.DataFrame, f, allowed=None) -> Space:
    """`tables`: the object tables in the order of `cells`' datasets; `f`: the spec's features;
    `allowed`: the markers comparability records allow (None: all)."""
    cols, excluded = imaging_columns(dictionaries, f.stat, f.objects, f.markers, allowed)
    if not cols:
        raise ValueError("no marker with an HGNC target is measured in every dataset")
    names = list(cols)
    blocks = []
    for t in tables:
        d = str(t["dataset_id"].iloc[0]) if len(t) else None
        b = np.column_stack([t[cols[m][d]].to_numpy(float).mean(1) for m in names])
        blocks.append(b)
    inten = np.vstack(blocks)
    cof = np.array([float(f.cofactor.get(m, f.cofactor.get("*", 150.0))) if isinstance(f.cofactor, dict)
                    else float(f.cofactor) for m in names])
    Y = np.arcsinh(inten / cof)
    for m in f.morphology:
        v = np.concatenate([t[m].to_numpy(float) if m in t.columns else np.full(len(t), np.nan) for t in tables])
        if np.isnan(v).all():
            raise ValueError(f"morphology {m!r}: not measured")
        Y = np.column_stack([Y, np.log(np.where(v > 0, v, np.nan))])
        names.append(m)
    bad = np.isnan(Y).any(1)
    if bad.any():
        Y[bad] = np.nan_to_num(Y[bad], nan=float(np.nanmedian(Y)))
    groups = cells[f.scale_by].astype(str).to_numpy() if f.scale_by != "none" else np.zeros(len(cells))
    Z = robust_scale(Y, groups)
    return Space("imaging", names, Z, excluded,
                 {"stat": f.stat, "cofactor": cof.tolist(), "scale_by": f.scale_by,
                  "columns": {m: cols[m] for m in cols}, "cells_with_missing": int(bad.sum())})
