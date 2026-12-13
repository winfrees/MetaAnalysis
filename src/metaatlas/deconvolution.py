"""Deconvolution results for spot data (extension E2, task E2.5): import, store and mapping.

A deconvolution result gives, per Visium spot (or bulk sample), a value per cell type: a
proportion (rows sum to 1, as RCTD and ENIGMA give) or an abundance (estimated cells, as
cell2location gives). It is named by its **method** and its **reference** (the single-cell
reference it was deconvolved against, e.g. `atlas-snrna@1`), and kept per dataset:

    <store>/deconvolution/<dataset>/<method>@<reference>/values.parquet   barcode + one column per type
    <store>/deconvolution/<dataset>/<method>@<reference>/meta.json        provenance and checks

    from metaatlas.deconvolution import DeconvolutionStore
    ds = DeconvolutionStore.of(catalog)
    ds.import_table(catalog, "D0003-S1-glomerulus-visium", "rctd.csv", method="rctd", reference="atlas-snrna@1")
    p = ds.proportions("D0003-S1-glomerulus-visium", "rctd@atlas-snrna@1")      # rows sum to 1

**Checks at import** (VV-VIZ-04): every value is a finite number ≥ 0; every barcode is a
spot of the dataset's object table (barcodes not in it are an error; spots without a row are
reported); a spot whose values are all 0 is reported and left out of the proportions. The
kind is `proportions` when every row sums to 1 (within 10⁻³), else `abundances`; abundances are
kept as given, and their proportions are each row divided by its total.

**Mapping** onto the atlas hierarchy (`mapping`): a type column maps to the node with its
name; other columns map through a table (`{column: node}`, or `{column: null}` for "not a
cell type", e.g. a background column). A column that maps to nothing is listed as unmapped,
and left out of the proportions at integration, never folded into another type. Coarser
levels are sums over the hierarchy (VV-INT-04).

**Comparing two references** (`reference_agreement`, E2.10): the same spots deconvolved
against two references (e.g. the atlas's snRNA-seq and its scRNA-seq), per type: the mean
proportion under each, the ratio of their totals, and the correlation over spots. Under an
snRNA-seq reference, a type whose nuclei hold a smaller share of its RNA is over-estimated, so
the ratio (snRNA-seq over scRNA-seq) estimates the inverse of that share relative to the other
types (VV-VIZ-10).

**States in spots** (E4.7b): against a reference with trajectory states (`references`,
`states`), `spot_states` gives per spot the type's share, each state's share of the type, and
the spot's mean pseudotime (the states' shares times their mean pseudotime in the reference).
A deconvolution step against such a reference maps each state to its type.

A result is never overwritten in place: importing the same method and reference again
replaces it only with `replace=True`, and the old provenance is kept in `history`.
"""
from __future__ import annotations

import datetime
import hashlib
import json
import shutil
import uuid
from pathlib import Path

import numpy as np
import pandas as pd

TOLERANCE = 1e-3


class DeconvolutionError(ValueError):
    pass


def key(method: str, reference: str) -> str:
    return f"{method}@{reference}"


def _sha(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def read_table(path, barcode=None) -> pd.DataFrame:
    """A deconvolution table (CSV, TSV or Parquet): a barcode column (`barcode`, `Barcode`,
    `spot`, or the first column) and one numeric column per type."""
    p = Path(path)
    if p.suffix == ".parquet":
        df = pd.read_parquet(p)
    else:
        df = pd.read_csv(p, sep="\t" if p.suffix in (".tsv", ".txt") else ",")
    if df.empty:
        raise DeconvolutionError(f"{p.name}: no rows")
    bc = barcode or next((c for c in df.columns if str(c).lower() in ("barcode", "barcodes", "spot", "spot_id")),
                         df.columns[0])
    df = df.rename(columns={bc: "barcode"})
    df["barcode"] = df["barcode"].astype(str)
    if df["barcode"].duplicated().any():
        dup = df.loc[df["barcode"].duplicated(), "barcode"].iloc[0]
        raise DeconvolutionError(f"{p.name}: barcode {dup!r} appears twice")
    types = [c for c in df.columns if c != "barcode"]
    if not types:
        raise DeconvolutionError(f"{p.name}: no type columns")
    bad = [c for c in types if not pd.api.types.is_numeric_dtype(df[c])]
    if bad:
        raise DeconvolutionError(f"{p.name}: column {bad[0]!r} is not numeric")
    v = df[types].to_numpy(float)
    if not np.isfinite(v).all():
        raise DeconvolutionError(f"{p.name}: missing or infinite values")
    if (v < 0).any():
        r, c = np.argwhere(v < 0)[0]
        raise DeconvolutionError(f"{p.name}: negative value in {types[c]!r} at {df['barcode'].iloc[r]}")
    df.columns = ["barcode", *[str(t) for t in types]]
    return df


def kind_of(values: np.ndarray) -> str:
    s = values.sum(1)
    return "proportions" if len(s) and np.all(np.abs(s - 1) <= TOLERANCE) else "abundances"


class DeconvolutionStore:
    def __init__(self, root):
        self.root = Path(root)

    @classmethod
    def of(cls, catalog):
        if not catalog.store_dir:
            raise DeconvolutionError("this catalogue has no store folder")
        return cls(Path(catalog.store_dir) / "deconvolution")

    def folder(self, dataset, k) -> Path:
        return self.root / dataset / k

    def results(self, dataset=None) -> list[dict]:
        """Every stored result (its meta.json), for one dataset or all."""
        out = []
        if not self.root.exists():
            return out
        dirs = [self.root / dataset] if dataset else sorted(p for p in self.root.iterdir() if p.is_dir())
        for d in dirs:
            if d.is_dir():
                for k in sorted(d.iterdir()):
                    if (k / "meta.json").exists():
                        out.append(json.loads((k / "meta.json").read_text(encoding="utf-8")))
        return out

    def meta(self, dataset, k) -> dict | None:
        p = self.folder(dataset, k) / "meta.json"
        return json.loads(p.read_text(encoding="utf-8")) if p.exists() else None

    def values(self, dataset, k) -> pd.DataFrame:
        p = self.folder(dataset, k) / "values.parquet"
        if not p.exists():
            raise DeconvolutionError(f"{dataset} has no deconvolution {k!r}")
        return pd.read_parquet(p)

    def proportions(self, dataset, k) -> pd.DataFrame:
        """barcode + one column per type, each row summing to 1 (spots whose values are all 0
        left out)."""
        v = self.values(dataset, k)
        types = [c for c in v.columns if c != "barcode"]
        x = v[types].to_numpy(float)
        s = x.sum(1)
        ok = s > 0
        out = pd.DataFrame(x[ok] / s[ok, None], columns=types)
        out.insert(0, "barcode", v["barcode"].to_numpy()[ok])
        return out

    def import_table(self, catalog, dataset, path, method, reference, mapping=None, barcode=None,
                     replace=False, origin="imported", extra=None) -> dict:
        """Check a table against the dataset's spots and store it. Returns its meta."""
        from .objects import ObjectStore
        for name, v in (("method", method), ("reference", reference)):
            if not v or any(c in v for c in "/\\:") or v != v.strip():
                raise DeconvolutionError(f"{name} {v!r}: a non-empty name without slashes or colons")
        if not any(d["id"] == dataset for d in catalog.records("dataset")):
            raise DeconvolutionError(f"no dataset {dataset!r}")
        df = read_table(path, barcode)
        k = key(method, reference)
        dest = self.folder(dataset, k)
        old = self.meta(dataset, k)
        if old and not replace:
            raise DeconvolutionError(f"{dataset} already has {k} (imported {old['imported']}); replace it "
                                     "explicitly (--replace), or use another method or reference name")
        objects = ObjectStore.of(catalog)
        if objects.meta(dataset) is None:
            raise DeconvolutionError(f"{dataset} has no object table: ingest it first (metaatlas objects ingest)")
        t = objects.read(dataset)
        spots = t["spots: barcode"].astype(str) if "spots: barcode" in t.columns else t["object_id"].astype(str)
        known = set(spots)
        extra_bc = [b for b in df["barcode"] if b not in known]
        if extra_bc:
            raise DeconvolutionError(f"{Path(path).name}: {len(extra_bc)} barcode(s) are not spots of {dataset} "
                                     f"(e.g. {extra_bc[0]!r})")
        types = [c for c in df.columns if c != "barcode"]
        v = df[types].to_numpy(float)
        zero = df.loc[v.sum(1) == 0, "barcode"].tolist()
        mapping = dict(mapping or {})
        unknown = [c for c in mapping if c not in types]
        if unknown:
            raise DeconvolutionError(f"the mapping names column(s) the table does not have: {unknown}")
        meta = {"dataset": dataset, "key": k, "method": method, "reference": reference, "origin": origin,
                "kind": kind_of(v), "types": types, "mapping": mapping, "rows": len(df),
                "spots": len(known), "spots_without_row": len(known - set(df["barcode"])),
                "zero_rows": len(zero), "row_sums": {"min": float(v.sum(1).min()), "max": float(v.sum(1).max()),
                                                     "mean": float(v.sum(1).mean())},
                "source": {"path": str(Path(path).resolve()), "sha256": _sha(path)},
                "imported": datetime.datetime.now(datetime.timezone.utc).isoformat(timespec="seconds"),
                "history": ([{k2: old[k2] for k2 in ("imported", "source", "origin") if k2 in old}]
                            + old.get("history", [])) if old else [], **(extra or {})}
        tmp = self.root / dataset / f".tmp-{uuid.uuid4().hex[:8]}"
        tmp.mkdir(parents=True)
        df.to_parquet(tmp / "values.parquet", index=False)
        (tmp / "meta.json").write_text(json.dumps(meta, indent=1) + "\n", encoding="utf-8", newline="\n")
        if dest.exists():
            shutil.rmtree(dest)
        tmp.rename(dest)
        return meta


def map_types(types, mapping, hierarchy) -> dict:
    """{column: atlas node or None}: the mapping table first, else a node of the same name."""
    out = {}
    for c in types:
        if c in mapping:
            out[c] = mapping[c]
        else:
            out[c] = c if c in hierarchy.nodes else None
    for c, n in out.items():
        if n is not None and n not in hierarchy.nodes:
            raise DeconvolutionError(f"type {c!r} maps to {n!r}, which is not in the hierarchy")
    return out


def spot_nodes(store: DeconvolutionStore, dataset, k, hierarchy, mapping=None) -> tuple[pd.DataFrame, pd.DataFrame]:
    """Per spot, the mapped proportion of each atlas node (columns), and the label report
    (column, node, mapped, reason, spot-equivalents). Unmapped columns are left out and each
    spot renormalised over the mapped ones."""
    meta = store.meta(dataset, k)
    p = store.proportions(dataset, k)
    types = [c for c in p.columns if c != "barcode"]
    m = map_types(types, {**(meta.get("mapping") or {}), **(mapping or {})}, hierarchy)
    rep = pd.DataFrame({"source": f"deconvolution:{k}", "label": types, "atlas_type": [m[c] or "(unmapped)"
                                                                                      for c in types],
                        "mapped": [m[c] is not None for c in types],
                        "reason": ["" if m[c] is not None else ("not a cell type (mapping)" if c in
                                                                 (meta.get("mapping") or {}) else "no mapping")
                                   for c in types],
                        "objects": [float(p[c].sum()) for c in types]})
    keep = [c for c in types if m[c] is not None]
    x = p[keep].to_numpy(float)
    s = x.sum(1)
    ok = s > 0
    nodes = sorted({m[c] for c in keep})
    out = pd.DataFrame(0.0, index=range(int(ok.sum())), columns=nodes)
    for j, c in enumerate(keep):
        out[m[c]] += x[ok, j] / s[ok]
    out.insert(0, "barcode", p["barcode"].to_numpy()[ok])
    return out, rep


def spot_states(store: DeconvolutionStore, dataset, k, reference: dict, min_share=0.05) -> pd.DataFrame:
    """Per spot, for a reference with trajectory states (its record): `<type>` (the type's share,
    its states and any unsplit cells), `<state>` (each state's share of the type) and
    `pseudotime` (the mean over the type's states; NaN where the type's share is below
    `min_share` or only unsplit cells are seen)."""
    split = (reference or {}).get("states")
    if not split:
        raise DeconvolutionError(f"reference {reference.get('ref')!r} has no states")
    p = store.proportions(dataset, k)
    cols = [c for c in split["columns"] if c in p.columns]
    if not cols:
        raise DeconvolutionError(f"{dataset} {k}: none of the reference's states is a column")
    typ = split["type"]
    x = p[cols].to_numpy(float)
    own = x.sum(1)
    share = own + (p[typ].to_numpy(float) if typ in p.columns else 0.0)
    centre = np.array([split["columns"][c]["pseudotime"] for c in cols])
    out = pd.DataFrame({"barcode": p["barcode"].to_numpy(), typ: share})
    with np.errstate(invalid="ignore", divide="ignore"):
        for j, c in enumerate(cols):
            out[c] = np.where(share > 0, x[:, j] / share, np.nan)
        out["pseudotime"] = np.where((share >= min_share) & (own > 0), x @ centre / own, np.nan)
    return out


def reference_agreement(a: pd.DataFrame, b: pd.DataFrame, labels=("a", "b")) -> pd.DataFrame:
    """Per type, two deconvolutions of the same spots (proportion frames: barcode + types): the
    mean proportion under each, `ratio` (b's total over a's), `log2_ratio`, `relative_share`
    (1 / ratio over its geometric mean: with a = scRNA-seq and b = snRNA-seq, each type's nuclear
    share of RNA relative to the others), and the Pearson correlation over spots. Spots in both
    only; types in both only."""
    la, lb = labels
    types = [c for c in a.columns if c != "barcode" and c in b.columns]
    m = a.merge(b, on="barcode", suffixes=("@a", "@b"))
    rows = []
    for t in types:
        x, y = m[f"{t}@a"].to_numpy(float), m[f"{t}@b"].to_numpy(float)
        ratio = y.sum() / x.sum() if x.sum() > 0 else np.nan
        r = float(np.corrcoef(x, y)[0, 1]) if len(x) > 2 and x.std() > 0 and y.std() > 0 else np.nan
        rows.append({"type": t, f"mean_{la}": float(x.mean()), f"mean_{lb}": float(y.mean()), "ratio": float(ratio),
                     "correlation": r})
    out = pd.DataFrame(rows)
    with np.errstate(divide="ignore", invalid="ignore"):
        out["log2_ratio"] = np.log2(out["ratio"])
        inv = 1 / out["ratio"]
        ok = np.isfinite(inv) & (inv > 0)
        out["relative_share"] = inv / np.exp(np.log(inv[ok]).mean()) if ok.any() else np.nan
    out["spots"] = len(m)
    return out
