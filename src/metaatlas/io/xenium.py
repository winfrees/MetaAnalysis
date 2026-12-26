"""10x Xenium output bundles (extension E1, tasks E1.1, E1.2, E1.4).

A Xenium dataset is one output bundle of Xenium Onboard Analysis (XOA) or Xenium Ranger: a
folder with `experiment.xenium`, the cells, the cell × feature matrix, the clustering and
more. The atlas distributes the standard XOA output (10x "XOA output at a glance"). Two
layouts are read:

| Layout | Cells | Matrix | Typical of |
|---|---|---|---|
| `xoa2` | `cells.parquet` | `cell_feature_matrix.h5` (10x HDF5) | XOA 2.x / 3.x (Xenium Prime 5K, and newer v1 runs) |
| `xoa1` | `cells.csv.gz` | `cell_feature_matrix/` (MEX: `matrix.mtx.gz`, `features.tsv.gz`, `barcodes.tsv.gz`) | XOA 1.x (older v1 runs) |

A bundle may also be a .zip of that folder, as KPMP distributes it. It is read in place: only
the tables are unpacked, not the images.

The `xoa2` layout is checked on a KPMP bundle of XOA 4.0.1 (RNA and protein). `xoa1` follows
10x's documentation, and the readers accept the common variants of each name.

The object table has one row per cell:
- `centroid_x_um` and `centroid_y_um` (Xenium positions are in µm already);
- `area_um2` (cell area);
- features for the nucleus area and the QC counts (`transcript_counts`, control probe and
  codeword counts, `total_counts`);
- a cell type from the chosen annotation (option `cell_type`: `graphclust`, `kmeans_<k>`, a
  CSV of `cell_id, label`, or `none`), with `cell_type_source` = `xenium:<annotation>`.

Chosen genes (option `genes`) are copied as `rna: <gene> counts` features. The counts of the
whole matrix go to the expression store (`metaatlas.expression`), never into the object table.

**Protein (XOA 4 and later).** The matrix also holds `Protein Expression` rows: each cell's mean
stain intensity after background subtraction, multiplied by 10 and rounded. They are not counts,
so they are kept out of the expression store and out of QC. Every protein becomes an intensity
column of the object table, `cells: <protein> mean`, divided by the file's scaling factor (back
to the image's units), like a marker of any other multiplexed image.
"""
from __future__ import annotations

import csv
import gzip
import json
import re
import warnings
from contextlib import contextmanager
from dataclasses import dataclass
from pathlib import Path

import numpy as np
import pandas as pd

from . import AdapterError, Column, RawTable
from .archives import folder_of, members, unpacked

GENE_TYPE = "Gene Expression"
PROTEIN_TYPE = "Protein Expression"
PROTEIN_SCALE = 10.0      # 10x's factor, when the file does not state it (MEX has no place for it)
CELL_ALIASES = {
    "cell_id": ("cell_id", "barcode", "Barcode"),
    "x": ("x_centroid", "x_location", "centroid_x"),
    "y": ("y_centroid", "y_location", "centroid_y"),
    "cell_area": ("cell_area",),
    "nucleus_area": ("nucleus_area",),
}
QC_COLUMNS = ("transcript_counts", "control_probe_counts", "control_codeword_counts", "genomic_control_counts",
              "unassigned_codeword_counts", "deprecated_codeword_counts", "total_counts", "nucleus_count")
DEFAULT_LIMITS = {
    "min_cells": 100,
    "min_median_transcripts_per_cell": 10.0,
    "max_negative_control_probe_rate": 0.01,     # control-probe counts / total counts
    "max_negative_control_codeword_rate": 0.01,
    "max_median_gene_fdr": 0.05,                 # counts per control probe / counts per gene, median over genes
    "min_assigned_fraction": 0.5,                # when the bundle reports it
    "min_high_quality_fraction": 0.7,            # transcripts with qv >= 20, when transcripts are present
}


def read_gene_list(path) -> list[str]:
    """Gene symbols from a panel file: 10x `gene_panel.json`, a CSV / TSV with a `gene`,
    `symbol` or `name` column, or one symbol per line."""
    path = Path(path)
    text = path.read_text(encoding="utf-8")
    if path.suffix.lower() == ".json":
        data = json.loads(text)
        genes = _genes_from_json(data)
        if not genes:
            raise ValueError(f"{path.name}: no genes found in the JSON")
        return genes
    if path.suffix.lower() in (".csv", ".tsv"):
        df = pd.read_csv(path, sep="\t" if path.suffix.lower() == ".tsv" else ",", dtype=str)
        col = next((c for c in df.columns if c.lower() in ("gene", "symbol", "gene_symbol", "name")), None)
        if col is None:
            raise ValueError(f"{path.name}: needs a gene, symbol or name column")
        return [g.strip() for g in df[col].dropna() if g.strip()]
    return [ln.strip() for ln in text.splitlines() if ln.strip() and not ln.startswith("#")]


def _genes_from_json(data) -> list[str]:
    """Gene names from 10x's panel JSON: objects with a gene name and an Ensembl id, wherever
    they sit (the structure differs between panel versions), in order. An entry repeated
    exactly (same name and id) counts once; a name listed with two ids is kept twice, so the
    catalogue reports it as a duplicate."""
    out = []

    def walk(x):
        if isinstance(x, dict):
            name = next((x[k] for k in ("name", "gene", "symbol", "gene_name") if isinstance(x.get(k), str)), None)
            ident = next((x[k] for k in ("id", "gene_id", "ensembl_id") if isinstance(x.get(k), str)), "")
            if name and re.match(r"^ENS[A-Z]*G\d+", ident or ""):
                out.append((name, ident))
            for v in x.values():
                walk(v)
        elif isinstance(x, list):
            for v in x:
                walk(v)
    walk(data)
    return [name for name, _ in dict.fromkeys(out)]


def _pick(df, key):
    for c in CELL_ALIASES[key]:
        if c in df.columns:
            return c
    return None


@dataclass
class Bundle:
    root: Path
    layout: str
    experiment: dict
    name: str = ""          # for messages

    @classmethod
    def open(cls, path) -> Bundle:
        p = Path(path)
        root = p.parent if p.name == "experiment.xenium" else p
        exp = root / "experiment.xenium"
        if not exp.exists():
            raise AdapterError(f"{root}: not a Xenium bundle (no experiment.xenium)")
        try:
            experiment = json.loads(exp.read_text(encoding="utf-8"))
        except ValueError as e:
            raise AdapterError(f"{exp}: not valid JSON ({e})") from e
        if (root / "cells.parquet").exists():
            layout = "xoa2"
        elif (root / "cells.csv.gz").exists() or (root / "cells.csv").exists():
            layout = "xoa1"
        else:
            raise AdapterError(f"{root}: no cells table (cells.parquet or cells.csv.gz)")
        return cls(root, layout, experiment, root.name)

    # ---- metadata ------------------------------------------------------------------------

    @property
    def pixel_size_um(self):
        v = self.experiment.get("pixel_size")
        return float(v) if v is not None else None

    @property
    def software(self) -> dict:
        e = self.experiment
        return {k: e.get(k) for k in ("analysis_sw_version", "instrument_sw_version", "panel_name", "panel_design_id",
                                      "panel_num_targets_predesigned", "panel_num_targets_custom", "region_name",
                                      "run_name", "segmentation_method", "num_protein_targets",
                                      "segmentation_stain") if e.get(k) is not None}

    # ---- tables --------------------------------------------------------------------------

    def cells(self) -> pd.DataFrame:
        if self.layout == "xoa2":
            df = pd.read_parquet(self.root / "cells.parquet")
        else:
            f = self.root / "cells.csv.gz"
            df = pd.read_csv(f if f.exists() else self.root / "cells.csv")
        cid = _pick(df, "cell_id")
        if cid is None or _pick(df, "x") is None or _pick(df, "y") is None:
            raise AdapterError(f"{self.name}: the cells table needs cell_id, x_centroid and y_centroid")
        df[cid] = df[cid].map(_as_text)
        return df

    def matrix(self):
        """(cells × features CSR, features DataFrame [id, name, type], cell ids)."""
        return read_10x_matrix(self.root / "cell_feature_matrix.h5", self.root / "cell_feature_matrix", self.name)

    def protein_scale(self) -> float:
        """What the matrix's protein values were multiplied by."""
        p = self.root / "cell_feature_matrix.h5"
        if p.exists():
            import h5py
            with h5py.File(p, "r") as f:
                return float(f.attrs.get("protein_scaling_factor", PROTEIN_SCALE))
        return PROTEIN_SCALE

    def clusters(self, which: str) -> pd.Series | None:
        """cell_id -> label for an annotation: graphclust or kmeans_<k> (of the RNA),
        protein_graphclust or protein_kmeans_<k>, or a CSV path."""
        if which in (None, "", "none"):
            return None
        if (m := re.match(r"^(protein_)?(?:graphclust|kmeans_(\d+))$", which)):
            kind = "protein" if m[1] else "gene"
            name = f"{kind}_expression_kmeans_{m[2]}_clusters" if m[2] else f"{kind}_expression_graphclust"
            p = self.root / "analysis" / "clustering" / name / "clusters.csv"
        else:
            p = Path(which)
            if not p.is_absolute():
                p = self.root / p
        if not p.exists():
            raise AdapterError(f"{self.name}: no annotation {which!r} ({p.name} not found)")
        df = pd.read_csv(p, dtype=str)
        idc = next((c for c in df.columns if c in ("cell_id", "Barcode", "barcode")), df.columns[0])
        lab = next((c for c in df.columns if c in ("label", "cell_type", "Cluster", "cluster")), df.columns[-1])
        return pd.Series(df[lab].values, index=df[idc].values)

    def metrics(self) -> dict:
        p = self.root / "metrics_summary.csv"
        if not p.exists():
            return {}
        df = pd.read_csv(p)
        return {k: (v.item() if hasattr(v, "item") else v) for k, v in df.iloc[0].to_dict().items()} if len(df) else {}

    def transcripts_quality(self):
        """(fraction with qv >= 20, fraction assigned to a cell) from the transcripts table,
        if it is in the bundle (read column by column)."""
        p = self.root / "transcripts.parquet"
        if not p.exists():
            return None, None
        import pyarrow.parquet as pq
        t = pq.read_table(p, columns=[c for c in ("qv", "cell_id") if c in pq.read_schema(p).names])
        hq = float(np.mean(t.column("qv").to_numpy() >= 20)) if "qv" in t.column_names else None
        assigned = None
        if "cell_id" in t.column_names:
            ids = pd.Series(t.column("cell_id").to_pandas()).map(_as_text)
            assigned = float((~ids.isin(["UNASSIGNED", "-1", "", "None"])).mean())
        return hq, assigned


def read_10x_matrix(h5, mex, label=""):
    """A 10x feature-barcode matrix, from its HDF5 file (`h5`) or its MEX folder (`mex`):
    (barcodes × features CSR, features DataFrame [id, name, type], barcodes). Shared by
    Xenium, Visium (Space Ranger) and single-cell (Cell Ranger) outputs."""
    h5, mex = Path(h5), Path(mex)
    if h5.exists():
        import scipy.sparse as sp
        try:
            import h5py
        except ImportError:
            raise AdapterError(f"{label}: reading {h5.name} needs h5py (pip install 'metaatlas[omics]')") from None
        with h5py.File(h5, "r") as f:
            g = f["matrix"]
            shape = tuple(int(x) for x in g["shape"][()])
            m = sp.csc_matrix((g["data"][()], g["indices"][()], g["indptr"][()]), shape=shape)
            feats = pd.DataFrame({"id": [_as_text(x) for x in g["features"]["id"][()]],
                                  "name": [_as_text(x) for x in g["features"]["name"][()]],
                                  "type": [_as_text(x) for x in g["features"]["feature_type"][()]]})
            barcodes = [_as_text(x) for x in g["barcodes"][()]]
        return _oriented(m, feats, barcodes, label)
    if mex.is_dir():
        return read_mex(mex / "matrix.mtx.gz", mex / "features.tsv.gz", mex / "barcodes.tsv.gz", label)
    raise AdapterError(f"{label}: no {h5.name} or {mex.name}/")


def read_mex(matrix, features, barcodes, label=""):
    """The three files of a 10x Matrix Market matrix, gzipped or not (see `read_10x_matrix`). A
    features table without types (Cell Ranger 2's genes.tsv) holds genes."""
    import scipy.sparse as sp
    from scipy.io import mmread
    with warnings.catch_warnings():       # scipy ≥ 1.15: a notice about mmread's future return type
        warnings.simplefilter("ignore", DeprecationWarning)
        try:
            with (gzip.open if Path(matrix).suffix == ".gz" else open)(matrix, "rb") as fh:
                m = sp.csc_matrix(mmread(fh))
        except (EOFError, ValueError, gzip.BadGzipFile) as e:
            raise AdapterError(f"{label}: {Path(matrix).name} is damaged or incomplete ({e})") from e
    # symbols such as NA must stay text, and a quote is not a quote
    read = {"sep": "\t", "header": None, "dtype": str, "keep_default_na": False, "quoting": csv.QUOTE_NONE}
    feats = pd.read_csv(features, **read).iloc[:, :3]
    if feats.shape[1] == 2:
        feats[2] = GENE_TYPE
    if feats.shape[1] != 3:
        raise AdapterError(f"{label}: {Path(features).name} needs the columns id, name and type")
    feats.columns = ["id", "name", "type"]
    return _oriented(m, feats, pd.read_csv(barcodes, **read)[0].tolist(), label)


def _oriented(m, feats, barcodes, label):
    if m.shape != (len(feats), len(barcodes)):
        raise AdapterError(f"{label}: matrix shape {m.shape} does not match "
                           f"{len(feats)} features × {len(barcodes)} barcodes")
    return m.T.tocsr(), feats.reset_index(drop=True), barcodes


def _as_text(x):
    if isinstance(x, bytes):
        return x.decode("utf-8")
    if isinstance(x, (np.integer, int)):
        return str(int(x))
    return "" if x is None else str(x)


def _bundle_part(names, transcripts=False):
    """Which members of a zipped bundle a reader needs: the tables, without the images."""
    top = folder_of(names, "experiment.xenium")
    top = f"{top}/" if top else ""
    files = {"experiment.xenium", "metrics_summary.csv", "gene_panel.json"}
    files.add("cells.parquet" if f"{top}cells.parquet" in names else "cells.csv.gz" if f"{top}cells.csv.gz" in names
              else "cells.csv")
    if transcripts:
        files.add("transcripts.parquet")
    folders = ["analysis/clustering/"]
    if f"{top}cell_feature_matrix.h5" in names:
        files.add("cell_feature_matrix.h5")
    else:
        folders.append("cell_feature_matrix/")

    def wanted(name):
        rest = name.removeprefix(top)
        return name.startswith(top) and (rest in files or rest.startswith(tuple(folders)))
    return top, wanted


@contextmanager
def open_bundle(path, transcripts=False, extra=None):
    """The bundle at `path`: its folder, its experiment.xenium, or a .zip of the folder."""
    names = members(path, strict=True)
    if not names:
        yield Bundle.open(path)
        return
    top, wanted = _bundle_part(set(names), transcripts)
    with unpacked(path, lambda n: wanted(n) or n == f"{top}{extra}") as folder:
        b = Bundle.open(folder / top)
        b.name = Path(path).stem
        yield b


class XeniumAdapter:
    name = "xenium"
    version = "2"       # 2: proteins as intensities, not counts; zipped bundles

    def detect(self, path: Path) -> bool:
        p = Path(path)
        return (p.is_dir() and (p / "experiment.xenium").exists()) or p.name == "experiment.xenium" \
            or folder_of(members(p), "experiment.xenium") is not None

    def read(self, path: Path, options) -> RawTable:
        with open_bundle(path, extra=options.get("cell_type")) as b:
            return self._read(b, path, options)

    def _read(self, b, path, options) -> RawTable:
        cells = b.cells()
        cid, cx, cy = _pick(cells, "cell_id"), _pick(cells, "x"), _pick(cells, "y")
        objects = options.get("objects", "cells")
        frame = pd.DataFrame({"cell_id": cells[cid].values, "_x": cells[cx].astype(float).values,
                              "_y": cells[cy].astype(float).values})
        cols = {"cell_id": Column("feature", objects, stat="cell_id", kind="other", description="Xenium cell_id"),
                "_x": Column("centroid", objects, axis="x", unit="um"),
                "_y": Column("centroid", objects, axis="y", unit="um")}
        if (a := _pick(cells, "cell_area")):
            frame["_area"] = cells[a].astype(float).values
            cols["_area"] = Column("size", objects, unit="um2", description="cell area")
        if (a := _pick(cells, "nucleus_area")):
            frame["nucleus_area"] = cells[a].astype(float).values
            cols["nucleus_area"] = Column("feature", "nucleus", stat="area (µm²)", kind="geometry")
        if "segmentation_method" in cells.columns:
            frame["segmentation"] = cells["segmentation_method"].astype(str).values
            cols["segmentation"] = Column("feature", objects, stat="segmentation method", kind="class")
        for q in QC_COLUMNS:
            if q in cells.columns:
                frame[f"qc:{q}"] = pd.to_numeric(cells[q], errors="coerce").values
                cols[f"qc:{q}"] = Column("feature", objects, stat=q, kind="qc")
        notes = [f"Xenium bundle, layout {b.layout}" + (f", XOA {b.software['analysis_sw_version']}"
                                                         if "analysis_sw_version" in b.software else "")]
        which = options.get("cell_type", "graphclust")
        try:
            lab = b.clusters(which)
        except AdapterError:
            if "cell_type" in options:
                raise
            lab, which = None, "none"
            notes.append("no graph-based clustering in the bundle; no cell types")
        if lab is not None:
            frame["_cell_type"] = frame["cell_id"].map(lab).astype(object).where(frame["cell_id"].isin(lab.index), None).values
            cols["_cell_type"] = Column("cell_type", objects, description=f"Xenium annotation {which}")
        matrix, feats, barcodes = b.matrix()
        pos = pd.Series(np.arange(len(barcodes)), index=barcodes)
        missing = ~frame["cell_id"].isin(pos.index)
        if missing.any():
            raise AdapterError(f"{b.name}: {int(missing.sum())} cells of the cells table are not in the matrix")
        order = pos.reindex(frame["cell_id"]).to_numpy()
        matrix = matrix[order]
        genes = options.get("genes") or []
        if isinstance(genes, str):
            genes = [g.strip() for g in genes.split(";") if g.strip()]
        protein = feats["type"].to_numpy() == PROTEIN_TYPE
        if protein.any():
            values = matrix[:, np.flatnonzero(protein)].toarray() / b.protein_scale()
            for j, name in enumerate(feats["name"][protein]):
                frame[f"protein:{name}"] = values[:, j]
                cols[f"protein:{name}"] = Column("feature", objects, channel=name, stat="mean", kind="intensity",
                                                 description="mean stain intensity, background subtracted (10x)")
            matrix, feats = matrix[:, np.flatnonzero(~protein)], feats[~protein].reset_index(drop=True)
            notes.append(f"{int(protein.sum())} proteins, as mean intensities")
        name_to_col = {n: i for i, n in enumerate(feats["name"]) if feats["type"].iat[i] == GENE_TYPE}
        for g in genes:
            if g not in name_to_col:
                notes.append(f"gene {g!r} is not in this bundle's panel (left out, not 0)")
                continue
            frame[f"expr:{g}"] = np.asarray(matrix[:, name_to_col[g]].todense()).ravel()
            cols[f"expr:{g}"] = Column("feature", "rna", stat=f"{g} counts", kind="expression")
        raw = RawTable(frame, cols, objects, 2, source=f"xenium:{which}", notes=notes,
                       napari=str(path if members(path) else b.root))
        raw.expression = {"matrix": matrix, "features": feats, "cell_ids": list(frame["cell_id"]),
                          "meta": {"layout": b.layout, "pixel_size_um": b.pixel_size_um, **b.software}}
        return raw


def summary(path) -> dict:
    """A short description of a bundle, stored with its file record at import (E1.11), so two
    releases can be compared after the older bundles are gone: layout, software, cell count,
    pixel size and the graph-based clustering (number of clusters and a checksum)."""
    with open_bundle(path) as b:
        return _summary(b)


def _summary(b) -> dict:
    import hashlib
    cells = b.experiment.get("num_cells")
    if cells is None:
        cells = len(b.cells())
    out = {"layout": b.layout, "software": b.experiment.get("analysis_sw_version"), "cells": int(cells),
           "pixel_size_um": b.pixel_size_um}
    for k in ("panel_name", "run_name", "region_name", "num_protein_targets"):
        if b.experiment.get(k) is not None:
            out[k] = b.experiment[k]
    p = b.root / "analysis" / "clustering" / "gene_expression_graphclust" / "clusters.csv"
    if p.exists():
        raw = p.read_bytes()
        labels = pd.read_csv(p, dtype=str)
        col = next((c for c in labels.columns if c in ("Cluster", "cluster", "label")), labels.columns[-1])
        out["annotation"] = {"graphclust": {"clusters": int(labels[col].nunique()),
                                            "sha256": hashlib.sha256(raw).hexdigest()}}
    return out


def qc(path, limits=None) -> dict:
    """Xenium QC of a bundle: metrics, and pass / fail against limits, with the reasons."""
    with open_bundle(path, transcripts=True) as b:
        return _qc(b, {**DEFAULT_LIMITS, **(limits or {})})


def _qc(b, lim) -> dict:
    cells = b.cells()
    matrix, feats, _ = b.matrix()
    counted = feats["type"].to_numpy() != PROTEIN_TYPE       # intensities are not counts
    proteins = int((~counted).sum())
    matrix, feats = matrix[:, np.flatnonzero(counted)], feats[counted].reset_index(drop=True)
    gene_cols = np.flatnonzero(feats["type"].to_numpy() == GENE_TYPE)
    probe_cols = np.flatnonzero(feats["type"].str.contains("Control Probe", case=False).to_numpy())
    codeword_cols = np.flatnonzero(feats["type"].str.contains("Codeword", case=False).to_numpy())
    gm = matrix[:, gene_cols]
    tot = float(matrix.sum())
    gene_total = float(gm.sum())
    m = {"cells": int(len(cells)), "genes": int(len(gene_cols)),
         "median_transcripts_per_cell": float(np.median(np.asarray(gm.sum(1)).ravel())) if len(cells) else 0.0,
         "median_genes_per_cell": float(np.median(np.diff(gm.tocsr().indptr))) if len(cells) else 0.0,
         "negative_control_probe_rate": float(matrix[:, probe_cols].sum() / tot) if tot and len(probe_cols) else 0.0,
         "negative_control_codeword_rate": float(matrix[:, codeword_cols].sum() / tot) if tot and len(codeword_cols) else 0.0}
    if proteins:
        m["proteins"] = proteins
    # Xenium's per-gene false discovery estimate: counts per control probe against counts per gene
    if len(probe_cols) and len(gene_cols) and gene_total:
        per_probe = float(matrix[:, probe_cols].sum()) / len(probe_cols)
        per_gene = np.asarray(gm.sum(0)).ravel()
        with np.errstate(divide="ignore"):
            fdr = np.where(per_gene > 0, per_probe / per_gene, np.inf)
        m["median_gene_fdr"] = float(np.median(fdr))
        m["genes_fdr_over_5pct"] = int((fdr > 0.05).sum())
    met = b.metrics()
    assigned = next((met[k] for k in ("fraction_transcripts_assigned", "fraction_transcripts_decoded_q20_assigned")
                     if k in met), None)
    hq, assigned_tx = b.transcripts_quality()
    m["assigned_fraction"] = float(assigned) if assigned is not None else assigned_tx
    m["high_quality_fraction"] = hq
    reasons = []
    if m["cells"] < lim["min_cells"]:
        reasons.append(f"{m['cells']} cells (< {lim['min_cells']})")
    if m["median_transcripts_per_cell"] < lim["min_median_transcripts_per_cell"]:
        reasons.append(f"median transcripts per cell {m['median_transcripts_per_cell']:.1f} "
                       f"(< {lim['min_median_transcripts_per_cell']})")
    if m["negative_control_probe_rate"] > lim["max_negative_control_probe_rate"]:
        reasons.append(f"negative-control probe rate {m['negative_control_probe_rate']:.4f} "
                       f"(> {lim['max_negative_control_probe_rate']})")
    if m["negative_control_codeword_rate"] > lim["max_negative_control_codeword_rate"]:
        reasons.append(f"negative-control codeword rate {m['negative_control_codeword_rate']:.4f} "
                       f"(> {lim['max_negative_control_codeword_rate']})")
    if m.get("median_gene_fdr") is not None and m["median_gene_fdr"] > lim["max_median_gene_fdr"]:
        reasons.append(f"median per-gene false discovery estimate {m['median_gene_fdr']:.3f} "
                       f"(> {lim['max_median_gene_fdr']})")
    if m["assigned_fraction"] is not None and m["assigned_fraction"] < lim["min_assigned_fraction"]:
        reasons.append(f"assigned fraction {m['assigned_fraction']:.3f} (< {lim['min_assigned_fraction']})")
    if m["high_quality_fraction"] is not None and m["high_quality_fraction"] < lim["min_high_quality_fraction"]:
        reasons.append(f"qv ≥ 20 fraction {m['high_quality_fraction']:.3f} (< {lim['min_high_quality_fraction']})")
    return {"metrics": m, "limits": lim, "qc": "failed" if reasons else "passed", "reasons": reasons,
            "layout": b.layout, "software": b.software, "pixel_size_um": b.pixel_size_um}
