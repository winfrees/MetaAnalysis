"""10x Visium spot data: Space Ranger `outs/` folders (extension E2, task E2.4).

A Visium dataset is one Space Ranger output folder:

| File | What it holds |
|---|---|
| `filtered_feature_bc_matrix.h5` (or the MEX folder `filtered_feature_bc_matrix/`) | counts, spots × genes, for the spots under tissue |
| `spatial/tissue_positions.csv` (Space Ranger ≥ 2, with a header), `tissue_positions_list.csv` (1.x, no header) or `tissue_positions.parquet` | per barcode: `in_tissue`, `array_row`, `array_col`, `pxl_row_in_fullres`, `pxl_col_in_fullres` |
| `spatial/scalefactors_json.json` | `spot_diameter_fullres`, `tissue_hires_scalef`, `tissue_lowres_scalef` |
| `spatial/tissue_hires_image.png`, `tissue_lowres_image.png` | the H&E, downsampled from the full-resolution image |
| `analysis/clustering/gene_expression_graphclust/clusters.csv` (`graphclust/` in 1.x) | graph-based clusters |

**Positions in µm.** A spot is 55 µm across, so the full-resolution image has
`55 / spot_diameter_fullres` µm per pixel (option `microns_per_pixel` overrides it). A spot's
centre is `pxl_col_in_fullres` (x) and `pxl_row_in_fullres` (y) times that. A pixel of the
hires (lowres) image is `1 / tissue_hires_scalef` (lowres) full-resolution pixels. As in Space
Ranger and scanpy, a spot at full-resolution pixel `p` is at pixel `p × scalef` of a
downsampled image, and an image's pixel `i` has its centre at `i × µm per pixel`: an image of
`w` pixels spans `-½` to `w - ½` pixels (its `extent_um`).

The object table has one row per spot under tissue (option `spots: all` keeps every spot of
the array): centroid in µm, the spot's area, `barcode`, `array_row`, `array_col`, `in_tissue`,
the spot diameter, and QC (`total_counts`, `n_genes`). The cell type is the chosen clustering
(option `cell_type`: `graphclust` (default), `kmeans_<k>`, a CSV of `barcode, label`, or
`none`), with `cell_type_source` = `visium:<annotation>`: Visium clusters are tissue domains,
not cell types. Counts go to the expression store. The geometry and the image paths are kept
with the object table (its `napari` record), for the spot map (E2.4) and IBIF napari (E2.8).
"""
from __future__ import annotations

import json
import re
from dataclasses import dataclass
from pathlib import Path

import numpy as np
import pandas as pd

from . import AdapterError, Column, RawTable
from .xenium import GENE_TYPE, _as_text, read_10x_matrix

SPOT_UM = 55.0
POSITION_COLUMNS = ["barcode", "in_tissue", "array_row", "array_col", "pxl_row_in_fullres", "pxl_col_in_fullres"]


@dataclass
class Outs:
    root: Path
    scalefactors: dict

    @classmethod
    def open(cls, path) -> Outs:
        p = Path(path)
        root = p.parent if p.name == "spatial" else p
        sf = root / "spatial" / "scalefactors_json.json"
        if not sf.exists():
            raise AdapterError(f"{root}: not a Space Ranger output (no spatial/scalefactors_json.json)")
        try:
            scale = json.loads(sf.read_text(encoding="utf-8"))
        except ValueError as e:
            raise AdapterError(f"{sf}: not valid JSON ({e})") from e
        if not scale.get("spot_diameter_fullres"):
            raise AdapterError(f"{sf}: no spot_diameter_fullres")
        return cls(root, scale)

    def microns_per_pixel(self, override=None) -> float:
        return float(override) if override else SPOT_UM / float(self.scalefactors["spot_diameter_fullres"])

    def positions(self) -> pd.DataFrame:
        sp = self.root / "spatial"
        if (sp / "tissue_positions.parquet").exists():
            df = pd.read_parquet(sp / "tissue_positions.parquet")
        elif (sp / "tissue_positions.csv").exists():
            df = pd.read_csv(sp / "tissue_positions.csv")
        elif (sp / "tissue_positions_list.csv").exists():
            df = pd.read_csv(sp / "tissue_positions_list.csv", header=None, names=POSITION_COLUMNS)
        else:
            raise AdapterError(f"{self.root.name}: no spatial/tissue_positions.csv (or _list.csv, .parquet)")
        missing = [c for c in POSITION_COLUMNS if c not in df.columns]
        if missing:
            raise AdapterError(f"{self.root.name}: the tissue positions have no {', '.join(missing)}")
        df["barcode"] = df["barcode"].map(_as_text)
        return df[POSITION_COLUMNS]

    def matrix(self):
        return read_10x_matrix(self.root / "filtered_feature_bc_matrix.h5", self.root / "filtered_feature_bc_matrix",
                               self.root.name)

    def images(self) -> dict:
        """{"hires" / "lowres": {"path", "scalef"}} for the images present."""
        out = {}
        for res in ("hires", "lowres"):
            p = self.root / "spatial" / f"tissue_{res}_image.png"
            f = self.scalefactors.get(f"tissue_{res}_scalef")
            if p.exists() and f:
                out[res] = {"path": str(p), "scalef": float(f)}
        return out

    def clusters(self, which) -> pd.Series | None:
        if which in (None, "", "none"):
            return None
        base = self.root / "analysis" / "clustering"
        if which == "graphclust":
            cands = [base / "gene_expression_graphclust" / "clusters.csv", base / "graphclust" / "clusters.csv"]
        elif re.match(r"^kmeans_\d+$", which):
            k = which.split("_")[1]
            cands = [base / f"gene_expression_kmeans_{k}_clusters" / "clusters.csv",
                     base / f"kmeans_{k}_clusters" / "clusters.csv"]
        else:
            p = Path(which)
            cands = [p if p.is_absolute() else self.root / p]
        p = next((c for c in cands if c.exists()), None)
        if p is None:
            raise AdapterError(f"{self.root.name}: no annotation {which!r} ({cands[0].name} not found)")
        df = pd.read_csv(p, dtype=str)
        idc = next((c for c in df.columns if c in ("Barcode", "barcode")), df.columns[0])
        lab = next((c for c in df.columns if c in ("Cluster", "cluster", "label", "cell_type")), df.columns[-1])
        return pd.Series(df[lab].values, index=df[idc].values)


def geometry(outs: Outs, mpp: float) -> dict:
    """What the spot map and IBIF napari need: µm per full-resolution pixel, the spot diameter,
    and each image with its µm per pixel and extent."""
    imgs = {}
    for res, im in outs.images().items():
        from PIL import Image
        with Image.open(im["path"]) as img:
            w, h = img.size
        um_per_px = mpp / im["scalef"]
        imgs[res] = {"path": im["path"], "scalef": im["scalef"], "um_per_px": um_per_px, "width": w, "height": h,
                     "extent_um": [-um_per_px / 2, (w - 0.5) * um_per_px, -um_per_px / 2, (h - 0.5) * um_per_px]}
    return {"microns_per_pixel": mpp, "spot_diameter_um": float(outs.scalefactors["spot_diameter_fullres"]) * mpp,
            "scalefactors": outs.scalefactors, "images": imgs, "outs": str(outs.root)}


class VisiumAdapter:
    name = "visium"
    version = "1"

    def detect(self, path: Path) -> bool:
        p = Path(path)
        return p.is_dir() and (p / "spatial" / "scalefactors_json.json").exists()

    def read(self, path: Path, options) -> RawTable:
        o = Outs.open(path)
        mpp = o.microns_per_pixel(options.get("microns_per_pixel"))
        pos = o.positions()
        matrix, feats, barcodes = o.matrix()
        notes = [f"Space Ranger output; {mpp:.4g} µm per full-resolution pixel"
                 + (" (from the 55 µm spot)" if not options.get("microns_per_pixel") else " (given)")]
        keep = options.get("spots", "in_tissue")
        if keep not in ("in_tissue", "all"):
            raise AdapterError(f"option spots={keep!r}: in_tissue or all")
        if keep == "in_tissue":
            pos = pos[pos["in_tissue"].astype(int) == 1]
        bpos = pd.Series(np.arange(len(barcodes)), index=barcodes)
        absent = ~pos["barcode"].isin(bpos.index)
        under = absent & (pos["in_tissue"].astype(int) == 1)
        if under.any():
            raise AdapterError(f"{o.root.name}: {int(under.sum())} spots under tissue are not in the matrix")
        pos = pos.reset_index(drop=True)
        n = len(pos)
        import scipy.sparse as sp
        rows = bpos.reindex(pos["barcode"]).to_numpy()
        have = ~np.isnan(rows.astype(float))
        m = sp.lil_matrix((n, matrix.shape[1]), dtype=matrix.dtype) if not have.all() else None
        if m is None:
            spots = matrix[rows.astype(int)]
        else:      # spots off tissue (spots: all) have no counts in the filtered matrix: an empty row
            spots = sp.vstack([matrix[int(r)] if h else sp.csr_matrix((1, matrix.shape[1]), dtype=matrix.dtype)
                               for r, h in zip(rows, have, strict=True)]).tocsr()
        objects = "spots"
        diam = float(o.scalefactors["spot_diameter_fullres"]) * mpp
        frame = pd.DataFrame({"barcode": pos["barcode"].to_numpy(),
                              "_x": pos["pxl_col_in_fullres"].to_numpy(float) * mpp,
                              "_y": pos["pxl_row_in_fullres"].to_numpy(float) * mpp,
                              "_area": np.full(n, np.pi * diam * diam / 4)})
        cols = {"barcode": Column("feature", objects, stat="barcode", kind="other", description="Visium barcode"),
                "_x": Column("centroid", objects, axis="x", unit="um"),
                "_y": Column("centroid", objects, axis="y", unit="um"),
                "_area": Column("size", objects, unit="um2", description="spot area")}
        for c, kind in (("array_row", "geometry"), ("array_col", "geometry"), ("in_tissue", "qc")):
            frame[c] = pos[c].astype(int).to_numpy()
            cols[c] = Column("feature", objects, stat=c, kind=kind)
        frame["spot_diameter"] = diam
        cols["spot_diameter"] = Column("feature", objects, stat="diameter (µm)", kind="geometry")
        genes = feats["type"].to_numpy() == GENE_TYPE
        g = spots[:, np.flatnonzero(genes)]
        frame["qc:total_counts"] = np.asarray(g.sum(1)).ravel()
        frame["qc:n_genes"] = np.diff(g.tocsr().indptr)
        cols["qc:total_counts"] = Column("feature", objects, stat="total_counts", kind="qc")
        cols["qc:n_genes"] = Column("feature", objects, stat="n_genes", kind="qc")
        which = options.get("cell_type", "graphclust")
        try:
            lab = o.clusters(which)
        except AdapterError:
            if "cell_type" in options:
                raise
            lab, which = None, "none"
            notes.append("no graph-based clustering in the output; no spot labels")
        if lab is not None:
            frame["_cell_type"] = frame["barcode"].map(lab).astype(object).where(frame["barcode"].isin(lab.index),
                                                                                 None).values
            cols["_cell_type"] = Column("cell_type", objects, description=f"Space Ranger clustering {which} "
                                        "(tissue domains, not cell types)")
        for gene in _genes_option(options):
            j = np.flatnonzero(feats["name"].to_numpy() == gene)
            if not len(j):
                notes.append(f"gene {gene!r} is not in this output (left out, not 0)")
                continue
            frame[f"expr:{gene}"] = np.asarray(spots[:, j[0]].todense()).ravel()
            cols[f"expr:{gene}"] = Column("feature", "rna", stat=f"{gene} counts", kind="expression")
        geo = geometry(o, mpp)
        raw = RawTable(frame, cols, objects, 2, source=f"visium:{which}", notes=notes,
                       napari={"visium": geo})
        raw.expression = {"matrix": spots, "features": feats, "cell_ids": list(frame["barcode"]),
                          "meta": {"kind": "visium", "pixel_size_um": mpp, "spot_diameter_um": diam,
                                   "spots": keep}}
        return raw


def _genes_option(options):
    genes = options.get("genes") or []
    if isinstance(genes, str):
        genes = [g.strip() for g in genes.split(";") if g.strip()]
    return genes

