"""The window engine (extension E3, task E3.1): spot-sized neighbourhoods in every modality.

A **window** is a disc of `diameter_um` (default Visium's 55 µm) in a 2D section, or a cylinder
of that diameter through a slab of a 3D volume. Windows sit on a lattice (default Visium's:
hexagonal, centres `spacing_um` = 100 µm apart) or around each cell. A window holds the cells
whose centroid is at most the radius from its centre (in x, y) and, in 3D, whose z is in its
slab (`z_lo <= z < z_hi`).

**Slabs (3D; §0 of the plan):**
- `whole` (the default): one slab, the whole volume (usually about 50 µm);
- `single`: one slab of `slab_um` (e.g. a Visium-matched 10 µm), centred in the volume;
- `stack`: consecutive slabs of `slab_um`, each a window of its own.

The thickness is recorded with every window, since a 50 µm cylinder holds about five times
the cells of a 10 µm one.

**Edges.** A window's `covered` fraction is the exact area of its disc inside the tissue extent
(the dataset's bounding box of cells, or a given rectangle), over the disc's area. Windows
covered less than `min_covered` are dropped (`edge="drop"`, the default) or kept with their
covered fraction (`edge="keep"`).

**Composition.** Per window, the count of each type: the objects' own labels, or atlas types
at a hierarchy depth through an integration's hierarchy and mappings. `fractions` gives each
window's composition as proportions, the currency all modalities share.
"""
from __future__ import annotations

from dataclasses import asdict, dataclass

import numpy as np
import pandas as pd


@dataclass(frozen=True)
class WindowSpec:
    diameter_um: float = 55.0
    spacing_um: float = 100.0
    layout: str = "lattice"            # lattice | cells
    slab: str = "whole"                # whole | single | stack (3D only)
    slab_um: float = 10.0
    edge: str = "drop"                 # drop | keep
    min_covered: float = 0.5

    def __post_init__(self):
        if self.layout not in ("lattice", "cells"):
            raise ValueError(f"layout {self.layout!r}: lattice or cells")
        if self.slab not in ("whole", "single", "stack"):
            raise ValueError(f"slab {self.slab!r}: whole, single or stack")
        if self.edge not in ("drop", "keep"):
            raise ValueError(f"edge {self.edge!r}: drop or keep")
        if self.diameter_um <= 0 or self.spacing_um <= 0 or self.slab_um <= 0:
            raise ValueError("diameter, spacing and slab thickness must be positive")

    @property
    def radius(self):
        return self.diameter_um / 2

    def record(self) -> dict:
        return asdict(self)


def hex_lattice(x0, x1, y0, y1, spacing):
    """Visium's lattice: rows `spacing × √3/2` apart, every other row shifted by half a spacing."""
    dy = spacing * np.sqrt(3) / 2
    pts = []
    for i, y in enumerate(np.arange(y0, y1 + 1e-9, dy)):
        start = x0 + (spacing / 2 if i % 2 else 0.0)
        for x in np.arange(start, x1 + 1e-9, spacing):
            pts.append((x, y))
    return np.array(pts, float).reshape(-1, 2)


def disc_rect_area(cx, cy, r, x0, x1, y0, y1):
    """Area of the disc (cx, cy, r) inside the rectangle [x0, x1] × [y0, y1]: the integral of
    the clipped chord over x (adaptive quadrature, ~1e-10 relative)."""
    from scipy.integrate import quad
    a, b = max(x0, cx - r), min(x1, cx + r)
    if a >= b:
        return 0.0

    def chord(x):
        h = np.sqrt(max(r * r - (x - cx) ** 2, 0.0))
        return max(0.0, min(y1, cy + h) - max(y0, cy - h))
    # the chord has kinks where it meets the rectangle's edges: give quad the break points
    pts = [p for p in (cx, cx - np.sqrt(max(r * r - (y1 - cy) ** 2, 0)), cx + np.sqrt(max(r * r - (y1 - cy) ** 2, 0)),
                       cx - np.sqrt(max(r * r - (y0 - cy) ** 2, 0)), cx + np.sqrt(max(r * r - (y0 - cy) ** 2, 0)))
           if a < p < b]
    val, _ = quad(chord, a, b, points=pts or None, limit=200, epsabs=1e-10, epsrel=1e-12)
    return float(val)


def _slabs(z, spec, z_extent=None):
    if z is None:
        return [(None, None)]
    zmin, zmax = (float(np.nanmin(z)), float(np.nanmax(z))) if z_extent is None else map(float, z_extent)
    if spec.slab == "whole":
        return [(zmin, np.nextafter(zmax, np.inf))]
    if spec.slab == "single":
        mid = (zmin + zmax) / 2
        return [(mid - spec.slab_um / 2, mid + spec.slab_um / 2)]
    edges = np.arange(zmin, zmax + spec.slab_um, spec.slab_um)
    return [(lo, hi) for lo, hi in zip(edges[:-1], edges[1:], strict=True) if lo <= zmax]


def windows(cells: pd.DataFrame, spec: WindowSpec = WindowSpec(), extent=None, z_extent=None):
    """`cells`: x, y, [z], type (one row per cell). Returns (windows, members):
    - windows: window, slab, x, y, z_lo, z_hi, thickness_um, covered, cells, and one count
      column per type (`n:<type>`);
    - members: window, cell (the row of `cells`), for drill-down.

    `extent`: (x0, x1, y0, y1) of the tissue; default the cells' bounding box. `z_extent`:
    (z0, z1) of a 3D volume, for its slabs; default the cells' z range."""
    from scipy.spatial import cKDTree
    x, y = cells["x"].to_numpy(float), cells["y"].to_numpy(float)
    z = cells["z"].to_numpy(float) if "z" in cells.columns and cells["z"].notna().any() else None
    types = cells["type"].astype(str).to_numpy()
    if extent is None:
        extent = (float(x.min()), float(x.max()), float(y.min()), float(y.max()))
    x0, x1, y0, y1 = extent
    if spec.layout == "lattice":
        centres = hex_lattice(x0, x1, y0, y1, spec.spacing_um)
    else:
        centres = np.column_stack([x, y])
    r = spec.radius
    area = np.pi * r * r
    covered = np.array([disc_rect_area(cx, cy, r, x0, x1, y0, y1) / area for cx, cy in centres])
    keep = covered >= spec.min_covered - 1e-12 if spec.edge == "drop" else np.ones(len(centres), bool)
    tree = cKDTree(np.column_stack([x, y]))
    found = tree.query_ball_point(centres[keep], r + 1e-9 * max(1.0, r))
    names = sorted(set(types))
    rows, members = [], []
    wid = 0
    for (cx, cy), cov, idx in zip(centres[keep], covered[keep], found, strict=True):
        idx = np.asarray(idx, int)
        if len(idx):     # exactly within the radius (the tree's tolerance only guards rounding)
            idx = idx[(x[idx] - cx) ** 2 + (y[idx] - cy) ** 2 <= r * r]
        for s, (lo, hi) in enumerate(_slabs(z, spec, z_extent)):
            sel = idx if lo is None else idx[(z[idx] >= lo) & (z[idx] < hi)]
            counts = pd.Series(types[sel]).value_counts()
            rows.append({"window": wid, "slab": s, "x": float(cx), "y": float(cy),
                         "z_lo": None if lo is None else float(lo), "z_hi": None if hi is None else float(hi),
                         "thickness_um": None if lo is None else float(hi - lo), "covered": float(cov),
                         "cells": int(len(sel)), **{f"n:{t}": int(counts.get(t, 0)) for t in names}})
            members.append(pd.DataFrame({"window": wid, "cell": sel}))
            wid += 1
    w = pd.DataFrame(rows)
    m = pd.concat(members, ignore_index=True) if members else pd.DataFrame(columns=["window", "cell"])
    return w, m


def fractions(w: pd.DataFrame) -> pd.DataFrame:
    """Each window's composition as proportions (rows with no cells are NaN)."""
    cols = [c for c in w.columns if c.startswith("n:")]
    tot = w[cols].sum(axis=1)
    out = w[cols].div(tot.where(tot > 0), axis=0)
    out.columns = [c[2:] for c in cols]
    return out


def dataset_cells(frame: pd.DataFrame, hierarchy=None, depth=None) -> pd.DataFrame:
    """x, y, (z), type from an object table: the cells' labels, or atlas types at `depth`."""
    from .hierarchy import UNMAPPED, apply
    out = pd.DataFrame({"x": frame["centroid_x_um"].to_numpy(float), "y": frame["centroid_y_um"].to_numpy(float)})
    if "centroid_z_um" in frame.columns and frame["centroid_z_um"].notna().any():
        out["z"] = frame["centroid_z_um"].to_numpy(float)
    if hierarchy is not None:
        h, maps = hierarchy
        mapped, _ = apply(frame, maps, h)
        out["type"] = [h.at_depth(a, depth) if (a in h.nodes and depth) else a for a in mapped["atlas_type"]]
        out.loc[out["type"] == UNMAPPED, "type"] = UNMAPPED
    else:
        out["type"] = frame["cell_type"].fillna("(none)").astype(str).to_numpy()
    return out
