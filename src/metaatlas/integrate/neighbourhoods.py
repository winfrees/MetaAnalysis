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


def _H(x, r):
    """An antiderivative of the half chord √(r² − x²)."""
    x = np.clip(x, -r, r)
    return 0.5 * (x * np.sqrt(np.maximum(r * r - x * x, 0.0)) + r * r * np.arcsin(x / r))


def _quadrant(a, b, r):
    """Area of the disc (0, 0, r) where X ≤ a and Y ≤ b (arrays), in closed form."""
    a, b = np.broadcast_arrays(np.asarray(a, float), np.asarray(b, float))
    A = np.clip(a, -r, r)
    c = np.sqrt(np.maximum(r * r - b * b, 0.0))
    lo, hi = -c, np.minimum(c, A)                       # the part of [-r, A] with |x| < c
    inner = np.where(hi > lo, _H(hi, r) - _H(lo, r), 0.0)
    width = np.where(hi > lo, hi - lo, 0.0)
    full = 2 * (_H(A, r) - _H(-r, r))                   # ∫ 2h over [-r, A]
    pos = full - (inner - b * width)                    # b ≥ 0: the chord is cut at b where h > b
    neg = inner + b * width                             # b < 0: only where h > −b, from −h to b
    out = np.where(b >= r, full, np.where(b >= 0, pos, np.where(b <= -r, 0.0, neg)))
    return np.where(a <= -r, 0.0, out)


def disc_rect_areas(cx, cy, r, x0, x1, y0, y1) -> np.ndarray:
    """Areas of discs (cx, cy arrays, radius r) inside the rectangle [x0, x1] × [y0, y1], exactly
    (closed form: four quadrant areas, each from the antiderivative of the chord)."""
    cx, cy = np.asarray(cx, float), np.asarray(cy, float)
    q = lambda a, b: _quadrant(a - cx, b - cy, r)  # noqa: E731
    return np.clip(q(x1, y1) - q(x0, y1) - q(x1, y0) + q(x0, y0), 0.0, np.pi * r * r)


def disc_rect_area(cx, cy, r, x0, x1, y0, y1):
    """Area of the disc (cx, cy, r) inside the rectangle [x0, x1] × [y0, y1]."""
    if x0 <= cx - r and cx + r <= x1 and y0 <= cy - r and cy + r <= y1:
        return float(np.pi * r * r)            # wholly inside
    return float(disc_rect_areas([cx], [cy], r, x0, x1, y0, y1)[0])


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
    covered = disc_rect_areas(centres[:, 0], centres[:, 1], r, x0, x1, y0, y1) / area
    inside = ((centres[:, 0] - r >= x0) & (centres[:, 0] + r <= x1) & (centres[:, 1] - r >= y0)
              & (centres[:, 1] + r <= y1))
    covered[inside] = 1.0
    keep = covered >= spec.min_covered - 1e-12 if spec.edge == "drop" else np.ones(len(centres), bool)
    tree = cKDTree(np.column_stack([x, y]))
    found = tree.query_ball_point(centres[keep], r + 1e-9 * max(1.0, r))
    names = sorted(set(types))
    code = pd.Categorical(types, categories=names).codes
    slabs = _slabs(z, spec, z_extent)
    meta, mw, mc = [], [], []
    wid = 0
    for (cx, cy), cov, idx in zip(centres[keep], covered[keep], found, strict=True):
        idx = np.asarray(idx, int)
        if len(idx):     # exactly within the radius (the tree's tolerance only guards rounding)
            idx = idx[(x[idx] - cx) ** 2 + (y[idx] - cy) ** 2 <= r * r]
        for s_i, (lo, hi) in enumerate(slabs):
            sel = idx if lo is None else idx[(z[idx] >= lo) & (z[idx] < hi)]
            meta.append((wid, s_i, float(cx), float(cy), lo, hi, float(cov)))
            mw.append(np.full(len(sel), wid))
            mc.append(sel)
            wid += 1
    mw = np.concatenate(mw) if mw else np.zeros(0, int)
    mc = np.concatenate(mc) if mc else np.zeros(0, int)
    counts = np.zeros((wid, len(names)), int)
    np.add.at(counts, (mw, code[mc]), 1)
    w = pd.DataFrame(meta, columns=["window", "slab", "x", "y", "z_lo", "z_hi", "covered"])
    lo_none = z is None
    w["z_lo"] = None if lo_none else w["z_lo"].astype(float)
    w["z_hi"] = None if lo_none else w["z_hi"].astype(float)
    w.insert(6, "thickness_um", None if lo_none else w["z_hi"] - w["z_lo"])
    w["cells"] = counts.sum(1)
    for j, t in enumerate(names):
        w[f"n:{t}"] = counts[:, j]
    m = pd.DataFrame({"window": mw, "cell": mc})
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
