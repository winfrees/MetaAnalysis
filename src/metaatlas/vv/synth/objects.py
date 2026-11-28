"""A small labelled 3D scene with known truth, for the adapter requirements (VV-IO-*).

Nine cells on a 3 × 3 grid, each with a nucleus inside (an ellipsoid), on an anisotropic
grid (Z 1 µm, Y and X 0.5 µm). Three channels: DAPI (bright in nuclei), CD68 (bright in
three cells), CD3 (bright in three others), each with background and noise. Two time
points; the second is 25% brighter. Nucleus i and cell i share the label number i, as in
IBIF napari's secondary objects.

`truth(labels, image, spacing)` computes what a measurement table must contain, with plain
NumPy (`bincount`, sorting), independently of the measurement code being checked (IBIF
napari uses scipy.ndimage, vtea-core scikit-image).
"""
from __future__ import annotations

import numpy as np
import pandas as pd

SHAPE = (10, 48, 48)
SPACING = (1.0, 0.5, 0.5)            # µm, Z Y X
CHANNELS = ("DAPI", "CD68", "CD3")
MACROPHAGES = (1, 5, 9)
T_CELLS = (2, 4, 8)


def scene(seed=7):
    """(nuclei, cells, image[T, C, Z, Y, X]) as uint16 arrays."""
    rng = np.random.default_rng(seed)
    z, y, x = np.indices(SHAPE)
    nuclei = np.zeros(SHAPE, np.uint16)
    cells = np.zeros(SHAPE, np.uint16)
    label = 0
    for gy in range(3):
        for gx in range(3):
            label += 1
            y0, x0 = gy * 16, gx * 16
            cells[1:9, y0 + 1:y0 + 15, x0 + 1:x0 + 15] = label
            cz, cy, cx = 4.5 + rng.uniform(-0.5, 0.5), y0 + 7.5 + rng.uniform(-1, 1), x0 + 7.5 + rng.uniform(-1, 1)
            rz, ry, rx = 2.6, 4.0 + rng.uniform(0, 1.5), 4.0 + rng.uniform(0, 1.5)
            inside = ((z - cz) / rz) ** 2 + ((y - cy) / ry) ** 2 + ((x - cx) / rx) ** 2 <= 1
            nuclei[inside] = label
    base = np.zeros((len(CHANNELS),) + SHAPE, float)
    base[0] = 100 + 900 * (nuclei > 0)
    for lab in MACROPHAGES:
        base[1][(cells == lab) & (nuclei == 0)] = 800
    for lab in T_CELLS:
        base[2][(cells == lab) & (nuclei == 0)] = 700
    base[1][base[1] == 0] = 120
    base[2][base[2] == 0] = 110
    image = np.stack([np.round(base * f + rng.normal(0, 30, base.shape)) for f in (1.0, 1.25)])
    return nuclei, cells, np.clip(image, 0, 65535).astype(np.uint16)


def truth(labels, image, spacing=SPACING, t=None):
    """Per object: voxels, volume (µm³), centroid Z/Y/X (µm) and per channel mean, median,
    min, max, std (population) and sum, computed with NumPy only."""
    labels = np.asarray(labels).ravel()
    ids = np.unique(labels)
    ids = ids[ids != 0]
    voxels = np.bincount(labels, minlength=ids.max() + 1)[ids]
    coords = np.indices(SHAPE).reshape(3, -1).astype(float)
    rows = {"label": ids, "voxels": voxels, "volume_um3": voxels * float(np.prod(spacing))}
    for k, axis in enumerate("zyx"):
        rows[f"centroid_{axis}_um"] = np.bincount(labels, coords[k], minlength=ids.max() + 1)[ids] / voxels * spacing[k]
    for c, name in enumerate(CHANNELS):
        v = np.asarray(image[c], float).ravel()
        s = np.bincount(labels, v, minlength=ids.max() + 1)[ids]
        mean = s / voxels
        sq = np.bincount(labels, v * v, minlength=ids.max() + 1)[ids] / voxels
        order = np.lexsort((v, labels))
        lab_sorted, v_sorted = labels[order], v[order]
        med, mn, mx = [], [], []
        for i in ids:
            vals = v_sorted[lab_sorted == i]
            med.append(float(np.median(vals)))
            mn.append(vals[0])
            mx.append(vals[-1])
        rows.update({f"{name} mean": mean, f"{name} median": med, f"{name} min": mn, f"{name} max": mx,
                     f"{name} std": np.sqrt(np.maximum(sq - mean ** 2, 0)), f"{name} sum": s})
    out = pd.DataFrame(rows)
    if t is not None:
        out.insert(0, "T", t)
    return out


def phenotype(cells_truth: pd.DataFrame):
    """The phenotype rule used in the typed-table fixture: CD68 or CD3 bright cells."""
    out = np.where(cells_truth["CD68 mean"] > 400, "Macrophage",
                   np.where(cells_truth["CD3 mean"] > 400, "T cell", "Other"))
    return pd.Series(out, index=cells_truth.index)
