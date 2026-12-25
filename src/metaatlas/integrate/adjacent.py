"""Adjacent sections (task E3.11): a Visium section compared spot by spot with an adjacent
imaging or Xenium section of the same specimen.

**The link** is in the catalogue: the Visium dataset's `adjacent` (the other dataset),
`adjacent_distance_um`, and optionally `adjacent_affine` (a 2 × 3 matrix from the Visium µm
frame to the adjacent one, read from `adjacent_transform` at import, e.g. IBIF napari's).

**Limits** (set per study, recorded with every result): sections at most `flag_um` apart are
compared; up to `refuse_um`, compared with a warning ("flagged"); beyond, not compared spot by
spot ("refused": only the per-donor comparison remains).

**Registration**, when no transform is given. Two images of the tissue in the Visium frame,
on a grid of `raster_um`, smoothed by `sigma_um`:
- the H&E's darkness (1 − luminance of the hires image), which shows tissue and nuclei;
- the adjacent section's cell density, sampled through the transform being estimated.

Their normalised cross-correlation (NCC) is maximised: centroids matched, rotations searched
within ±`max_rotation_deg` (step `rotation_step_deg`), then a similarity (rotation, scale,
shift) and a full affine refined with Nelder–Mead. Only cell positions are used, never cell
types or the deconvolution, so the comparison that follows is not circular.

**Uncertainty.** The NCC at the optimum (`score`), and the shift that lowers it by
`uncertainty_drop` of its value (`uncertainty_um`, from its curvature): a flat optimum is an
uncertain one. A pair scoring below `min_score` is flagged.

**Optional non-rigid** (`non_rigid`): on a grid of blocks (`block_um`), a local shift from
Lucas–Kanade on the two images, kept where the block has texture (its structure tensor's
smaller eigenvalue), interpolated smoothly (Gaussian weights, `block_um`), and added to the
affine. Where the tissue has no texture the affine stands.

**Per spot**, the adjacent cells mapped into the Visium frame and counted within the spot's
radius, typed at the integration's depth: `n:<type>`, `cells`, and `coverage` (the share of the
spot's footprint inside the adjacent tissue, from its density). Spots with coverage below
`min_coverage` are flagged as edge spots and left out of the comparisons.
"""
from __future__ import annotations

import numpy as np
import pandas as pd
from scipy import ndimage, optimize

SPOT_RADIUS_UM = 27.5


# ---- transforms -----------------------------------------------------------------------------


def apply(M, xy) -> np.ndarray:
    M = np.asarray(M, float)
    return np.asarray(xy, float) @ M[:, :2].T + M[:, 2]


def invert(M) -> np.ndarray:
    M = np.asarray(M, float)
    A = np.linalg.inv(M[:, :2])
    return np.c_[A, -A @ M[:, 2]]


def similarity(theta, scale, tx, ty, centre) -> np.ndarray:
    t = np.deg2rad(theta)
    R = scale * np.array([[np.cos(t), -np.sin(t)], [np.sin(t), np.cos(t)]])
    c = np.asarray(centre, float)
    return np.c_[R, c - R @ c + [tx, ty]]


# ---- images -------------------------------------------------------------------------------


class Grid:
    """Points on a regular grid in the Visium frame (µm)."""

    def __init__(self, x0, x1, y0, y1, step):
        self.step = float(step)
        self.xs = np.arange(x0, x1 + step / 2, step)
        self.ys = np.arange(y0, y1 + step / 2, step)
        X, Y = np.meshgrid(self.xs, self.ys)
        self.xy = np.c_[X.ravel(), Y.ravel()]
        self.shape = Y.shape


def he_darkness(image_path, um_per_px, grid: Grid, sigma_um) -> np.ndarray:
    """The H&E's darkness (0 white, 1 black), smoothed by `sigma_um`, at the grid's points."""
    from PIL import Image
    with Image.open(image_path) as img:
        g = np.asarray(img.convert("L"), float) / 255.0
    d = ndimage.gaussian_filter(1.0 - g, sigma_um / um_per_px)
    # pixel i has its centre at i·u µm
    rc = np.c_[grid.xy[:, 1] / um_per_px, grid.xy[:, 0] / um_per_px].T
    return ndimage.map_coordinates(d, rc, order=1, mode="constant", cval=0.0).reshape(grid.shape)


class Density:
    """The adjacent section's cell density in its own frame, smoothed, sampled at any points."""

    def __init__(self, xy, step, sigma_um, margin_um=None):
        xy = np.asarray(xy, float)
        margin = 4 * sigma_um if margin_um is None else margin_um
        self.x0, self.y0 = xy.min(0) - margin
        x1, y1 = xy.max(0) + margin
        self.step = float(step)
        nx, ny = int(np.ceil((x1 - self.x0) / step)) + 1, int(np.ceil((y1 - self.y0) / step)) + 1
        H, _, _ = np.histogram2d(xy[:, 1], xy[:, 0], bins=[ny, nx],
                                 range=[[self.y0 - step / 2, self.y0 + (ny - 0.5) * step],
                                        [self.x0 - step / 2, self.x0 + (nx - 0.5) * step]])
        self.img = ndimage.gaussian_filter(H / (step * step), sigma_um / step)
        self.level = float(np.percentile(self.img[self.img > 0], 50)) if (self.img > 0).any() else 0.0

    def at(self, xy) -> np.ndarray:
        return self._sample(self.img, xy)

    def _sample(self, img, xy) -> np.ndarray:
        xy = np.asarray(xy, float)
        rc = np.c_[(xy[:, 1] - self.y0) / self.step, (xy[:, 0] - self.x0) / self.step].T
        return ndimage.map_coordinates(img, rc, order=1, mode="constant", cval=0.0)

    def inside(self, xy, gap_um2=np.pi * SPOT_RADIUS_UM ** 2) -> np.ndarray:
        """Inside the tissue: density at least half the tissue's median, or in a gap enclosed by
        such tissue that is smaller than `gap_um2` (a spot's footprint). Cells are not evenly spaced,
        so small thin places are found all over a section. A hole a spot fits in is outside."""
        half = 0.5 * self.level
        lab, n = ndimage.label(self.img < half)
        small = np.r_[False, ndimage.sum_labels(np.ones_like(self.img), lab, np.arange(1, n + 1)) * self.step ** 2 < gap_um2]
        img = np.where(small[lab], half, self.img)
        return self._sample(img, xy) >= half * (1 - 1e-9)


def _ncc(a, b, mask=None):
    if mask is not None:
        a, b = a[mask], b[mask]
    a = a - a.mean()
    b = b - b.mean()
    den = np.sqrt((a * a).sum() * (b * b).sum())
    return float((a * b).sum() / den) if den > 0 else 0.0


# ---- registration -------------------------------------------------------------------------


def register(he: np.ndarray, grid: Grid, dens: Density, max_rotation_deg=45.0, rotation_step_deg=3.0,
             uncertainty_drop=0.01) -> dict:
    """The affine M (Visium µm -> adjacent µm) maximising the NCC of the H&E darkness and the
    adjacent density sampled through M. Returns matrix, score, uncertainty_um, rotation_deg,
    scale."""
    A = he.ravel()
    w = np.clip(A - np.percentile(A, 20), 0, None)
    cA = (grid.xy * w[:, None]).sum(0) / w.sum()
    yy, xx = np.nonzero(dens.img > 0.5 * dens.level)
    cB = np.c_[dens.x0 + xx * dens.step, dens.y0 + yy * dens.step].mean(0)

    def score(M):
        return _ncc(A, dens.at(apply(M, grid.xy)))

    # coarse: rotations about the H&E's centre of mass, centroids matched
    best = (-2.0, 0.0)
    for th in np.arange(-max_rotation_deg, max_rotation_deg + 1e-9, rotation_step_deg):
        M = similarity(th, 1.0, *(cB - cA), cA)
        s = score(M)
        if s > best[0]:
            best = (s, th)
    x0 = np.array([best[1], 0.0, *(cB - cA)])

    def f_sim(p):
        return -score(similarity(p[0], np.exp(p[1]), p[2], p[3], cA))
    r = optimize.minimize(f_sim, x0, method="Nelder-Mead",
                          options={"xatol": 1e-3, "fatol": 1e-7, "maxiter": 4000,
                                   "initial_simplex": x0 + np.vstack([np.zeros(4), np.diag([2.0, 0.02, 20.0, 20.0])])})
    M = similarity(r.x[0], np.exp(r.x[1]), r.x[2], r.x[3], cA)
    # full affine, about the centre of mass (well conditioned)
    M = _refine_affine(score, M, cA, -r.fun)
    s0 = score(M)
    # uncertainty: the shift lowering the NCC by `uncertainty_drop` of itself (curvature, both axes)
    h = 2.0
    curv = []
    for e in (np.array([h, 0.0]), np.array([0.0, h])):
        sp = score(np.c_[M[:, :2], M[:, 2] + e])
        sm = score(np.c_[M[:, :2], M[:, 2] - e])
        curv.append(max((2 * s0 - sp - sm) / h ** 2, 1e-12))
    unc = float(np.sqrt(2 * uncertainty_drop * abs(s0) / min(curv)))
    lin = M[:, :2]
    return {"matrix": M, "score": s0, "uncertainty_um": unc,
            "rotation_deg": float(np.degrees(np.arctan2(lin[1, 0] - lin[0, 1], lin[0, 0] + lin[1, 1]))),
            "scale": float(np.sqrt(abs(np.linalg.det(lin))))}


def _refine_affine(score, base, c, s_base):
    def f_aff(q):
        D = np.array([[1 + q[0], q[1], q[4]], [q[2], 1 + q[3], q[5]]])
        return -score(_compose(base, D, c))
    r = optimize.minimize(f_aff, np.zeros(6), method="Nelder-Mead",
                          options={"xatol": 1e-5, "fatol": 1e-8, "maxiter": 6000,
                                   "initial_simplex": np.vstack([np.zeros(6),
                                                                 np.diag([0.01, 0.01, 0.01, 0.01, 2.0, 2.0])])})
    if -r.fun >= s_base:
        D = np.array([[1 + r.x[0], r.x[1], r.x[4]], [r.x[2], 1 + r.x[3], r.x[5]]])
        return _compose(base, D, c)
    return np.asarray(base, float)


def _compose(M, D, c):
    """M after a small affine D applied about c in the Visium frame: p -> M(c + D(p - c))."""
    c = np.asarray(c, float)
    Dp = np.c_[D[:, :2], c - D[:, :2] @ c + D[:, 2]]
    return np.c_[M[:, :2] @ Dp[:, :2], M[:, :2] @ Dp[:, 2] + M[:, 2]]


def non_rigid(he: np.ndarray, grid: Grid, dens: Density, M, block_um=150.0, min_texture=0.05):
    """A smooth displacement field (µm, in the adjacent frame, added to M) from local
    Lucas–Kanade shifts on blocks with texture. Returns a function xy (Visium) -> shift."""
    A = he
    B = dens.at(apply(M, grid.xy)).reshape(grid.shape)
    a = (A - A.mean()) / (A.std() or 1.0)
    b = (B - B.mean()) / (B.std() or 1.0)
    gy, gx = np.gradient(b, grid.step)
    k = max(1, int(round(block_um / grid.step)))
    centres, shifts, weights = [], [], []
    for i in range(0, grid.shape[0] - k + 1, max(1, k // 2)):
        for j in range(0, grid.shape[1] - k + 1, max(1, k // 2)):
            sl = (slice(i, i + k), slice(j, j + k))
            Gx, Gy, Dt = gx[sl].ravel(), gy[sl].ravel(), (a[sl] - b[sl]).ravel()
            T = np.array([[Gx @ Gx, Gx @ Gy], [Gx @ Gy, Gy @ Gy]]) / Dt.size
            ev = np.linalg.eigvalsh(T)
            if ev[0] < min_texture / grid.step ** 2:
                continue
            d = np.linalg.solve(T, -np.array([Gx @ Dt, Gy @ Dt]) / Dt.size)   # the shift of b that matches a
            if np.hypot(*d) > block_um / 3:
                continue
            centres.append([grid.xs[j + k // 2], grid.ys[i + k // 2]])
            shifts.append(d)
            weights.append(ev[0])
    if not centres:
        return lambda xy: np.zeros((len(np.asarray(xy)), 2))
    C, Sh, Wt = np.asarray(centres), np.asarray(shifts), np.asarray(weights)
    L = M[:, :2]

    def field(xy):
        xy = np.asarray(xy, float)
        d2 = ((xy[:, None, :] - C[None]) ** 2).sum(-1)
        g = np.exp(-d2 / (2 * block_um ** 2)) * Wt
        s = g.sum(1, keepdims=True)
        local = np.divide(g @ Sh, s, out=np.zeros((len(xy), 2)), where=s > 1e-12 * Wt.max())
        # local is a shift in the Visium frame (moving the sample point); in the adjacent frame, through L
        return -local @ L.T
    return field


# ---- per spot --------------------------------------------------------------------------------


def spot_counts(spots_xy, cells_xy_visium, types, type_names, dens: Density, to_adjacent,
                radius=SPOT_RADIUS_UM) -> pd.DataFrame:
    """Each spot's adjacent cells (already mapped into the Visium frame) within `radius`, per
    type, with the footprint's coverage by the adjacent tissue."""
    from scipy.spatial import cKDTree
    spots_xy = np.asarray(spots_xy, float)
    found = cKDTree(np.asarray(cells_xy_visium, float)).query_ball_point(spots_xy, radius)
    ti = {t: i for i, t in enumerate(type_names)}
    tv = np.array([ti.get(t, -1) for t in types])
    C = np.zeros((len(spots_xy), len(type_names)), int)
    for s, idx in enumerate(found):
        idx = np.asarray(idx, int)
        idx = idx[tv[idx] >= 0]
        np.add.at(C[s], tv[idx], 1)
    # coverage: 19 points over the footprint, inside the adjacent tissue
    ang = np.linspace(0, 2 * np.pi, 12, endpoint=False)
    offs = np.r_[[[0.0, 0.0]], 0.5 * radius * np.c_[np.cos(ang[::2]), np.sin(ang[::2])],
                 radius * np.c_[np.cos(ang), np.sin(ang)]]
    pts = (spots_xy[:, None, :] + offs[None]).reshape(-1, 2)
    cov = dens.inside(to_adjacent(pts)).reshape(len(spots_xy), -1).mean(1)
    out = pd.DataFrame(C, columns=[f"n:{t}" for t in type_names])
    out.insert(0, "coverage", cov)
    out.insert(0, "cells", C.sum(1))
    return out


def status(distance_um, flag_um, refuse_um) -> str:
    if distance_um is None or not np.isfinite(distance_um):
        return "refused"
    if distance_um > refuse_um:
        return "refused"
    if distance_um > flag_um:
        return "flagged"
    return "ok"


# ---- comparison --------------------------------------------------------------------------


def ccc(x, y) -> float:
    """Lin's concordance correlation coefficient."""
    x, y = np.asarray(x, float), np.asarray(y, float)
    if len(x) < 2:
        return float("nan")
    vx, vy = x.var(), y.var()
    den = vx + vy + (x.mean() - y.mean()) ** 2
    return float(2 * ((x - x.mean()) * (y - y.mean())).mean() / den) if den > 0 else float("nan")


def compare(P: pd.DataFrame, counts: pd.DataFrame, compared: np.ndarray) -> tuple[pd.DataFrame, dict]:
    """Deconvolution proportions `P` (spots × types) against the adjacent cells' proportions
    (`counts`' `n:<type>` over `cells`), on the spots `compared`. Per type: ccc, r, mae and the
    means; overall: mae (mean over types) and the share of spots whose dominant type agrees."""
    types = list(P.columns)
    n = counts["cells"].to_numpy(float)
    Q = np.column_stack([counts.get(f"n:{t}", pd.Series(0, index=counts.index)).to_numpy(float) for t in types])
    Q = np.divide(Q, n[:, None], out=np.zeros_like(Q), where=n[:, None] > 0)
    X = P.to_numpy(float)[compared]
    Y = Q[compared]
    rows = []
    for j, t in enumerate(types):
        x, y = X[:, j], Y[:, j]
        r = float(np.corrcoef(x, y)[0, 1]) if len(x) > 2 and x.std() > 0 and y.std() > 0 else float("nan")
        rows.append({"type": t, "spots": int(len(x)), "ccc": ccc(x, y), "r": r,
                     "mae": float(np.abs(x - y).mean()) if len(x) else float("nan"),
                     "mean_deconvolution": float(x.mean()) if len(x) else float("nan"),
                     "mean_adjacent": float(y.mean()) if len(x) else float("nan")})
    agree = float((X.argmax(1) == Y.argmax(1)).mean()) if len(X) else float("nan")
    # chance: dominant types drawn independently from the two marginal distributions
    if len(X):
        px = np.bincount(X.argmax(1), minlength=len(types)) / len(X)
        py = np.bincount(Y.argmax(1), minlength=len(types)) / len(X)
        chance = float(px @ py)
    else:
        chance = float("nan")
    tab = pd.DataFrame(rows, columns=["type", "spots", "ccc", "r", "mae", "mean_deconvolution", "mean_adjacent"])
    return tab, {"spots_compared": int(len(X)), "mae": float(np.nanmean(tab["mae"])) if len(X) else float("nan"),
                 "dominant_agreement": agree, "dominant_chance": chance, "_Q": Q}


def to_visium(M, field=None):
    """The map from the adjacent frame back to the Visium frame (the affine's inverse, then the
    non-rigid field's, by fixed-point iteration)."""
    Mi = invert(M)
    if field is None:
        return lambda xy: apply(Mi, xy)

    def back(xy):
        xy = np.asarray(xy, float)
        p = apply(Mi, xy)
        for _ in range(3):
            p = apply(Mi, xy - field(p))
        return p
    return back
