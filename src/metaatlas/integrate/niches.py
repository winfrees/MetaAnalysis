"""Niche types (extension E3, tasks E3.3 and E3.4): defined from window compositions, transferred
to other datasets, and kept as versioned records.

**Features.** Each window's composition (from `integrate.neighbourhoods`) at the chosen types,
transformed:
- `clr` (the default, as the plan says): the centred log-ratio with a pseudocount (0.5);
- `hellinger`: the square roots of the proportions.

A spot-sized window holds few cells (about 6 in a 2D section, 15 in a 50 µm cylinder), so most
types have 0 counts and a window's composition is noisy. On the niche tier the two transforms
were close:

| Measure | CLR | Hellinger |
|---|---|---|
| ARI, defined on 2D windows, k = 4 | 0.72 | 0.67 |
| ARI, defined jointly, on the 3D windows | 0.81 | 0.85 |

The stability rule chose the planted k = 4 under CLR and 3 under Hellinger. A
multinomial classifier that knows the true compositions (the best any method can do on
these windows) reaches ARI 0.78 on 2D and 0.94 on 3D windows. VV-NBH-03 and 04 are judged
against that ceiling. Windows with fewer than `min_cells` cells are left out of the
definition. Gene-programme scores (E3.3's second part)
come with Visium and Xenium RNA, later.

**Clustering.** k-means (k-means++ starts, `n_init` restarts, fixed seed) in the transformed space.

**Choosing k.** For each k in `k`, the stability: the mean adjusted Rand index between
clusterings of bootstrap resamples (each resample's centroids assign every window, so the ARI
is over all windows).
- **The rule:** the largest k whose stability is at least `min_stability` (0.8), as in
  consensus clustering; if none reaches it, the most stable.
- **Why not "the most stable k":** that rule favours too few niches, because merging two
  similar niches is very stable. On the niche tier it chose 3 for one seed (stability 0.99,
  against 0.81 for the planted 4).
- **Its limit:** the rule can split a real niche in two when the split is itself stable. On
  clean toy data, k = 4 had stability 0.85 against 1.0 for the true 3. So the stability of
  every k is reported with the definition. The chosen k is a suggestion.
- **The curator** decides, and can always give k.

**Joint definition** (the default when several modalities are given; §0 of the plan): each
modality's features are centred on their own mean before clustering, so the modality acts
as a batch. Each niche records the share of its windows from each modality.

**Transfer** (E3.4): a window gets the nearest centroid (in the same transform, centred like
its modality), with a confidence of 1 − d₁ / d₂ (d₁, d₂ the nearest and second-nearest
distances).
- **Unassigned windows:** a window is **unassigned** when its counts do not fit the niche's
  mean composition: a G-test of its cell counts against that composition, p < `unassigned_alpha`
  (default 0.001). Windows unlike any niche are not forced into one.
- **Why a test, not a distance:** the test knows how many cells a window holds. A 20-cell
  window of only T cells is clearly not an injury niche, while a 6-cell window may look odd by
  chance. A distance cut-off calibrated on small windows was too lenient for large ones.

**Records.** `NicheRegistry` keeps definitions in the store as `niches/<name>/<version>/
definition.json`. Registering the same content again gives the same version; other content
under the same name gets the next version. Every result cites `name@version`.
"""
from __future__ import annotations

import hashlib
import json
from dataclasses import asdict, dataclass, field
from pathlib import Path

import numpy as np
import pandas as pd

PSEUDOCOUNT = 0.5


# ---- features -------------------------------------------------------------------------------


def clr(counts: np.ndarray, pseudocount=PSEUDOCOUNT) -> np.ndarray:
    """Centred log-ratio of count rows (windows × types), with a pseudocount."""
    x = np.log(np.asarray(counts, float) + pseudocount)
    return x - x.mean(axis=1, keepdims=True)


def hellinger(counts: np.ndarray) -> np.ndarray:
    c = np.asarray(counts, float)
    return np.sqrt(c / np.clip(c.sum(1, keepdims=True), 1e-12, None))


def transform(counts, name="clr", pseudocount=PSEUDOCOUNT):
    if name == "hellinger":
        return hellinger(counts)
    if name == "clr":
        return clr(counts, pseudocount)
    raise ValueError(f"transform {name!r}: hellinger or clr")


def counts_of(w: pd.DataFrame, types) -> np.ndarray:
    """windows × types counts; a type a window's dataset never had is 0 cells (windows of
    several datasets concatenated have NaN there)."""
    return np.column_stack([w[f"n:{t}"].fillna(0).to_numpy(float) if f"n:{t}" in w.columns else np.zeros(len(w))
                            for t in types])


# ---- k-means and ARI (NumPy only) ---------------------------------------------------------------


def kmeans(X, k, seed=0, n_init=10, iters=300):
    """k-means with k-means++ starts; returns (centroids, labels, inertia) of the best start."""
    rng = np.random.default_rng(seed)
    best = None
    for _ in range(n_init):
        c = [X[rng.integers(len(X))]]
        for _ in range(1, k):
            d = np.min(((X[:, None, :] - np.array(c)[None]) ** 2).sum(-1), axis=1)
            c.append(X[rng.choice(len(X), p=d / d.sum())] if d.sum() > 0 else X[rng.integers(len(X))])
        c = np.array(c)
        for _ in range(iters):
            lab = ((X[:, None, :] - c[None]) ** 2).sum(-1).argmin(1)
            new = np.array([X[lab == j].mean(0) if (lab == j).any() else c[j] for j in range(k)])
            if np.allclose(new, c):
                break
            c = new
        lab = ((X[:, None, :] - c[None]) ** 2).sum(-1).argmin(1)
        inertia = float(((X - c[lab]) ** 2).sum())
        if best is None or inertia < best[2] - 1e-12:
            best = (c, lab, inertia)
    return best


def ari(a, b) -> float:
    """Adjusted Rand index of two labelings."""
    a, b = np.asarray(a), np.asarray(b)
    _, ai = np.unique(a, return_inverse=True)
    _, bi = np.unique(b, return_inverse=True)
    table = np.zeros((ai.max() + 1, bi.max() + 1))
    np.add.at(table, (ai, bi), 1)
    comb = lambda x: x * (x - 1) / 2  # noqa: E731
    s_ij, s_a, s_b = comb(table).sum(), comb(table.sum(1)).sum(), comb(table.sum(0)).sum()
    n = comb(len(a))
    exp = s_a * s_b / n if n else 0.0
    mx = (s_a + s_b) / 2
    return float((s_ij - exp) / (mx - exp)) if mx != exp else 1.0


def stability(X, k, seed=0, resamples=10, frac=0.8):
    """Mean ARI between the clusterings of bootstrap resamples (each assigning every window)."""
    rng = np.random.default_rng([seed, k])
    labs = []
    for _ in range(resamples):
        idx = rng.choice(len(X), int(frac * len(X)), replace=False)
        c, _, _ = kmeans(X[idx], k, seed=int(rng.integers(1 << 30)), n_init=4)
        labs.append(((X[:, None, :] - c[None]) ** 2).sum(-1).argmin(1))
    return float(np.mean([ari(labs[i], labs[j]) for i in range(len(labs)) for j in range(i + 1, len(labs))]))


# ---- the definition ------------------------------------------------------------------------------


@dataclass
class NicheDefinition:
    name: str
    types: list[str]
    centroids: list[list[float]]           # k × types, in the (modality-centred) transform
    p_unassigned: float                    # windows whose counts misfit their niche at p below this
    modality_means: dict[str, list[float]]  # CLR mean per modality (joint definition)
    names: list[str]                       # niche names (curator's, or "niche 1" …)
    mean_composition: list[list[float]]    # k × types, mean proportions of the niche's windows
    modality_share: list[dict]             # per niche: share of its windows from each modality
    settings: dict = field(default_factory=dict)
    stability: dict = field(default_factory=dict)
    version: int | None = None

    @property
    def k(self):
        return len(self.centroids)

    def content(self) -> dict:
        d = asdict(self)
        d.pop("version")
        return d

    def digest(self) -> str:
        return hashlib.sha256(json.dumps(self.content(), sort_keys=True, default=float).encode()).hexdigest()

    @property
    def ref(self):
        return f"{self.name}@{self.version}"

    def rename(self, names) -> NicheDefinition:
        """The curator's names for the niches, in order."""
        if len(names) != self.k:
            raise ValueError(f"{self.k} niches, {len(names)} names")
        return NicheDefinition(**{**asdict(self), "names": list(names), "version": None})


def define(windows_by_modality: dict, types, name="niches", k=(3, 4, 5, 6), min_cells=5, seed=0, joint=True,
           resamples=10, min_stability=0.8, unassigned_alpha=1e-3,
           transform_name="clr") -> tuple[NicheDefinition, pd.DataFrame]:
    """Define niche types from windows ({modality: windows frame}). Returns the definition and
    the training windows with their niche."""
    types = list(types)
    parts, feats, means = [], [], {}
    for mod, w in sorted(windows_by_modality.items()):
        w = w[w["cells"] >= min_cells]
        if w.empty:
            continue
        f = transform(counts_of(w, types), transform_name)
        mu = f.mean(0) if joint else np.zeros(len(types))
        means[mod] = mu.tolist()
        feats.append(f - mu)
        parts.append(w.assign(modality=mod))
    if not feats:
        raise ValueError("no window with enough cells to define niches")
    X = np.vstack(feats)
    train = pd.concat(parts, ignore_index=True)
    ks = [k] if isinstance(k, int) else list(k)
    stab = {int(kk): stability(X, kk, seed, resamples) for kk in ks if kk < len(X)} if len(ks) > 1 else {}
    if stab:
        above = [kk for kk, v in stab.items() if v >= min_stability]
        chosen = max(above) if above else max(stab, key=lambda kk: (round(stab[kk], 6), -kk))
    else:
        chosen = ks[0]
    c, lab, _ = kmeans(X, chosen, seed=seed)
    props = counts_of(train, types)
    props = props / props.sum(1, keepdims=True)
    order = np.argsort(-np.bincount(lab, minlength=chosen))           # niche 1 = the commonest
    remap = {int(o): i for i, o in enumerate(order)}
    lab = np.array([remap[int(x)] for x in lab])
    c = c[order]
    share = []
    for j in range(chosen):
        m = train.loc[lab == j, "modality"].value_counts(normalize=True)
        share.append({str(kk): float(v) for kk, v in m.items()})
    definition = NicheDefinition(
        name=name, types=types, centroids=c.tolist(), p_unassigned=unassigned_alpha, modality_means=means,
        names=[f"niche {j + 1}" for j in range(chosen)],
        mean_composition=[props[lab == j].mean(0).tolist() for j in range(chosen)], modality_share=share,
        settings={"k": ks, "min_cells": min_cells, "seed": seed, "joint": joint, "pseudocount": PSEUDOCOUNT,
                  "transform": transform_name, "method": "kmeans", "resamples": resamples,
                  "min_stability": min_stability},
        stability={str(kk): v for kk, v in stab.items()})
    return definition, train.assign(niche=[definition.names[j] for j in lab])


def assign(definition: NicheDefinition, w: pd.DataFrame, modality=None) -> pd.DataFrame:
    """Each window's niche (or "(unassigned)"), distance and confidence, by the nearest centroid."""
    f = transform(counts_of(w, definition.types), definition.settings.get("transform", "clr"),
                  definition.settings.get("pseudocount", PSEUDOCOUNT))
    if definition.settings.get("joint", True):
        mu = definition.modality_means.get(modality) if modality in definition.modality_means else f.mean(0)
        f = f - np.asarray(mu)
    c = np.asarray(definition.centroids)
    d = np.sqrt(((f[:, None, :] - c[None]) ** 2).sum(-1))
    o = np.argsort(d, axis=1)
    d1 = d[np.arange(len(d)), o[:, 0]]
    d2 = d[np.arange(len(d)), o[:, 1]] if c.shape[0] > 1 else np.full(len(d), np.inf)
    near = o[:, 0]
    # does each window's composition fit its niche? A G-test of its counts against the niche's mean
    # composition (smoothed, so a type never seen there is unlikely, not impossible)
    from scipy.stats import chi2
    counts = counts_of(w, definition.types)
    comp = np.asarray(definition.mean_composition)[near] + 1e-3
    comp = comp / comp.sum(1, keepdims=True)
    n = counts.sum(1, keepdims=True)
    with np.errstate(divide="ignore", invalid="ignore"):
        g = 2 * np.where(counts > 0, counts * np.log(counts / (n * comp)), 0.0).sum(1)
    p = chi2.sf(g, len(definition.types) - 1)
    out = w.copy()
    out["niche"] = [definition.names[j] if p[i] >= definition.p_unassigned else "(unassigned)"
                    for i, j in enumerate(near)]
    out["fit_p"] = p
    out["distance"] = d1
    with np.errstate(divide="ignore", invalid="ignore"):
        out["confidence"] = np.where(np.isfinite(d2) & (d2 > 0), 1 - d1 / d2, 1.0)
    out["definition"] = definition.ref if definition.version else definition.name
    return out


# ---- the registry -----------------------------------------------------------------------------------


class NicheRegistry:
    """Niche definitions as versioned records in the store (`niches/<name>/<version>/`)."""

    def __init__(self, root):
        self.root = Path(root)

    @classmethod
    def of(cls, catalog):
        if catalog.store_dir is None:
            raise ValueError("the catalogue has no store folder")
        return cls(Path(catalog.store_dir) / "niches")

    def versions(self, name) -> list[int]:
        p = self.root / name
        return sorted(int(x.name) for x in p.iterdir() if x.name.isdigit()) if p.exists() else []

    def register(self, definition: NicheDefinition, note="") -> NicheDefinition:
        dig = definition.digest()
        for v in self.versions(definition.name):
            if json.loads((self.root / definition.name / str(v) / "definition.json").read_text())["digest"] == dig:
                return self.get(f"{definition.name}@{v}")
        v = (self.versions(definition.name) or [0])[-1] + 1
        folder = self.root / definition.name / str(v)
        folder.mkdir(parents=True)
        (folder / "definition.json").write_text(json.dumps({"digest": dig, "note": note, **definition.content()},
                                                           indent=1, default=float) + "\n", encoding="utf-8")
        return self.get(f"{definition.name}@{v}")

    def get(self, ref) -> NicheDefinition:
        name, _, ver = str(ref).partition("@")
        vs = self.versions(name)
        if not vs:
            raise KeyError(f"no niche definition {name!r}")
        v = int(ver) if ver else vs[-1]
        if v not in vs:
            raise KeyError(f"no niche definition {name}@{v}")
        d = json.loads((self.root / name / str(v) / "definition.json").read_text(encoding="utf-8"))
        d.pop("digest")
        d.pop("note", None)
        return NicheDefinition(**d, version=v)
