"""Niche types (extension E3, tasks E3.3, E3.4 and E3.6): defined from window compositions,
transferred to other datasets, kept as versioned records, and counted per donor (`abundance`,
`concordance`).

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

(k-means alone, before the mixture refinement below). The stability rule chose the planted
k = 4 under CLR and 3 under Hellinger. VV-NBH-03 and 04 are judged against a multinomial
classifier that knows the true compositions, the best any method can do on these windows. Windows with fewer than `min_cells` cells are left out of the
definition. Gene-programme scores (E3.3's second part)
come with Visium and Xenium RNA, later.

**Clustering.** k-means (k-means++ starts, `n_init` restarts, fixed seed) in the transformed
space, then refined (`refine="em"`, the default) as a **multinomial mixture**: each niche is a
composition and a weight, fitted by EM from the k-means labels, with a window's niche its most
probable one. The mixture models a window's counts as cells drawn from its niche, so it weighs
a 6-cell window and a 20-cell one correctly; k-means in CLR space does not. On the niche tier,
the nearest CLR centroid moved about 0.1 of each donor's windows from healthy cortex to injury
(a healthy window with one macrophage looks injured in CLR). With the mixture, the niche
abundances are as close to the truth as an oracle that knows the planted compositions (VV-NBH-05).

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

**Transfer** (E3.4): with the mixture (`rule="likelihood"`, the default when the definition
has one), a window gets its most probable niche, with the posterior probability as confidence.
Without it (`rule="centroid"`), the nearest centroid in the same transform, centred like its
modality, with a confidence of 1 − d₁ / d₂ (d₁, d₂ the nearest and second-nearest distances).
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
    weights: list[float] = field(default_factory=list)   # the mixture's niche weights (refine="em")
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
           transform_name="clr", refine="em") -> tuple[NicheDefinition, pd.DataFrame]:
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
    counts = counts_of(train, types)
    props = counts / counts.sum(1, keepdims=True)
    weights = []
    if refine == "em":
        comp, weights, lab = mixture(counts, lab, chosen)
    elif refine is not None:
        raise ValueError(f"refine {refine!r}: em or None")
    order = np.argsort(-np.bincount(lab, minlength=chosen), kind="stable")   # niche 1 = the commonest
    remap = {int(o): i for i, o in enumerate(order)}
    lab = np.array([remap[int(x)] for x in lab])
    c = np.array([X[lab == j].mean(0) if (lab == j).any() else c[order][j] for j in range(chosen)])
    if refine == "em":
        comp, weights = comp[order], np.asarray(weights)[order]
    else:
        comp = np.array([props[lab == j].mean(0) for j in range(chosen)])
    share = []
    for j in range(chosen):
        m = train.loc[lab == j, "modality"].value_counts(normalize=True)
        share.append({str(kk): float(v) for kk, v in m.items()})
    definition = NicheDefinition(
        name=name, types=types, centroids=c.tolist(), p_unassigned=unassigned_alpha, modality_means=means,
        names=[f"niche {j + 1}" for j in range(chosen)],
        mean_composition=comp.tolist(), modality_share=share,
        settings={"k": ks, "min_cells": min_cells, "seed": seed, "joint": joint, "pseudocount": PSEUDOCOUNT,
                  "transform": transform_name, "method": "kmeans", "refine": refine, "resamples": resamples,
                  "min_stability": min_stability},
        stability={str(kk): v for kk, v in stab.items()}, weights=[float(x) for x in weights])
    return definition, train.assign(niche=[definition.names[j] for j in lab])


SMOOTH = 1e-3     # added to a niche's composition, so a type never seen there is unlikely, not impossible


def _log_composition(comp):
    p = np.asarray(comp, float) + SMOOTH
    return np.log(p / p.sum(1, keepdims=True))


def posterior(counts, comp, weights) -> np.ndarray:
    """windows × niches: each window's posterior probability of each niche under the mixture."""
    L = np.asarray(counts, float) @ _log_composition(comp).T + np.log(np.clip(weights, 1e-12, None))
    L -= L.max(1, keepdims=True)
    R = np.exp(L)
    return R / R.sum(1, keepdims=True)


def mixture(counts, labels, k, iters=500, tol=1e-8):
    """A multinomial mixture fitted by EM from hard labels. Returns (compositions k × types,
    weights, the most probable niche of each window)."""
    C = np.asarray(counts, float)
    R = np.eye(k)[np.asarray(labels, int)]
    for _ in range(iters):
        w = R.mean(0)
        P = R.T @ C
        P = P / np.clip(P.sum(1, keepdims=True), 1e-12, None)
        new = posterior(C, P, w)
        done = np.abs(new - R).max() < tol
        R = new
        if done:
            break
    w = R.mean(0)
    P = R.T @ C
    P = P / np.clip(P.sum(1, keepdims=True), 1e-12, None)
    return P, w, R.argmax(1)


def assign(definition: NicheDefinition, w: pd.DataFrame, modality=None, rule=None) -> pd.DataFrame:
    """Each window's niche (or "(unassigned)"), distance and confidence: by the mixture
    (rule "likelihood", the default when the definition has one) or the nearest centroid."""
    rule = rule or ("likelihood" if definition.weights else "centroid")
    if rule not in ("likelihood", "centroid"):
        raise ValueError(f"rule {rule!r}: likelihood or centroid")
    if rule == "likelihood" and not definition.weights:
        raise ValueError("this definition has no mixture (refine=None); use rule='centroid'")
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
    counts = counts_of(w, definition.types)
    if rule == "likelihood":
        R = posterior(counts, definition.mean_composition, definition.weights)
        near = R.argmax(1)
    # does each window's composition fit its niche? A G-test of its counts against the niche's mean
    # composition (smoothed)
    from scipy.stats import chi2
    comp = np.asarray(definition.mean_composition)[near] + SMOOTH
    comp = comp / comp.sum(1, keepdims=True)
    n = counts.sum(1, keepdims=True)
    with np.errstate(divide="ignore", invalid="ignore"):
        g = 2 * np.where(counts > 0, counts * np.log(counts / (n * comp)), 0.0).sum(1)
    p = chi2.sf(g, len(definition.types) - 1)
    out = w.copy()
    out["niche"] = [definition.names[j] if p[i] >= definition.p_unassigned else "(unassigned)"
                    for i, j in enumerate(near)]
    out["fit_p"] = p
    out["distance"] = d[np.arange(len(d)), near]
    if rule == "likelihood":
        out["confidence"] = R[np.arange(len(R)), near]
    else:
        with np.errstate(divide="ignore", invalid="ignore"):
            out["confidence"] = np.where(np.isfinite(d2) & (d2 > 0), 1 - d1 / d2, 1.0)
    out["rule"] = rule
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


# ---- abundance (E3.6) -----------------------------------------------------------------------------

UNASSIGNED = "(unassigned)"


def abundance(assigned: pd.DataFrame, definition: NicheDefinition, by=("donor", "modality")) -> pd.DataFrame:
    """Niche abundance per group of windows (default donor × modality), from assigned windows.

    One row per group and niche (every niche of the definition, 0 where a group has none):
    `windows`, `total` (the group's assigned windows), `proportion`, `unassigned` (the group's
    unassigned windows), `cells` (in the niche's windows), and `comp:<type>`, the niche's mean
    composition there (NA without windows). A group with no assigned window has NA proportions,
    never 0 (D17)."""
    by = list(by)
    names = list(definition.names)
    types = list(definition.types)
    cols = by + ["definition", "niche", "windows", "total", "proportion", "unassigned", "cells"] + \
        [f"comp:{t}" for t in types]
    if assigned.empty:
        return pd.DataFrame(columns=cols)
    a = assigned.copy()
    C = counts_of(a, types)
    tot = C.sum(1, keepdims=True)
    with np.errstate(divide="ignore", invalid="ignore"):
        F = np.where(tot > 0, C / tot, np.nan)
    for j, t in enumerate(types):
        a[f"comp:{t}"] = F[:, j]
    rows = []
    for key, part in a.groupby(by, sort=True, dropna=False):
        key = key if isinstance(key, tuple) else (key,)
        ok = part[part["niche"] != UNASSIGNED]
        total = len(ok)
        for n in names:
            mine = ok[ok["niche"] == n]
            row = dict(zip(by, key, strict=True))
            row.update({"definition": definition.ref if definition.version else definition.name, "niche": n,
                        "windows": len(mine), "total": total,
                        "proportion": len(mine) / total if total else np.nan,
                        "unassigned": int((part["niche"] == UNASSIGNED).sum()),
                        "cells": int(mine["cells"].sum()) if len(mine) else 0})
            for t in types:
                row[f"comp:{t}"] = float(mine[f"comp:{t}"].mean()) if len(mine) else np.nan
            rows.append(row)
    return pd.DataFrame(rows, columns=cols)


def as_long(ab: pd.DataFrame) -> pd.DataFrame:
    """The abundance in the long form of `integrate.concordance` (donor, modality, depth, node,
    count, total, proportion), niches as nodes at depth 0."""
    out = ab.rename(columns={"niche": "node", "windows": "count"})
    out = out[out["total"] > 0]
    return out.assign(depth=0)[["donor", "modality", "depth", "node", "count", "total", "proportion"]]


def concordance(ab: pd.DataFrame, a: str, b: str, scale="proportion", level=0.95) -> pd.DataFrame:
    """Niche concordance between two modalities over the donors measured in both: Lin's CCC,
    Bland–Altman and Pearson's r per niche (`integrate.concordance`)."""
    from .concordance import concordance as conc
    c = conc(as_long(ab), a, b, scale, level)
    if len(c):
        c = c.drop(columns="depth").rename(columns={"node": "niche"})
        c.insert(0, "definition", ab["definition"].iloc[0])
    return c


def dataset_windows(frame: pd.DataFrame, spec, hierarchy=None, depth=None, column="cell_type", z_extent=None):
    """The windows of one object table (`neighbourhoods.windows`), typed by `column` or by atlas
    types at `depth` through (hierarchy, mappings)."""
    from . import neighbourhoods as nb
    f = frame if column == "cell_type" else frame.assign(cell_type=frame[column])
    cells = nb.dataset_cells(f, hierarchy, depth)
    w, _ = nb.windows(cells, spec, z_extent=z_extent)
    return w
