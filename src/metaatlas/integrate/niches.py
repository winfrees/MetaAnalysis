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
definition. Gene-programme scores (E3.3's second part) split composition niches
in two where a programme's scores are bimodal within them (see `define`).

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
    # gene programmes (E3.3): their refs, each niche's mean and sd of every (centred) score, and each
    # modality's mean score; empty for a composition-only definition
    programmes: list[str] = field(default_factory=list)
    programme_means: list[list[float]] = field(default_factory=list)
    programme_sd: list[list[float]] = field(default_factory=list)
    programme_modality_means: dict[str, list[float]] = field(default_factory=dict)
    version: int | None = None

    @property
    def k(self):
        return len(self.centroids)

    def content(self) -> dict:
        d = asdict(self)
        d.pop("version")
        if not d["programmes"]:          # added in E3.3: composition-only definitions keep their digest
            for k in ("programmes", "programme_means", "programme_sd", "programme_modality_means"):
                d.pop(k)
        return d

    @property
    def programme_names(self) -> list[str]:
        return [r.partition("@")[0] for r in self.programmes]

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


def programme_matrix(w: pd.DataFrame, names) -> np.ndarray:
    """windows × programmes: the `p:<name>` scores, NaN where a window has none."""
    return np.column_stack([pd.to_numeric(w[f"p:{n}"], errors="coerce").to_numpy(float) if f"p:{n}" in w.columns
                            else np.full(len(w), np.nan) for n in names]) if names else np.zeros((len(w), 0))


def _design(counts):
    """Intercept and the proportions (the last type left out: they sum to 1)."""
    C = np.asarray(counts, float)
    n = np.clip(C.sum(1, keepdims=True), 1e-12, None)
    return np.hstack([np.ones((len(C), 1)), (C / n)[:, :-1]])


def adjust_for_composition(G, counts, beta=None):
    """Programme scores less what the window's composition predicts (a least-squares fit of each
    score on the type proportions, over the windows with scores), so a programme tells niches
    apart by the state of their cells, not by how many cells of a type they hold. Returns the
    adjusted scores and the coefficients (types + 1 × programmes)."""
    G = np.asarray(G, float)
    X = _design(counts)
    has = np.isfinite(G).all(1)
    if beta is None:
        beta = np.linalg.lstsq(X[has], G[has], rcond=None)[0] if has.sum() > X.shape[1] else \
            np.vstack([np.nanmean(G, 0)[None], np.zeros((X.shape[1] - 1, G.shape[1]))])
    return G - X @ np.asarray(beta), np.asarray(beta)


def define(windows_by_modality: dict, types, name="niches", k=(3, 4, 5, 6), min_cells=5, seed=0, joint=True,
           resamples=10, min_stability=0.8, unassigned_alpha=1e-3,
           transform_name="clr", refine="em", programmes=None,
           programme_weight=1.0, adjust=True, split_min_share=0.15,
           split_separation=1.5) -> tuple[NicheDefinition, pd.DataFrame]:
    """Define niche types from windows ({modality: windows frame}). Returns the definition and
    the training windows with their niche.

    `programmes` (E3.3): refs (name@version) of gene programmes whose scores the windows carry
    as `p:<name>` (RNA modalities only; others have none). They do not change the composition
    clustering. Each modality's scores are first regressed on the window's type proportions
    (`adjust`; the coefficients are kept) so that what remains is the cells' state, not their
    number. Then each composition niche is split in two where its windows' scores are two
    populations (`_split_by_programmes`: BIC, `split_min_share`, `split_separation`). The parts
    keep the niche's composition, so a window without RNA gets the pair's composition-equivalent
    group ("A | B"). In `assign`, the scores enter the posterior as a Gaussian per niche, with
    their log-likelihood × `programme_weight`.

    A joint mixture of composition and scores was tried first and failed on VV-NBH-12. At weight 1,
    EM merged the two niches even when started from the true labels; heavier weights broke the
    composition niches. The hierarchical split keeps the composition niches exact."""
    types = list(types)
    prefs = list(programmes or [])
    pnames = [r.partition("@")[0] for r in prefs]
    parts, feats, gfeats, means, pmeans, adj = [], [], [], {}, {}, {}
    for mod, w in sorted(windows_by_modality.items()):
        w = w[w["cells"] >= min_cells]
        if w.empty:
            continue
        f = transform(counts_of(w, types), transform_name)
        mu = f.mean(0) if joint else np.zeros(len(types))
        means[mod] = mu.tolist()
        feats.append(f - mu)
        G = programme_matrix(w, pnames)
        if pnames and np.isfinite(G).all(1).any():
            if adjust:        # per modality: the residual is centred, so it replaces the modality mean
                G, beta = adjust_for_composition(G, counts_of(w, types))
                adj[mod] = beta.tolist()
                pmeans[mod] = [0.0] * len(pnames)
            else:
                gm = np.nanmean(G, 0) if joint else np.zeros(len(pnames))
                pmeans[mod] = gm.tolist()
                G = G - gm
        gfeats.append(G)
        parts.append(w.assign(modality=mod))
    if not feats:
        raise ValueError("no window with enough cells to define niches")
    X = np.vstack(feats)
    G = np.vstack(gfeats) if pnames else np.zeros((len(X), 0))
    has_g = np.isfinite(G).all(1) & (G.shape[1] > 0)
    if pnames and not has_g.any():
        raise ValueError("no window has every programme's score (p:<name> columns)")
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
        weights = np.bincount(lab, minlength=chosen) / len(lab)
    names = [f"niche {j + 1}" for j in range(chosen)]
    gmu, gsd, splits, labels = [], [], [], [names[j] for j in lab]
    if pnames:
        comp, weights, c, names, gmu, gsd, splits, labels = _split_by_programmes(
            G, has_g, lab, np.asarray(comp), np.asarray(weights, float), c, names, pnames, seed,
            split_min_share, split_separation)
    share = []
    tl = np.asarray(labels, dtype=object)
    for n in names:
        m = train.loc[tl == n, "modality"].value_counts(normalize=True)
        share.append({str(kk): float(v) for kk, v in m.items()})
    definition = NicheDefinition(
        name=name, types=types, centroids=np.asarray(c).tolist(), p_unassigned=unassigned_alpha, modality_means=means,
        names=names, mean_composition=np.asarray(comp).tolist(), modality_share=share,
        settings={"k": ks, "min_cells": min_cells, "seed": seed, "joint": joint, "pseudocount": PSEUDOCOUNT,
                  "transform": transform_name, "method": "kmeans", "refine": refine, "resamples": resamples,
                  "min_stability": min_stability,
                  **({"programme_weight": programme_weight, "programme_adjust": adj,
                      "split_min_share": split_min_share, "split_separation": split_separation,
                      "splits": splits} if pnames else {})},
        stability={str(kk): v for kk, v in stab.items()}, weights=[float(x) for x in weights] if refine == "em" else [],
        programmes=prefs, programme_means=np.asarray(gmu).tolist() if pnames else [],
        programme_sd=np.asarray(gsd).tolist() if pnames else [], programme_modality_means=pmeans)
    return definition, train.assign(niche=labels)


def _em2(Z, R, iters=300, tol=1e-8):
    for _ in range(iters):
        w = np.clip(R.mean(0), 1e-12, None)
        mu = (R.T @ Z) / np.clip(R.sum(0), 1e-12, None)[:, None]
        var = (R[:, :, None] * (Z[:, None, :] - mu[None]) ** 2).sum(0) / np.clip(R.sum(0), 1e-12, None)[:, None]
        var = np.maximum(var, SD_FLOOR ** 2)
        L = np.log(w)[None] + (-0.5 * (Z[:, None, :] - mu[None]) ** 2 / var[None]
                               - 0.5 * np.log(2 * np.pi * var[None])).sum(-1)
        m = L.max(1, keepdims=True)
        new = np.exp(L - m)
        new /= new.sum(1, keepdims=True)
        done = np.abs(new - R).max() < tol
        R = new
        if done:
            break
    ll = float((m.ravel() + np.log(np.exp(L - m).sum(1))).sum())
    return mu, np.sqrt(var), R.mean(0), R, ll


def _two_gaussians(Z, seed, min_share=0.0):
    """Two Gaussians, each with its own (diagonal) variance, fitted by EM. Started from 2-means and from
    splits of each programme's scores at the 30th, 50th and 70th centiles; the best fit whose
    smaller part holds at least `min_share` wins (a lone outlier is otherwise a 'population').
    Returns means, sd, weights, responsibilities and the log-likelihood; and the one-Gaussian
    log-likelihood."""
    _, lab, _ = kmeans(Z, 2, seed=seed)
    starts = [lab] + [(Z[:, d] > np.quantile(Z[:, d], q)).astype(int)
                      for d in range(Z.shape[1]) for q in (0.3, 0.5, 0.7)]
    fits = [_em2(Z, np.eye(2)[s]) for s in starts if 0 < s.sum() < len(s)]
    ok = [f for f in fits if f[2].min() >= min_share] or fits
    mu, sd, w, R, ll2 = max(ok, key=lambda f: f[4])
    v1 = np.maximum(Z.var(0), SD_FLOOR ** 2)
    ll1 = float((-0.5 * (Z - Z.mean(0)) ** 2 / v1 - 0.5 * np.log(2 * np.pi * v1)).sum())
    return mu, sd, w, R, ll2, ll1


def _split_by_programmes(G, has_g, lab, comp, weights, c, names, pnames, seed, min_share, min_separation):
    """E3.3: each composition niche is split in two when its windows' (composition-adjusted)
    programme scores are two populations: two Gaussians (own variances) beat one by BIC, the smaller holds at
    least `min_share`, and their means are at least `min_separation` (rms) sds apart. The two parts
    keep the niche's composition (so imaging, without RNA, sees one composition-equivalent
    group); the higher is named "<niche> (<programme> high)"."""
    k = len(names)
    out_comp, out_w, out_c, out_names, gmu, splits = [], [], [], [], [], []
    labels = np.array([names[j] for j in lab], dtype=object)
    resid = []                                   # unsplit niches' deviations, for their pooled sd
    own = {}                                     # a split part's own sd
    for j in range(k):
        mine = (lab == j) & has_g
        Z = G[mine]
        split = None
        if len(Z) >= 20:
            mu, sd, w, R, ll2, ll1 = _two_gaussians(Z, seed + j, min_share)
            gain = 2 * (ll2 - ll1) - (2 * Z.shape[1] + 1) * np.log(len(Z))
            sep = np.abs(mu[0] - mu[1]) / np.sqrt((sd ** 2).mean(0))
            if gain > 0 and w.min() >= min_share and sep.max() >= min_separation:
                split = (mu, R, w, sep, sd)
        if split is None:
            out_comp.append(comp[j])
            out_w.append(weights[j])
            out_c.append(c[j])
            out_names.append(names[j])
            gmu.append(G[mine].mean(0) if mine.any() else np.zeros(G.shape[1]))
            resid.append(G[mine] - gmu[-1])
            continue
        mu, R, w, sep, sd = split
        p = int(np.argmax(sep))
        hi = int(np.argmax(mu[:, p]))
        lo = 1 - hi
        high = f"{names[j]} ({pnames[p]} high)"
        for part, nm in ((lo, names[j]), (hi, high)):
            out_comp.append(comp[j])
            out_w.append(weights[j] * w[part])
            out_c.append(c[j])
            out_names.append(nm)
            gmu.append(mu[part])
            own[len(out_names) - 1] = sd[part]
        idx = np.flatnonzero(mine)
        top = R.argmax(1)
        labels[idx[top == hi]] = high
        labels[(lab == j) & ~has_g] = f"{names[j]} | {high}"     # no scores: the composition-equivalent group
        splits.append({"niche": names[j], "high": high, "programme": pnames[p], "separation": float(sep[p]),
                       "share_high": float(w[hi]), "windows": int(len(Z))})
    r = np.vstack(resid) if resid else np.zeros((0, G.shape[1]))
    sd = np.sqrt(np.maximum((r ** 2).mean(0), SD_FLOOR ** 2)) if len(r) else np.ones(G.shape[1])
    gsd = [np.asarray(own.get(i, sd), float).tolist() for i in range(len(out_names))]
    return (np.array(out_comp), np.array(out_w), np.array(out_c), out_names, np.array(gmu), gsd, splits, list(labels))


SMOOTH = 1e-3     # added to a niche's composition, so a type never seen there is unlikely, not impossible


def _log_composition(comp):
    p = np.asarray(comp, float) + SMOOTH
    return np.log(p / p.sum(1, keepdims=True))


SD_FLOOR = 1e-3   # a programme's sd within a niche never below this (scores are log1p CP10k)


def _gauss_loglik(G, mu, sd) -> np.ndarray:
    """windows × niches: the programme scores' Gaussian log-likelihood (0 for a window without
    them, so it is judged on its composition alone)."""
    G = np.asarray(G, float)
    if G.size == 0 or np.asarray(mu).size == 0:
        return 0.0
    mu, sd = np.asarray(mu, float), np.maximum(np.asarray(sd, float), SD_FLOOR)
    has = np.isfinite(G).all(1)
    Z = (np.nan_to_num(G)[:, None, :] - mu[None]) / sd[None]
    L = (-0.5 * Z ** 2 - np.log(sd)[None] - 0.5 * np.log(2 * np.pi)).sum(-1)
    return np.where(has[:, None], L, 0.0)


def posterior(counts, comp, weights, G=None, gmu=None, gsd=None, gweight=1.0) -> np.ndarray:
    """windows × niches: each window's posterior probability of each niche under the mixture
    (with programme scores `G` where a window has them, E3.3, their log-likelihood × `gweight`)."""
    L = np.asarray(counts, float) @ _log_composition(comp).T + np.log(np.clip(weights, 1e-12, None))
    if G is not None and gmu is not None and np.asarray(gmu).size:
        L = L + gweight * _gauss_loglik(G, gmu, gsd)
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


def equivalent_groups(definition: NicheDefinition) -> list[list[int]]:
    """Niches that composition alone cannot tell apart: the two parts of each niche split by a
    programme (E3.3), which share its composition. Other niches are singletons."""
    names = list(definition.names)
    groups, seen = [], set()
    for sp in definition.settings.get("splits", []):
        if sp["niche"] in names and sp["high"] in names:
            g = sorted([names.index(sp["niche"]), names.index(sp["high"])])
            groups.append(g)
            seen.update(g)
    return sorted(groups + [[j] for j in range(len(names)) if j not in seen])


def group_name(definition: NicheDefinition, members) -> str:
    return " | ".join(definition.names[j] for j in members)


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
    labels = [definition.names[j] for j in near]
    comp = np.asarray(definition.mean_composition)[near]
    grouped = np.zeros(len(w), bool)
    if rule == "likelihood":
        G, has_g = None, np.zeros(len(w), bool)
        if definition.programmes:          # E3.3: programme scores where the window has them
            G = programme_matrix(w, definition.programme_names)
            has_g = np.isfinite(G).all(1)
            if has_g.any():
                adj = definition.settings.get("programme_adjust") or {}
                if adj:                 # the definition's own fit for this modality, else a fit here
                    G, _ = adjust_for_composition(G, counts, adj.get(modality))
                else:
                    gm = definition.programme_modality_means.get(modality) \
                        if definition.settings.get("joint", True) else None
                    G = G - (np.asarray(gm) if gm is not None else np.nanmean(G[has_g], 0))
        R = posterior(counts, definition.mean_composition, definition.weights, G,
                      definition.programme_means, definition.programme_sd,
                      definition.settings.get("programme_weight", 1.0))
        near = R.argmax(1)
        conf = R[np.arange(len(R)), near]
        labels = [definition.names[j] for j in near]
        comp = np.asarray(definition.mean_composition)[near]
        # without programme scores, niches that differ only in their programmes cannot be told
        # apart: they are merged into a composition-equivalent group, and reported as such
        if definition.programmes and (~has_g).any():
            groups = equivalent_groups(definition)
            Rg = np.column_stack([R[:, g].sum(1) for g in groups])
            Wt = np.asarray(definition.weights)
            gcomp = np.array([(np.asarray(definition.mean_composition)[g] * Wt[g, None]).sum(0) / Wt[g].sum()
                              for g in groups])
            for i in np.flatnonzero(~has_g):
                b = int(Rg[i].argmax())
                if len(groups[b]) > 1:
                    labels[i] = group_name(definition, groups[b])
                    comp[i] = gcomp[b]
                    conf[i] = Rg[i, b]
                    grouped[i] = True
    # does each window's composition fit its niche? A G-test of its counts against the niche's mean
    # composition (smoothed)
    from scipy.stats import chi2
    comp = comp + SMOOTH
    comp = comp / comp.sum(1, keepdims=True)
    n = counts.sum(1, keepdims=True)
    with np.errstate(divide="ignore", invalid="ignore"):
        g = 2 * np.where(counts > 0, counts * np.log(counts / (n * comp)), 0.0).sum(1)
    p = chi2.sf(g, len(definition.types) - 1)
    out = w.copy()
    out["niche"] = [labels[i] if p[i] >= definition.p_unassigned else "(unassigned)" for i in range(len(w))]
    out["fit_p"] = p
    out["distance"] = d[np.arange(len(d)), near]
    if definition.programmes:
        out["equivalent_group"] = grouped
    if rule == "likelihood":
        out["confidence"] = conf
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
    if not assigned.empty:          # composition-equivalent groups (E3.3) are counted as found
        names += sorted(set(assigned["niche"].astype(str)) - set(names) - {UNASSIGNED})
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
