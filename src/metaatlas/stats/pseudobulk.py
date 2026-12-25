"""Pseudobulk models for counts (extension E1, task E1.6): is a gene's expression in a cell type
different between groups of units (donors)?

The counts of every cell of one type in one unit are summed (the expression store's
`pseudobulk`), so the unit, not the cell, is the replicate. Each cell type is fitted
separately, over all its genes at once (the variance prior and the mean-variance trend are
estimated across genes). Two methods, each matched to its standard R implementation:

- **voom** (default): limma's voom, then a weighted linear model per gene and empirical Bayes
  moderation (`voom` → `lmFit` → `eBayes`, robust = FALSE, trend = FALSE). Log-CPM values are
  log2((count + 0.5) / (library + 1) × 10⁶). The mean-variance trend is a lowess curve (span
  0.5) of √σ against the mean log count. The weights are 1 / trend(fitted log count)⁴.
- **nb-ql**: a negative binomial GLM per gene with a common dispersion (Cox–Reid adjusted
  profile likelihood, as edgeR's `estimateGLMCommonDisp`), and quasi-likelihood F tests
  (edgeR's `glmQLFit` with `legacy = TRUE` and `abundance.trend = FALSE`, then `glmQLFTest`):
  - the QL dispersions are deviance / residual df, with fewer df for samples fitted at exactly 0;
  - they are squeezed towards a common prior (limma's `squeezeVar`);
  - F = LR / QL dispersion, with edgeR's Poisson bound.

Estimates are natural-log fold changes (group a over group b). For nb-ql they are the
unshrunk GLM coefficients, not edgeR's `prior.count`-shrunk `logFC`; the standard error is
|estimate| / √F.

**Missing genes (decision D17).** A gene that a unit's datasets do not measure is NaN in the
input. That gene is fitted on the units that measure it, and the units left out are counted in
its row. When units measure different gene sets (v1 and 5K panels), each unit's library size
is the sum over the genes that **every** unit measures. Otherwise a 5K library would be
inflated by genes a v1 unit cannot have.

**Normalisation.** By default the library sizes are scaled by edgeR's TMM factors
(`calcNormFactors`, method "TMM"). Without them, a large change in a highly expressed gene
(an injury marker in its own cell type) shifts every other gene the other way.
`normalize="none"` keeps the plain library sizes. With missing genes, each pair of units is
compared over the genes both measure.

**Filters.**
- **Units:** units with fewer than `min_cells` cells of the type are left out.
- **Genes:** a gene is fitted only where at least `min_units` units (default: the smaller
  group) have at least `min_count` counts. Other genes get a row with no test and the reason.
"""
from __future__ import annotations

import numpy as np
import pandas as pd
from scipy import optimize, special, stats

from .design import Design

METHODS = ("voom", "nb-ql")


# ---- limma's variance prior ---------------------------------------------------------------


def fit_f_dist(x, df1):
    """limma's fitFDist without a covariate: (scale s0², prior df d0) of the variances x with
    df1 degrees of freedom each (a scalar or one per value)."""
    x = np.asarray(x, float)
    df1 = np.broadcast_to(np.asarray(df1, float), x.shape)
    ok = np.isfinite(df1) & (df1 > 1e-15) & np.isfinite(x) & (x > -1e-15)
    if ok.sum() < 2:
        return (float(x[ok][0]) if ok.sum() == 1 else np.nan), 0.0
    x, df1 = np.maximum(x[ok], 0), df1[ok]
    m = np.median(x)
    m = 1.0 if m == 0 else m
    x = np.maximum(x, 1e-5 * m)
    e = np.log(x) - special.digamma(df1 / 2) + np.log(df1 / 2)
    emean = e.mean()
    evar = ((e - emean) ** 2).sum() / (len(e) - 1) - special.polygamma(1, df1 / 2).mean()
    if evar > 0:
        from .linear import trigamma_inverse
        d0 = 2 * float(trigamma_inverse(evar))
        return float(np.exp(emean + special.digamma(d0 / 2) - np.log(d0 / 2))), d0
    return float(x.mean()), np.inf


def squeeze_var(var, df):
    """limma's squeezeVar (robust = FALSE, no covariate): posterior variances."""
    var = np.asarray(var, float).copy()
    df = np.broadcast_to(np.asarray(df, float), var.shape)
    var[df == 0] = 0
    s0, d0 = fit_f_dist(var, df)
    if np.isinf(d0):
        return np.full_like(var, s0), s0, d0
    return (df * var + d0 * s0) / (df + d0), s0, d0


# ---- edgeR's TMM normalisation ----------------------------------------------------------------


def _tmm_pair(obs, ref, n_o, n_r, logratio_trim=0.3, sum_trim=0.05):
    from scipy.stats import rankdata
    with np.errstate(divide="ignore", invalid="ignore"):
        log_r = np.log2((obs / n_o) / (ref / n_r))
        abs_e = (np.log2(obs / n_o) + np.log2(ref / n_r)) / 2
        v = (n_o - obs) / n_o / obs + (n_r - ref) / n_r / ref
    fin = np.isfinite(log_r) & np.isfinite(abs_e)
    log_r, abs_e, v = log_r[fin], abs_e[fin], v[fin]
    if len(log_r) == 0 or np.max(np.abs(log_r)) < 1e-6:
        return 1.0
    n = len(log_r)
    lo_l = np.floor(n * logratio_trim) + 1
    hi_l = n + 1 - lo_l
    lo_s = np.floor(n * sum_trim) + 1
    hi_s = n + 1 - lo_s
    rl, ra = rankdata(log_r), rankdata(abs_e)
    keep = (rl >= lo_l) & (rl <= hi_l) & (ra >= lo_s) & (ra <= hi_s)
    num, den = np.nansum(log_r[keep] / v[keep]), np.nansum(1 / v[keep])
    f = num / den if den > 0 else np.nan
    return float(2 ** (0 if np.isnan(f) else f))


def tmm(Y, lib):
    """edgeR's calcNormFactors(method = "TMM") for genes × units counts; NaN = not measured
    (each pair compared over the genes both measure). Factors have geometric mean 1."""
    Y = np.asarray(Y, float)
    lib = np.asarray(lib, float)
    n = Y.shape[1]
    Y = Y[(np.where(np.isfinite(Y), Y, 0) > 0).any(1)]
    if len(Y) == 0 or n == 1:
        return np.ones(n)
    f75 = np.array([np.quantile(Y[np.isfinite(Y[:, j]), j], 0.75) for j in range(n)]) / lib
    ref = int(np.argmax(np.nansum(np.sqrt(Y), 0))) if np.median(f75) < 1e-20 else int(np.argmin(np.abs(f75 - f75.mean())))
    f = np.array([_tmm_pair(Y[:, j], Y[:, ref], lib[j], lib[ref]) for j in range(n)])
    return f / np.exp(np.mean(np.log(f)))


# ---- shared helpers -----------------------------------------------------------------------


def _patterns(mask):
    """Groups of genes (rows) with the same pattern of observed units."""
    keys = np.packbits(mask, axis=1)
    _, inv = np.unique(keys, axis=0, return_inverse=True)
    for k in np.unique(inv):
        rows = np.flatnonzero(inv == k)
        yield rows, mask[rows[0]]


def _null_space(c):
    c = np.asarray(c, float)[None, :]
    _, _, vt = np.linalg.svd(c)
    return vt[1:].T


def _wls(Y, W, X):
    """Weighted least squares per row of Y (genes × units) with weights W (same shape):
    beta (g × p), residual variance, and (XᵀWX)⁻¹ per gene."""
    XtWX = np.einsum("gn,np,nq->gpq", W, X, X)
    inv = np.linalg.inv(XtWX)
    beta = np.einsum("gpq,nq,gn,gn->gp", inv, X, W, Y)
    resid = Y - beta @ X.T
    n, p = X.shape
    s2 = (W * resid ** 2).sum(1) / (n - p) if n > p else np.full(len(Y), np.nan)
    return beta, s2, inv


def _lowess_fun(sx, sy, span):
    """R's lowess(sx, sy, f = span) as a function, linearly interpolated with the ends held
    (approxfun(rule = 2), ties averaged)."""
    from statsmodels.nonparametric.smoothers_lowess import lowess
    delta = 0.01 * (np.max(sx) - np.min(sx))
    fit = lowess(sy, sx, frac=span, it=3, delta=delta, return_sorted=True)
    ux, idx = np.unique(fit[:, 0], return_inverse=True)
    uy = np.bincount(idx, weights=fit[:, 1]) / np.bincount(idx)
    return lambda x: np.interp(x, ux, uy)


# ---- voom + limma -------------------------------------------------------------------------


def voom_limma(Y, lib, X, c, span=0.5, level=0.95):
    """Y: genes × units counts (NaN = not measured), lib: unit library sizes, X: design, c: the
    contrast. Returns per gene: estimate (log2 scale converted to natural log), se, t, p, df."""
    Y = np.asarray(Y, float)
    lib = np.asarray(lib, float)
    X = np.asarray(X, float)
    G, n = Y.shape
    p = X.shape[1]
    mask = np.isfinite(Y)
    y = np.log2((np.where(mask, Y, 0) + 0.5) / (lib + 1) * 1e6)
    # unweighted fit, for the trend
    sigma = np.full(G, np.nan)
    fitted = np.full((G, n), np.nan)
    df_res = np.zeros(G)
    for rows, m in _patterns(mask):
        if m.sum() <= p or np.linalg.matrix_rank(X[m]) < p:
            continue
        beta, s2, _ = _wls(y[np.ix_(rows, m)], np.ones((len(rows), m.sum())), X[m])
        sigma[rows] = np.sqrt(s2)
        fitted[np.ix_(rows, np.flatnonzero(m))] = beta @ X[m].T
        df_res[rows] = m.sum() - p
    amean = np.array([y[g, mask[g]].mean() if mask[g].any() else np.nan for g in range(G)])
    loglib = np.log2(lib + 1)
    mean_loglib = np.array([loglib[mask[g]].mean() if mask[g].any() else np.nan for g in range(G)])
    sx = amean + mean_loglib - np.log2(1e6)
    sy = np.sqrt(sigma)
    allzero = np.nansum(np.where(mask, Y, 0), 1) == 0
    use = np.isfinite(sx) & np.isfinite(sy) & ~allzero
    if (df_res > 0).sum() < 2 or use.sum() < 2:
        W = np.ones_like(y)
        warn = ["too few genes with replication for the voom trend: weights set to 1"]
    else:
        f = _lowess_fun(sx[use], sy[use], span)
        fitted_logcount = fitted + loglib - np.log2(1e6)
        W = 1 / f(fitted_logcount) ** 4
        warn = []
    # weighted fits and the contrast, per gene
    est, v, s2, df = (np.full(G, np.nan) for _ in range(4))
    for rows, m in _patterns(mask):
        if m.sum() <= p or np.linalg.matrix_rank(X[m]) < p:
            continue
        beta, s2_g, inv = _wls(y[np.ix_(rows, m)], W[np.ix_(rows, m)], X[m])
        est[rows] = beta @ c
        v[rows] = np.einsum("p,gpq,q->g", c, inv, c)
        s2[rows] = s2_g
        df[rows] = m.sum() - p
    ok = np.isfinite(s2)
    post = np.full(G, np.nan)
    s0, d0 = np.nan, 0.0
    if ok.any():
        post[ok], s0, d0 = squeeze_var(s2[ok], df[ok])
    df_total = np.minimum(df + d0, np.nansum(df[ok]))
    se = np.sqrt(post * v)
    with np.errstate(divide="ignore", invalid="ignore"):
        t = est / se
    pval = 2 * stats.t.sf(np.abs(t), df_total)
    q = stats.t.ppf(0.5 + level / 2, df_total)
    ln2 = np.log(2)
    return {"estimate": est * ln2, "se": se * ln2, "statistic": t, "p": pval,
            "ci_low": (est - q * se) * ln2, "ci_high": (est + q * se) * ln2, "df": df_total,
            "s2": s2, "s2_post": post, "s2_prior": s0, "df_prior": d0, "warnings": warn}


# ---- negative binomial GLM + quasi-likelihood -------------------------------------------------


def _nb_fit(Y, offset, X, disp, maxit=100, tol=1e-10):
    """Maximum likelihood NB (or Poisson, disp = 0) GLM per row: damped Newton (Fisher
    scoring) with step halving on the deviance. Y: g × n counts. Returns beta, mu, deviance."""
    G, n = Y.shape
    p = X.shape[1]
    beta = np.linalg.lstsq(X, (np.log((Y + 0.5) / np.exp(offset))).T, rcond=None)[0].T
    dev = _nb_deviance(Y, np.exp(beta @ X.T + offset), disp)
    for _ in range(maxit):
        mu = np.exp(beta @ X.T + offset)
        w = mu / (1 + disp * mu)
        score = np.einsum("gn,np->gp", (Y - mu) / (1 + disp * mu), X)
        info = np.einsum("gn,np,nq->gpq", w, X, X) + 1e-12 * np.eye(p)
        step = np.linalg.solve(info, score[..., None])[..., 0]
        lam = np.ones(G)
        new_beta = beta + step
        new_dev = _nb_deviance(Y, np.exp(np.clip(new_beta @ X.T + offset, -700, 700)), disp)
        for _ in range(30):                       # halve steps that raise the deviance
            bad = ~(new_dev <= dev + 1e-12)
            if not bad.any():
                break
            lam[bad] /= 2
            new_beta[bad] = beta[bad] + lam[bad, None] * step[bad]
            new_dev[bad] = _nb_deviance(Y[bad], np.exp(np.clip(new_beta[bad] @ X.T + offset, -700, 700)), disp)
        done = np.abs(dev - new_dev) < tol * (np.abs(new_dev) + 0.1)
        beta, dev = new_beta, np.minimum(new_dev, dev)
        if done.all():
            break
    mu = np.exp(np.clip(beta @ X.T + offset, -700, 700))
    return beta, mu, np.maximum(_nb_deviance(Y, mu, disp), 0)


def _nb_deviance(Y, mu, disp):
    with np.errstate(divide="ignore", invalid="ignore"):
        t1 = np.where(Y > 0, Y * np.log(Y / mu), 0.0)
        if disp == 0:
            unit = 2 * (t1 - (Y - mu))
        else:
            t2 = (Y + 1 / disp) * np.log((1 + disp * Y) / (1 + disp * mu))
            unit = 2 * (t1 - t2)
    return unit.sum(-1)


def _apl(Y, offset, X, disp):
    """Cox–Reid adjusted profile log-likelihood, summed over genes (edgeR's
    adjustedProfileLik, up to terms that do not depend on the dispersion)."""
    _, mu, _ = _nb_fit(Y, offset, X, disp)
    if disp == 0:
        ll = (Y * np.log(mu) - mu).sum()
    else:
        r = 1 / disp
        ll = (special.gammaln(Y + r) - special.gammaln(r) + Y * np.log(mu) + r * np.log(r)
              - (Y + r) * np.log(r + mu)).sum()
    w = mu / (1 + disp * mu)
    return ll - 0.5 * _logdet_floor(np.einsum("gn,np,nq->gpq", w, X, X)).sum()


def _logdet_floor(A, low=1e-10):
    """log det of each p × p matrix from an LDLᵀ factorisation whose diagonal is floored at
    `low`, as edgeR's Cox–Reid adjustment does: a group fitted at zero then adds a constant,
    not the log of a vanishing number that depends on how far the fit went."""
    G, p, _ = A.shape
    L = np.zeros_like(A)
    D = np.zeros((G, p))
    for j in range(p):
        d = A[:, j, j] - (L[:, j, :j] ** 2 * D[:, :j]).sum(1)
        d = np.where(np.isfinite(d) & (d >= low), d, low)
        D[:, j] = d
        L[:, j, j] = 1
        for i in range(j + 1, p):
            L[:, i, j] = (A[:, i, j] - (L[:, i, :j] * L[:, j, :j] * D[:, :j]).sum(1)) / d
    return np.log(D).sum(1)


def common_dispersion(Y, offset, X, interval=(0.0, 4.0), min_row_sum=5):
    """edgeR's estimateGLMCommonDisp (Cox–Reid): the dispersion maximising the summed
    adjusted profile likelihood, searched on its fourth root."""
    Y = Y[Y.sum(1) >= min_row_sum]
    if len(Y) == 0:
        raise ValueError("no genes with enough counts to estimate the dispersion")
    lo, hi = (v ** 0.25 for v in interval)
    res = optimize.minimize_scalar(lambda par: -_apl(Y, offset, X, par ** 4), bounds=(lo, hi), method="bounded",
                                   options={"xatol": 1e-8})
    return float(res.x ** 4)


def _resid_df(zero, X):
    """edgeR's .residDF: residual df with samples fitted at exactly zero taken out."""
    n, p = X.shape
    nz = zero.sum(1)
    df = np.full(len(zero), n - p, float)
    df[nz == n] = 0
    some = (nz > 0) & (nz < n)
    for g in np.flatnonzero(some):
        keep = ~zero[g]
        df[g] = max(keep.sum() - np.linalg.matrix_rank(X[keep]), 0)
    return df


def nb_ql(Y, lib, X, c, dispersion=None, level=0.95, sides=None):
    """Y: genes × units counts (NaN = not measured). Returns per gene: estimate (natural log),
    se, F, p, df, and the common dispersion. `sides` (+1 for units of group a, −1 for group
    b, 0 otherwise) marks genes with no counts on one side, whose fold change is infinite."""
    Y = np.asarray(Y, float)
    lib = np.asarray(lib, float)
    X = np.asarray(X, float)
    c = np.asarray(c, float)
    G, n = Y.shape
    p = X.shape[1]
    mask = np.isfinite(Y)
    offset = np.log(lib)
    warn = []
    if dispersion is None:
        full = mask.all(1)
        if full.sum() == 0:
            raise ValueError("no gene is measured in every unit: the common dispersion cannot be estimated")
        dispersion = common_dispersion(Y[full], offset, X)
    X0 = X @ _null_space(c)
    est, LR, s2, df = (np.full(G, np.nan) for _ in range(4))
    infinite = np.zeros(G, bool)
    mus = {}
    for rows, m in _patterns(mask):
        if m.sum() <= p or np.linalg.matrix_rank(X[m]) < p:
            continue
        Yg = Y[np.ix_(rows, m)]
        beta, mu, dev = _nb_fit(Yg, offset[m], X[m], dispersion)
        _, _, dev0 = _nb_fit(Yg, offset[m], X0[m], dispersion)
        est[rows] = beta @ c
        LR[rows] = np.maximum(dev0 - dev, 0)
        zero = (mu < 1e-4) & (Yg < 1e-4)
        # a gene with no counts in every unit of one side of the contrast has an infinite fold change
        side = np.asarray(sides)[m] if sides is not None else np.zeros(m.sum())
        for i in range(len(rows)):
            if (zero[i][side > 0].all() and (side > 0).any()) or (zero[i][side < 0].all() and (side < 0).any()):
                infinite[rows[i]] = True
        d = _resid_df(zero, X[m])
        with np.errstate(divide="ignore", invalid="ignore"):
            s2[rows] = np.where(d > 0, dev / d, 0)
        d[d < 0.99] = 0
        df[rows] = d
        for i, g in enumerate(rows):
            mus[g] = (mu[i], m)
    ok = np.isfinite(s2)
    post = np.full(G, np.nan)
    s0, d0 = np.nan, 0.0
    if ok.any():
        post[ok], s0, d0 = squeeze_var(s2[ok], df[ok])
    with np.errstate(divide="ignore", invalid="ignore"):
        F = LR / post
    df_total = np.minimum(d0 + df, ok.sum() * (n - p))
    pval = stats.f.sf(F, 1, df_total)
    # edgeR's Poisson bound: where the QL variance falls below the Poisson variance, the
    # p-value is no smaller than a Poisson LRT's
    below = [g for g in np.flatnonzero(ok) if np.any((1 + dispersion * mus[g][0]) * post[g] < 1)]
    for g in below:
        m = mus[g][1]
        Yg = Y[g:g + 1, m]
        _, _, dv = _nb_fit(Yg, offset[m], X[m], 0.0)
        _, _, dv0 = _nb_fit(Yg, offset[m], X0[m], 0.0)
        pval[g] = max(pval[g], float(stats.chi2.sf(max(dv0[0] - dv[0], 0), 1)))
    with np.errstate(divide="ignore", invalid="ignore"):
        se = np.abs(est) / np.sqrt(F)
    est = np.where(infinite, np.sign(est) * np.inf, est)
    se[infinite] = np.nan
    q = stats.t.ppf(0.5 + level / 2, df_total)
    return {"estimate": est, "se": se, "infinite": infinite, "statistic": F, "p": pval, "ci_low": est - q * se,
            "ci_high": est + q * se, "df": df_total, "dispersion": dispersion, "s2": s2,
            "s2_post": post, "s2_prior": s0, "df_prior": d0, "poisson_bound": len(below), "warnings": warn}


# ---- the model on a pseudobulk table --------------------------------------------------------


def shared_library(pb: pd.DataFrame) -> tuple[pd.Series, bool]:
    """Library size per unit × cell type. When units measure different genes, the sum over
    the genes every unit measures; else the store's library size. Returns (library, shared?)."""
    measured = pb[pb["counts"].notna()]
    per_unit = measured.groupby("unit")["gene"].apply(frozenset)
    if per_unit.nunique() <= 1:
        return pb.groupby(["unit", "cell_type"])["library_size"].first(), False
    common = frozenset.intersection(*per_unit)
    lib = measured[measured["gene"].isin(common)].groupby(["unit", "cell_type"])["counts"].sum()
    return lib, True


def fit(pb: pd.DataFrame, design: Design, a: str, b: str, method="voom", genes=None, min_cells=10,
        min_count=10, min_units=None, normalize="TMM", level=0.95) -> pd.DataFrame:
    """Per cell type × gene: the contrast a vs b. `pb`: the expression store's pseudobulk table
    (unit, cell_type, gene, counts, n_cells, library_size), with all genes so the trend and
    priors use them; `genes` limits the rows returned."""
    if method not in METHODS:
        raise ValueError(f"unknown pseudobulk method {method!r}; choose from {', '.join(METHODS)}")
    if normalize not in ("TMM", "none"):
        raise ValueError(f"unknown normalisation {normalize!r}; choose TMM or none")
    group_of = dict(zip(design.units, np.asarray(design.groups), strict=True))
    c = design.contrast(a, b)
    units = list(design.units)
    lib_all, shared = shared_library(pb)
    rows = []
    for ct, part in pb.groupby("cell_type", sort=True):
        notes = []
        if shared:
            notes.append("library sizes over the genes every unit measures (mixed panels)")
        ncell = part.groupby("unit")["n_cells"].max()
        keep = [u for u in units if ncell.get(u, 0) >= min_cells]
        dropped = [u for u in units if u not in keep]
        if dropped:
            notes.append(f"{len(dropped)} unit(s) with fewer than {min_cells} {ct} cells left out")
        idx = [units.index(u) for u in keep]
        X = design.X.to_numpy(float)[idx]
        grp = np.array([group_of[u] for u in keep])
        few = [f"{int((grp == g).sum())} in {g}" for g in (a, b) if (grp == g).sum() < 3]
        if few:
            notes.append(f"few units ({', '.join(few)}): the difference between units cannot be judged")
        wide = part.pivot_table(index="gene", columns="unit", values="counts", aggfunc="first", dropna=False)
        wide = wide.reindex(columns=keep)
        lib = np.array([lib_all.get((u, ct), np.nan) for u in keep], float)
        Y = wide.to_numpy(float)
        gnames = list(wide.index)
        # gene filter: enough units with enough counts
        n_need = min_units
        if n_need is None:
            n_need = max(1, min(int((grp == g).sum()) for g in (a, b)))
        enough = (np.where(np.isfinite(Y), Y, 0) >= min_count).sum(1) >= n_need
        testable = enough & (np.isfinite(Y).sum(1) > X.shape[1])
        base = {"cell_type": ct, "model": f"pseudobulk-{method}", "n_units": len(keep)}
        if len(keep) <= X.shape[1] or np.linalg.matrix_rank(X) < X.shape[1] or testable.sum() < 2:
            for g in (genes or gnames):
                rows.append({**base, "feature": g, "warnings": "; ".join(
                    notes + ["too few units or genes to fit this cell type"])})
            continue
        if normalize == "TMM":
            lib = lib * tmm(Y[testable], lib)
        if method == "voom":
            r = voom_limma(Y[testable], lib, X, c, level=level)
        else:
            sides = np.where(grp == a, 1, np.where(grp == b, -1, 0))
            r = nb_ql(Y[testable], lib, X, c, level=level, sides=sides)
        tested = np.array(gnames)[testable]
        res = {g: i for i, g in enumerate(tested)}
        for g in (genes if genes is not None else gnames):
            if g not in wide.index:
                rows.append({**base, "feature": g, "warnings": "; ".join(
                    notes + ["not measured in any unit of this comparison"])})
                continue
            gi = gnames.index(g)
            n_obs = int(np.isfinite(Y[gi]).sum())
            w = list(notes)
            if n_obs < len(keep):
                w.append(f"not measured in {len(keep) - n_obs} unit(s) (their panels lack it): left out, not 0")
            if g not in res:
                rows.append({**base, "feature": g, "n_measured": n_obs,
                             "warnings": "; ".join(w + [f"too few counts (fewer than {n_need} units with ≥ {min_count})"])})
                continue
            i = res[g]
            out = {k: float(r[k][i]) for k in ("estimate", "se", "statistic", "p", "ci_low", "ci_high", "df")}
            if "infinite" in r and r["infinite"][i]:
                w.append("no counts in every unit of one group: the fold change is infinite (the test is valid)")
            extra = {"dispersion": r["dispersion"]} if "dispersion" in r else {}
            rows.append({**base, "feature": g, "n_measured": n_obs, **out, **extra,
                         "df_prior": float(r["df_prior"]), "fold_change": float(np.exp(out["estimate"])),
                         "scale": "log fold change", "warnings": "; ".join(w + r["warnings"])})
    return pd.DataFrame(rows)
