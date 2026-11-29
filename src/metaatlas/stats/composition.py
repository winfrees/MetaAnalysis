"""Composition models (task M5.1, decision D4): are cell type proportions different between groups?

`counts` is a units × types table of cell counts (the composition summary of M4, pivoted).

- **propeller** (default): each unit's proportions are transformed (logit of (count + 0.5) /
  (total + 0.5 K), as speckle's propeller does, or arcsine square root), fitted with a linear
  model per type with covariates and batch; optionally (moderate=True) the residual variances
  are moderated across types as in limma's eBayes, which is anticonservative with few types
  (decision D15). Reports the difference on the transformed scale with its CI, and the
  ratio of the groups' mean proportions.
- **dirichlet-multinomial**: counts ~ DM(total, α), log α_k = X β_k, fitted by maximum
  likelihood. The estimate is the log ratio of each type's expected proportion α_k / Σα between
  the groups, with a delta-method Wald test and CI; the raw log-α coefficient is kept too.
- **bayesian** (scCODA-style): the same likelihood with a reference cell type whose effects are
  0, a spike-and-slab prior on the other types' effects (continuous relaxation: β = sigmoid(10 r)
  · b · σ), sampled with NUTS. Reports posterior means, 95% credible intervals and inclusion
  probabilities; "credible" effects are chosen so the expected Bayesian FDR is at most `fdr`.
  Needs numpyro (`pip install "metaatlas[bayes]"`).
"""
from __future__ import annotations

import warnings

import numpy as np
import pandas as pd
from scipy import optimize, special, stats

from . import linear
from .design import Design

MODELS = ("propeller", "dirichlet-multinomial", "bayesian")


def _counts_matrix(counts: pd.DataFrame, design: Design) -> pd.DataFrame:
    c = counts.reindex(design.units)
    if c.isna().any().any():
        missing = list(c.index[c.isna().any(axis=1)])
        raise ValueError(f"no counts for unit(s) {missing[:5]}")
    return c.astype(float)


def _group_means(props: pd.DataFrame, design: Design, a, b):
    g = design.groups.to_numpy()
    return props[g == a].mean(0), props[g == b].mean(0)


# ---- propeller ------------------------------------------------------------------------


def propeller(counts: pd.DataFrame, design: Design, a: str, b: str, transform="logit", moderate=False):
    c = _counts_matrix(counts, design)
    total = c.sum(1)
    props = c.div(total, axis=0)
    if transform == "logit":
        pseudo = (c + 0.5).div(total + 0.5 * c.shape[1], axis=0)
        y = np.log(pseudo / (1 - pseudo))
    elif transform == "asin":
        y = np.arcsin(np.sqrt(props))
    else:
        raise ValueError("transform is logit or asin")
    fit = linear.ols(y.to_numpy(), design.X.to_numpy())
    if moderate:
        fit = linear.moderate(fit)
    r = fit.contrast(design.contrast(a, b))
    pa, pb = _group_means(props, design, a, b)
    out = pd.DataFrame({"cell_type": c.columns, **{k: np.asarray(v) for k, v in r.items()},
                        f"proportion_{a}": pa.to_numpy(), f"proportion_{b}": pb.to_numpy()})
    with np.errstate(divide="ignore", invalid="ignore"):
        out["proportion_ratio"] = out[f"proportion_{a}"] / out[f"proportion_{b}"]
    out["model"] = "propeller"
    out["scale"] = f"{transform} proportion difference"
    out["warnings"] = ""
    if moderate:
        out.attrs["prior"] = {"df_prior": fit.df_prior, "s2_prior": fit.s2_prior}
    return out


# ---- Dirichlet-multinomial regression -------------------------------------------------


def _dm_negloglik(theta, X, C, n):
    p, K = X.shape[1], C.shape[1]
    B = theta.reshape(p, K)
    eta = np.clip(X @ B, -30, 30)
    A = np.exp(eta)
    S = A.sum(1)
    ll = (special.gammaln(S) - special.gammaln(n + S)
          + (special.gammaln(C + A) - special.gammaln(A)).sum(1))
    dA = A * ((special.digamma(S) - special.digamma(n + S))[:, None] + special.digamma(C + A) - special.digamma(A))
    grad = X.T @ dA
    return -ll.sum(), -grad.ravel()


def dm_fit(C, X, maxiter=2000):
    """Maximum-likelihood fit of DM regression. Returns (B p×K, covariance of vec(B), info)."""
    C, X = np.asarray(C, float), np.asarray(X, float)
    n = C.sum(1)
    p, K = X.shape[1], C.shape[1]
    props = (C + 0.5) / (C + 0.5).sum(1, keepdims=True)
    m, v = props.mean(0), props.var(0, ddof=1)
    # method-of-moments precision of a Dirichlet, as a start
    with np.errstate(divide="ignore", invalid="ignore"):
        phi = np.nanmedian(m * (1 - m) / np.maximum(v, 1e-12) - 1)
    phi = float(np.clip(phi if np.isfinite(phi) else 50.0, 1.0, 1e4))
    theta0 = np.zeros((p, K))
    theta0[0] = np.log(m * phi)
    res = optimize.minimize(_dm_negloglik, theta0.ravel(), args=(X, C, n), jac=True, method="L-BFGS-B",
                            options={"maxiter": maxiter, "gtol": 1e-8})
    info = {"converged": bool(res.success), "loglik": -float(res.fun), "message": str(res.message)}
    # numerical Hessian from the analytic gradient
    k = len(res.x)
    H = np.zeros((k, k))
    for i in range(k):
        h = 1e-5 * max(1.0, abs(res.x[i]))
        e = np.zeros(k)
        e[i] = h
        H[:, i] = (_dm_negloglik(res.x + e, X, C, n)[1] - _dm_negloglik(res.x - e, X, C, n)[1]) / (2 * h)
    H = (H + H.T) / 2
    try:
        cov = np.linalg.inv(H)
        info["hessian_ok"] = bool(np.all(np.linalg.eigvalsh(H) > 0))
    except np.linalg.LinAlgError:
        cov = np.full((k, k), np.nan)
        info["hessian_ok"] = False
    return res.x.reshape(p, K), cov, info


def _profile(design: Design, g: str) -> np.ndarray:
    """A design row for group g with the other terms at their mean."""
    x = design.X.mean(0).to_numpy().copy()
    for j, col in enumerate(design.X.columns):
        if col.startswith("group["):
            x[j] = 1.0 if col == f"group[{g}]" else 0.0
    x[0] = 1.0
    return x


def _log_expected_ratio(theta, p, K, xa, xb):
    """log E[p_k | a] − log E[p_k | b] for every k (E[p] = α / Σα)."""
    B = theta.reshape(p, K)
    la, lb = xa @ B, xb @ B
    return (la - np.logaddexp.reduce(la)) - (lb - np.logaddexp.reduce(lb))


def dirichlet_multinomial(counts: pd.DataFrame, design: Design, a: str, b: str, level=0.95):
    """The estimate is the log ratio of a type's expected proportion between the groups (other
    terms at their mean), which is what a composition change means; the raw coefficient of the
    type's log α (which also moves with the overall precision) is kept as `alpha_log_ratio`."""
    c = _counts_matrix(counts, design)
    X = design.X.to_numpy()
    B, cov, info = dm_fit(c.to_numpy(), X)
    p, K = B.shape
    cvec = design.contrast(a, b)
    xa, xb = _profile(design, a), _profile(design, b)
    theta = B.ravel()
    f0 = _log_expected_ratio(theta, p, K, xa, xb)
    J = np.zeros((K, len(theta)))
    for i in range(len(theta)):          # delta method: numerical Jacobian of the ratios
        h = 1e-6 * max(1.0, abs(theta[i]))
        e = np.zeros(len(theta))
        e[i] = h
        J[:, i] = (_log_expected_ratio(theta + e, p, K, xa, xb) - _log_expected_ratio(theta - e, p, K, xa, xb)) / (2 * h)
    vcov = J @ cov @ J.T
    rows = []
    q = stats.norm.ppf(0.5 + level / 2)
    props = c.div(c.sum(1), axis=0)
    pa, pb = _group_means(props, design, a, b)
    for k, t in enumerate(c.columns):
        idx = np.arange(p) * K + k
        raw = float(cvec @ B[:, k])
        raw_var = float(cvec @ cov[np.ix_(idx, idx)] @ cvec)
        est = float(f0[k])
        var = float(vcov[k, k])
        se = np.sqrt(var) if var > 0 else np.nan
        z = est / se if se and np.isfinite(se) else np.nan
        warn = []
        if not info["converged"]:
            warn.append(f"did not converge ({info['message']})")
        if not info["hessian_ok"]:
            warn.append("the likelihood is flat or not concave here: standard errors unreliable")
        rows.append({"cell_type": t, "estimate": est, "se": se, "statistic": z,
                     "p": 2 * stats.norm.sf(abs(z)) if np.isfinite(z) else np.nan,
                     "ci_low": est - q * se, "ci_high": est + q * se, "df": np.inf,
                     f"proportion_{a}": float(pa[t]), f"proportion_{b}": float(pb[t]),
                     "proportion_ratio": float(pa[t] / pb[t]) if pb[t] > 0 else np.nan,
                     "alpha_log_ratio": raw, "alpha_log_ratio_se": np.sqrt(raw_var) if raw_var > 0 else np.nan,
                     "model": "dirichlet-multinomial", "scale": "log ratio of expected proportion",
                     "warnings": "; ".join(warn)})
    out = pd.DataFrame(rows)
    out.attrs["fit"] = info
    return out


# ---- Bayesian (scCODA-style) ----------------------------------------------------------


def choose_reference(counts: pd.DataFrame) -> str:
    """scCODA's automatic reference: among types present in ≥ 95% of units, the one whose
    proportion varies least (coefficient of variation)."""
    props = counts.div(counts.sum(1), axis=0)
    present = (counts > 0).mean(0) >= 0.95
    cand = props.loc[:, present] if present.any() else props
    cv = cand.std(0) / cand.mean(0)
    return str(cv.idxmin())


_SAMPLERS: dict = {}
_FITS = [0]


def _sampler(P, K, ref, sharpness, warmup, samples, chains, units):
    """One compiled NUTS sampler per data shape and setting, reused across fits: building a new
    model for every fit makes JAX compile (and keep) it again each time, which in a calibration
    of hundreds of fits runs out of memory."""
    import jax
    import jax.numpy as jnp
    import numpyro
    import numpyro.distributions as dist
    from numpyro.infer import MCMC, NUTS
    key = (P, K, ref, sharpness, warmup, samples, chains, units)
    if key in _SAMPLERS:
        return _SAMPLERS[key]

    def model(Xn, C, n):
        alpha = numpyro.sample("alpha", dist.Normal(0, 5).expand([K]))
        sigma = numpyro.sample("sigma", dist.HalfCauchy(1.0).expand([P]))
        raw = numpyro.sample("b_raw", dist.Normal(0, 1).expand([P, K - 1]))
        ind_raw = numpyro.sample("ind_raw", dist.Normal(0, 1).expand([P, K - 1]))
        ind = numpyro.deterministic("ind", jax.nn.sigmoid(sharpness * ind_raw))
        beta = numpyro.deterministic("beta", ind * raw * sigma[:, None])
        full = jnp.concatenate([beta[:, :ref], jnp.zeros((P, 1)), beta[:, ref:]], axis=1)
        conc = jnp.exp(jnp.clip(alpha[None, :] + Xn @ full, -30, 30))
        numpyro.sample("y", dist.DirichletMultinomial(conc, total_count=n), obs=C)

    if len(_SAMPLERS) >= 8:
        _SAMPLERS.clear()
        jax.clear_caches()
    _SAMPLERS[key] = MCMC(NUTS(model, target_accept_prob=0.95), num_warmup=warmup, num_samples=samples,
                          num_chains=chains, chain_method="sequential", progress_bar=False, jit_model_args=True)
    return _SAMPLERS[key]


def bayesian(counts: pd.DataFrame, design: Design, a: str, b: str, reference: str | None = None,
             warmup=500, samples=1000, chains=2, seed=0, fdr=0.05, sharpness=10.0, level=0.95):
    try:
        import jax
        import jax.numpy as jnp
        from numpyro.diagnostics import summary
    except ImportError as e:
        raise ImportError('the Bayesian composition model needs numpyro: pip install "metaatlas[bayes]"') from e
    c = _counts_matrix(counts, design)
    types = list(c.columns)
    reference = reference or choose_reference(c)
    if reference not in types:
        raise ValueError(f"reference cell type {reference!r} is not one of {types}")
    ref = types.index(reference)
    # the contrast's second group is the reference level, so its column is the effect of a vs b
    X = design.X.copy()
    if design.reference != b:
        raise ValueError("the Bayesian model needs the contrast's second group as the design's reference "
                         f"({b!r}, not {design.reference!r}): build the design with reference={b!r}")
    col = list(X.columns).index(f"group[{a}]") - 1   # position among the non-intercept columns
    Xn = jnp.asarray(X.to_numpy()[:, 1:])
    C = jnp.asarray(c.to_numpy())
    n = jnp.asarray(c.to_numpy().sum(1))
    P, K = Xn.shape[1], len(types)

    mcmc = _sampler(P, K, ref, float(sharpness), int(warmup), int(samples), int(chains), C.shape[0])
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        mcmc.run(jax.random.PRNGKey(seed), Xn, C, n, extra_fields=("diverging",))
    post = mcmc.get_samples(group_by_chain=True)
    # numpyro compiles its sampling loop on every run; drop the compiled code now and then, or
    # memory grows by megabytes per fit (a calibration of hundreds of fits runs out of memory).
    # Not after every fit: that also drops the small kernels and makes each fit ~3x slower.
    _FITS[0] += 1
    if _FITS[0] % 20 == 0:
        _SAMPLERS.clear()
        jax.clear_caches()
    beta = np.asarray(post["beta"])[:, :, col, :]     # chains × draws × (K-1)
    ind = np.asarray(post["ind"])[:, :, col, :]
    flat = beta.reshape(-1, K - 1)
    summ = summary({"beta": beta}, prob=level)["beta"]
    div = int(np.asarray(mcmc.get_extra_fields()["diverging"]).sum())
    total_draws = chains * samples
    incl = (ind.reshape(-1, K - 1) > 0.5).mean(0)
    # Bayesian FDR: take effects in order of inclusion probability while the mean of (1 - p) stays ≤ fdr
    order = np.argsort(-incl)
    credible = np.zeros(K - 1, bool)
    for j in range(1, K):
        if (1 - incl[order[:j]]).mean() <= fdr:
            credible[order[:j]] = True
    warn = []
    if div > 0.01 * total_draws:
        warn.append(f"{div} divergent transitions of {total_draws}: the posterior may be unreliable")
    rhat = np.asarray(summ["r_hat"]) if chains > 1 else np.full(K - 1, np.nan)
    ess = np.asarray(summ["n_eff"])
    if chains > 1 and np.nanmax(rhat) > 1.01:
        warn.append(f"R-hat up to {np.nanmax(rhat):.3f} (> 1.01): chains disagree")
    if np.nanmin(ess) < 100:
        warn.append(f"effective sample size down to {np.nanmin(ess):.0f} (< 100)")
    lo, hi = np.quantile(flat, [0.5 - level / 2, 0.5 + level / 2], axis=0)
    props = c.div(c.sum(1), axis=0)
    pa, pb = _group_means(props, design, a, b)
    rows, j = [], 0
    for k, t in enumerate(types):
        base = {"cell_type": t, f"proportion_{a}": float(pa[t]), f"proportion_{b}": float(pb[t]),
                "proportion_ratio": float(pa[t] / pb[t]) if pb[t] > 0 else np.nan, "model": "bayesian",
                "scale": f"log ratio of Dirichlet α relative to {reference}", "warnings": "; ".join(warn)}
        if k == ref:
            rows.append({**base, "estimate": 0.0, "posterior_sd": 0.0, "ci_low": 0.0, "ci_high": 0.0,
                         "inclusion_probability": np.nan,
                         "credible": False, "reference": True, "r_hat": np.nan, "ess": np.nan})
            continue
        rows.append({**base, "estimate": float(flat[:, j].mean()), "posterior_sd": float(flat[:, j].std(ddof=1)),
                     "ci_low": float(lo[j]), "ci_high": float(hi[j]),
                     "inclusion_probability": float(incl[j]), "credible": bool(credible[j]), "reference": False,
                     "r_hat": float(rhat[j]), "ess": float(ess[j])})
        j += 1
    out = pd.DataFrame(rows)
    out.attrs["fit"] = {"reference": reference, "divergences": div, "draws": total_draws}
    return out


def fit(model: str, counts, design, a, b, **kw):
    if model == "propeller":
        return propeller(counts, design, a, b, **kw)
    if model == "dirichlet-multinomial":
        return dirichlet_multinomial(counts, design, a, b, **kw)
    if model == "bayesian":
        return bayesian(counts, design, a, b, **kw)
    raise ValueError(f"unknown composition model {model!r} ({', '.join(MODELS)})")
