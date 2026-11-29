"""Checks for the M5 requirements: the statistics (VV-H-02, VV-STAT-01 to 09, VV-PIPE-03).

Calibration is judged over many simulated studies (`metaatlas.stats.simulate`). A rate from R
simulated studies is accepted within 0.05 ± max(0.015, k × its binomial standard error), with
k = 2.17 for one rate and Bonferroni-adjusted when a criterion checks several rates at once (so
the criterion as a whole holds a calibrated model with 97% probability); the band widens
honestly when fewer studies are run (the number used is in the report). The reference values of VV-STAT-07 are R's (fixtures written by
scripts/make_stats_fixtures.py).
"""
from __future__ import annotations

import math
from importlib import resources
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats as sps

from ...stats import composition, features, multiple, simulate
from ...stats.agreement import agreement
from ...stats.design import build
from ...stats.power import analytic_t
from ...stats.spatial import enrichment
from . import Context, Result


def band(rate_target, reps, minimum=0.015, k=2.17, family=1):
    """The acceptance band of a simulated rate. k = 2.17 holds a calibrated rate with 97%
    probability; when one criterion checks `family` rates at once, k is Bonferroni-adjusted so
    the whole criterion still holds with 97% (else nine calibrated rates fail together 24% of
    the time)."""
    if family > 1:
        k = float(sps.norm.ppf(1 - 0.015 / family))
    half = max(minimum, k * math.sqrt(rate_target * (1 - rate_target) / reps))
    return rate_target - half, rate_target + half


def coverage_band(reps, target=0.95, minimum=0.02, family=1):
    return band(target, reps, minimum, family=family)


def widen(lo, hi, reps, planned, p=0.05, k=2.17):
    """A band the plan sets for `planned` simulated studies, widened when fewer are run."""
    extra = max(0.0, k * (math.sqrt(p * (1 - p) / reps) - math.sqrt(p * (1 - p) / planned)))
    return lo - extra, hi + extra


def binomial_tail(k, n, p):
    return sum(math.comb(n, j) * p ** j * (1 - p) ** (n - j) for j in range(k, n + 1))


def fdr_of(q, nonnull, level=0.05):
    rejected = q < level
    v = int((rejected & ~nonnull).sum())
    return v / max(1, int(rejected.sum()))


def _design(study, batch=(), reference="REF"):
    return build(study.design, ["REF", "AKI"], batch=list(batch), reference=reference)


def _target_row(r, target):
    return r[r["cell_type"] == target].iloc[0]


# ---- VV-H-02 --------------------------------------------------------------------------


def h02_metrics(ctx: Context) -> Result:
    res = Result()
    lo, hi = band(0.05, 1000)
    res.add("the rate band at R = 1000 is the plan's [0.035, 0.065]", abs(lo - 0.035) < 1e-12 and abs(hi - 0.065) < 1e-12,
            f"[{lo:.4f}, {hi:.4f}]", "[0.035, 0.065]")
    q = np.array([0.001, 0.01, 0.04, 0.2, 0.03, 0.5])
    nonnull = np.array([True, True, False, False, True, False])
    res.add("false discovery proportion: 1 false of 4 rejected = 0.25", fdr_of(q, nonnull) == 0.25, fdr_of(q, nonnull), 0.25)
    res.add("binomial tail P(X ≥ 2), X ~ Bin(3, 0.5) = 0.5", abs(binomial_tail(2, 3, 0.5) - 0.5) < 1e-15,
            binomial_tail(2, 3, 0.5), 0.5)
    p = np.array([0.01, 0.04, 0.03, 0.2])
    want_bh = np.array([0.04, 0.0533333333, 0.0533333333, 0.2])
    want_holm = np.array([0.04, 0.09, 0.09, 0.2])
    ok = np.allclose(multiple.bh(p), want_bh) and np.allclose(multiple.holm(p), want_holm)
    res.add("Benjamini–Hochberg and Holm adjust a hand-worked example correctly", ok,
            f"BH {np.round(multiple.bh(p), 4).tolist()}; Holm {np.round(multiple.holm(p), 4).tolist()}",
            f"{want_bh.round(4).tolist()}; {want_holm.tolist()}")
    a = analytic_t(15, 0.0, 0.15)
    res.add("analytic power at no effect equals alpha", abs(a - 0.05) < 1e-9, f"{a:.6f}", "0.05")
    return res


# ---- VV-STAT-01 / 02 ------------------------------------------------------------------


def stat01_type1(ctx: Context) -> Result:
    res = Result()
    R = int(ctx.limits["stat_reps"])
    RB = int(ctx.limits["stat_bayes_reps"])
    rows = []
    rng = np.random.default_rng([ctx.spec.seed, 51])
    for n in (8, 15, 30):
        hits = []
        for _ in range(R):
            s = simulate.composition_logit(rng, n, 0.0)
            hits.append(_target_row(composition.propeller(s.counts, _design(s), "AKI", "REF"), s.target)["p"] < 0.05)
        rows.append(("propeller", n, R, float(np.mean(hits))))
    # reported, not gated: with limma-style moderation across only six types, the most variable
    # type's variance is shrunk towards the others' and its test is anticonservative (D15)
    hits = []
    for _ in range(R):
        s = simulate.composition_logit(rng, 8, 0.0)
        hits.append(_target_row(composition.propeller(s.counts, _design(s), "AKI", "REF", moderate=True), s.target)["p"] < 0.05)
    moderated = float(np.mean(hits))
    hits = []
    for _ in range(R):
        s = simulate.composition_dm(rng, 15)
        hits.append(_target_row(composition.dirichlet_multinomial(s.counts, _design(s), "AKI", "REF"), "Macrophage")["p"] < 0.05)
    rows.append(("dirichlet-multinomial", 15, R, float(np.mean(hits))))
    for n in (8, 15, 30):
        hits = []
        for _ in range(R):
            s = simulate.features(rng, n, 0.0, datasets=(1, 1), dataset_sd=0.0)
            hits.append(features.donor_mean(s.unit_values, _design(s), "AKI", "REF")["p"] < 0.05)
        rows.append(("feature donor-mean", n, R, float(np.mean(hits))))
    hits = []
    for _ in range(R):
        s = simulate.features(rng, 15, 0.0)
        hits.append(features.mixed(s.dataset_values, _design(s), "AKI", "REF")["p"] < 0.05)
    rows.append(("feature mixed", 15, R, float(np.mean(hits))))
    RS = int(ctx.limits["stat_spatial_reps"])
    hits = []
    for _ in range(RS):
        s = simulate.composition_logit(rng, 15, 0.0)
        z = []
        for _ in range(len(s.design)):
            pts, lab = simulate.spatial_null(rng, 300)
            z.append(enrichment(pts, lab, "Macrophage", "PT", 30.0, 50, rng)["z"])
        d = _design(s)
        from ...stats import linear
        fit = linear.ols(np.asarray(z), d.X.to_numpy())
        hits.append(float(fit.contrast(d.contrast("AKI", "REF"))["p"][0]) < 0.05)
    rows.append(("spatial z", 15, RS, float(np.mean(hits))))
    t = pd.DataFrame(rows, columns=["model", "n_per_group", "reps", "rejection_rate"])
    t["band"] = [band(0.05, r, family=len(t)) for r in t.reps]
    t["ok"] = [b[0] <= x <= b[1] for x, b in zip(t.rejection_rate, t.band, strict=True)]
    res.tables["stat01_frequentist"] = t.assign(band=t.band.map(lambda b: f"[{b[0]:.3f}, {b[1]:.3f}]"))
    res.metrics["propeller_moderated_n8_rate"] = moderated
    res.notes.append(f"propeller with moderation (not the default, not gated), n=8: rejection rate {moderated:.3f} "
                     f"(R = {R}); see decision D15")
    res.add("type I error at α = 0.05 within the band for every frequentist model and design size", t.ok.all(),
            "; ".join(f"{r.model} n={r.n_per_group}: {r.rejection_rate:.3f}" for r in t.itertuples()),
            f"0.05 ± max(0.015, k SE), k = {sps.norm.ppf(1 - 0.015 / len(t)):.2f} for {len(t)} rates (R = {R})")
    credible = []
    for i in range(RB):
        s = simulate.composition_dm(rng, 15)
        r = composition.bayesian(s.counts, _design(s), "AKI", "REF", reference="PT",
                                 warmup=int(ctx.limits["bayes_warmup"]), samples=int(ctx.limits["bayes_samples"]),
                                 chains=1, seed=i)
        credible.append(bool(_target_row(r, "Macrophage")["credible"]))
    rate = float(np.mean(credible))
    upper = widen(0.0, 0.07, RB, 200)[1]
    res.add("Bayesian model: rate of credible effects under the null", rate <= upper, f"{rate:.3f} (R = {RB})",
            f"≤ {upper:.3f}")
    res.metrics["bayes_null_rate"] = rate
    return res


def stat02_pseudoreplication(ctx: Context) -> Result:
    res = Result()
    R = int(ctx.limits["stat_reps"])
    rng = np.random.default_rng([ctx.spec.seed, 52])
    ours, naive = [], []
    for _ in range(R):
        s = simulate.features(rng, 15, 0.0, donor_sd=0.15, datasets=(1, 1), dataset_sd=0.0, cells=(80, 200))
        ours.append(features.donor_mean(s.unit_values, _design(s), "AKI", "REF")["p"] < 0.05)
        c = s.cells
        naive.append(sps.ttest_ind(np.log(c.loc[c.group == "AKI", "value"]), np.log(c.loc[c.group == "REF", "value"]),
                                   equal_var=False).pvalue < 0.05)
    lo, hi = band(0.05, R)
    r1, r2 = float(np.mean(ours)), float(np.mean(naive))
    res.add("the donor-level model keeps type I error within the band", lo <= r1 <= hi, f"{r1:.3f}", f"[{lo:.3f}, {hi:.3f}]")
    res.add("a test on pooled cells (the naive control) has an inflated type I error", r2 > 0.2, f"{r2:.3f}", "> 0.2")
    return res


# ---- VV-STAT-03 -----------------------------------------------------------------------


def _logit_truth(rng, effect, sd, n=200000):
    """E[logit p | AKI] − E[logit p | REF] of the target under composition_logit (large sample)."""
    k = simulate.TYPES.index("Macrophage")
    base = math.log(simulate.BASE[k] / (1 - simulate.BASE[k]))
    return float(np.mean(base + effect + rng.normal(0, sd, n)) - np.mean(base + rng.normal(0, sd, n)))


def stat03_coverage(ctx: Context) -> Result:
    res = Result()
    R = int(ctx.limits["stat_reps"])
    RB = int(ctx.limits["stat_bayes_reps"])
    rng = np.random.default_rng([ctx.spec.seed, 53])
    rows = []
    cov = []
    for _ in range(R):
        s = simulate.features(rng, 15, 0.2, datasets=(1, 1), dataset_sd=0.0)
        r = features.donor_mean(s.unit_values, _design(s), "AKI", "REF")
        cov.append(r["ci_low"] <= 0.2 <= r["ci_high"])
    rows.append(("feature donor-mean", 0.2, R, float(np.mean(cov))))
    cov = []
    for _ in range(R):
        s = simulate.features(rng, 15, 0.2)
        r = features.mixed(s.dataset_values, _design(s), "AKI", "REF")
        cov.append(r["ci_low"] <= 0.2 <= r["ci_high"])
    rows.append(("feature mixed", 0.2, R, float(np.mean(cov))))
    truth = _logit_truth(rng, 0.5, 0.3)
    cov = []
    for _ in range(R):
        s = simulate.composition_logit(rng, 15, 0.5, sd=0.3, cells=(20000, 30000))
        r = _target_row(composition.propeller(s.counts, _design(s), "AKI", "REF", moderate=False), s.target)
        cov.append(r["ci_low"] <= truth <= r["ci_high"])
    rows.append(("propeller (no moderation)", round(truth, 4), R, float(np.mean(cov))))
    eff = {"Macrophage": 0.4}
    cov = []
    for _ in range(R):
        s = simulate.composition_dm(rng, 15, effects=eff)
        alpha_a = simulate.BASE * np.exp(np.array([eff.get(t, 0.0) for t in simulate.TYPES]))
        k = simulate.TYPES.index("Macrophage")
        true_ratio = math.log(alpha_a[k] / alpha_a.sum()) - math.log(simulate.BASE[k] / simulate.BASE.sum())
        r = _target_row(composition.dirichlet_multinomial(s.counts, _design(s), "AKI", "REF"), "Macrophage")
        cov.append(r["ci_low"] <= true_ratio <= r["ci_high"])
    rows.append(("dirichlet-multinomial", round(true_ratio, 4), R, float(np.mean(cov))))
    t = pd.DataFrame(rows, columns=["model", "true_effect", "reps", "coverage"])
    m = len(t)
    t["ok"] = [coverage_band(r, family=m)[0] <= c <= coverage_band(r, family=m)[1]
               for r, c in zip(t.reps, t.coverage, strict=True)]
    res.tables["stat03_frequentist"] = t
    lo, hi = coverage_band(R, family=m)
    res.add("95% confidence intervals contain the true effect at the nominal rate", t.ok.all(),
            "; ".join(f"{r.model}: {r.coverage:.3f}" for r in t.itertuples()), f"[{lo:.3f}, {hi:.3f}] (R = {R})")
    cov = []
    for i in range(RB):
        s = simulate.composition_dm(rng, 15, effects=eff)
        r = _target_row(composition.bayesian(s.counts, _design(s), "AKI", "REF", reference="PT",
                                             warmup=int(ctx.limits["bayes_warmup"]),
                                             samples=int(ctx.limits["bayes_samples"]), chains=1, seed=1000 + i),
                        "Macrophage")
        cov.append(r["ci_low"] <= 0.4 <= r["ci_high"])
    c = float(np.mean(cov))
    blo, bhi = widen(0.91, 0.98, RB, 200)
    res.add("Bayesian 95% credible intervals contain the true effect at about the nominal rate", blo <= c <= min(1.0, bhi),
            f"{c:.3f} (R = {RB})", f"[{blo:.3f}, {min(1.0, bhi):.3f}]")
    return res


# ---- VV-STAT-04 / 05 / 06 -------------------------------------------------------------


def stat04_power(ctx: Context) -> Result:
    res = Result()
    R = int(ctx.limits["stat_reps"])
    rng = np.random.default_rng([ctx.spec.seed, 54])
    rows = []
    for n, effect in ((8, 0.25), (15, 0.16), (30, 0.12)):
        hits, ests = [], []
        for _ in range(R):
            s = simulate.features(rng, n, effect, donor_sd=0.15, datasets=(1, 1), dataset_sd=0.0, cells=(400, 600))
            r = features.donor_mean(s.unit_values, _design(s), "AKI", "REF")
            hits.append(r["p"] < 0.05)
            ests.append(r["estimate"])
        # the donor-level SD includes the small sampling error of a donor's mean over its cells
        sd = math.sqrt(0.15 ** 2 + 0.25 ** 2 / 500)
        target = analytic_t(n, effect, sd)
        rows.append({"n_per_group": n, "effect": effect, "power": float(np.mean(hits)), "analytic": target,
                     "bias": float(np.mean(ests)) - effect})
    t = pd.DataFrame(rows)
    tol = [max(0.07, 2.17 * math.sqrt(a * (1 - a) / R)) for a in t.analytic]
    t["tolerance"] = tol
    t["power_ok"] = (t.power - t.analytic).abs() <= t.tolerance
    t["bias_ok"] = t.bias.abs() < 0.1 * t.effect
    res.tables["stat04_power"] = t
    res.add("power within ±0.07 of the analytic power of the design", t.power_ok.all(),
            "; ".join(f"n={r.n_per_group}: {r.power:.3f} vs {r.analytic:.3f}" for r in t.itertuples()),
            f"±{max(tol):.3f} (R = {R}; ±0.07 from R ≈ 70)"),
    res.add("effect estimates unbiased (bias < 10% of the effect)", t.bias_ok.all(),
            "; ".join(f"n={r.n_per_group}: {r.bias:+.4f}" for r in t.itertuples()), "< 10% of the effect")
    return res


def stat05_batch(ctx: Context) -> Result:
    res = Result()
    R = int(ctx.limits["stat_reps"])
    rng = np.random.default_rng([ctx.spec.seed, 55])
    effect, site_effect, conf = 0.2, 0.3, 0.6
    adj, unadj = [], []
    for _ in range(R):
        s = simulate.features(rng, 20, effect, site_effect=site_effect, confounding=conf, datasets=(1, 1), dataset_sd=0.0)
        adj.append(features.donor_mean(s.unit_values, _design(s, batch=["site"]), "AKI", "REF")["estimate"])
        unadj.append(features.donor_mean(s.unit_values, _design(s), "AKI", "REF")["estimate"])
    expected_bias = site_effect * conf  # P(site B | AKI) − P(site B | REF) = confounding
    b_adj, b_unadj = float(np.mean(adj)) - effect, float(np.mean(unadj)) - effect
    res.add("adjusted for site, the estimate is unbiased (bias < 10% of the effect)", abs(b_adj) < 0.1 * effect,
            f"{b_adj:+.4f}", f"|bias| < {0.1 * effect}")
    res.add("unadjusted, the estimate shows the planted confounding bias", abs(b_unadj - expected_bias) < 0.2 * expected_bias,
            f"{b_unadj:+.4f}", f"{expected_bias:+.3f} ± 20%")
    return res


def stat06_fdr(ctx: Context) -> Result:
    res = Result()
    R = int(ctx.limits["stat_fdr_reps"])
    rng = np.random.default_rng([ctx.spec.seed, 56])
    fdps = []
    for _ in range(R):
        nonnull = np.zeros(50, bool)
        nonnull[:10] = True
        ps = []
        for j in range(50):
            s = simulate.features(rng, 15, 0.12 if nonnull[j] else 0.0, datasets=(1, 1), dataset_sd=0.0)
            ps.append(features.donor_mean(s.unit_values, _design(s), "AKI", "REF")["p"])
        fdps.append(fdr_of(multiple.bh(np.array(ps)), nonnull))
    fdr = float(np.mean(fdps))
    res.add("Benjamini–Hochberg at q = 0.05 keeps the false discovery rate", fdr <= 0.07, f"{fdr:.3f} (R = {R})", "≤ 0.07")
    return res


# ---- VV-STAT-07 -----------------------------------------------------------------------


def _fixtures():
    return Path(str(resources.files("metaatlas.vv").joinpath("fixtures", "stats")))


def stat07_reference(ctx: Context) -> Result:
    res = Result()
    F = _fixtures()
    units = pd.read_csv(F / "propeller_units.csv")
    counts = pd.read_csv(F / "propeller_counts.csv", index_col=0)
    d = build(units, ["REF", "AKI"], batch=["site"], reference="REF")
    r = composition.propeller(counts, d, "AKI", "REF", moderate=True)
    R_ = pd.read_csv(F / "propeller_r.csv")
    e = float(np.max(np.abs(r.estimate.to_numpy() - R_.estimate.to_numpy()) / np.maximum(1e-12, np.abs(R_.estimate.to_numpy()))))
    pdiff = float(np.max(np.abs(r.p.to_numpy() - R_.p.to_numpy())))
    prior = r.attrs["prior"]
    ok = e < 1e-4 and pdiff < 1e-3 and abs(prior["df_prior"] - R_.df_prior[0]) < 1e-6 * R_.df_prior[0]
    res.add("propeller agrees with limma (lmFit, eBayes): estimates, p-values and the variance prior", ok,
            f"rel. estimate {e:.1e}; p {pdiff:.1e}; d0 {prior['df_prior']:.6f} vs {R_.df_prior[0]:.6f}", "1e-4; 1e-3")
    m = pd.read_csv(F / "lmer_input.csv")
    u = pd.read_csv(F / "lmer_units.csv")
    d2 = build(u, ["REF", "AKI"], batch=["site"], reference="REF")
    x = features.mixed(m[["dataset", "donor", "mean"]], d2, "AKI", "REF")
    L = pd.read_csv(F / "lmer_r.csv").set_index("term")
    re = abs(x["estimate"] - L.loc["groupAKI", "estimate"]) / abs(L.loc["groupAKI", "estimate"])
    rse = abs(x["se"] - L.loc["groupAKI", "se"]) / L.loc["groupAKI", "se"]
    res.add("the mixed model agrees with lme4 (REML): fixed effect and its standard error", re < 1e-4 and rse < 1e-3,
            f"rel. estimate {re:.1e}; rel. SE {rse:.1e}", "1e-4; 1e-3")
    dm = pd.read_csv(F / "dirmult_counts.csv", index_col=0)
    B, _, info = composition.dm_fit(dm.to_numpy(), np.ones((len(dm), 1)))
    D = pd.read_csv(F / "dirmult_r.csv")
    ra = float(np.max(np.abs(np.exp(B[0]) / D.alpha.to_numpy() - 1)))
    res.add("the Dirichlet-multinomial fit agrees with dirmult (α, log-likelihood)",
            ra < 1e-4 and abs(info["loglik"] - D.loglik[0]) < 1e-4 * abs(D.loglik[0]),
            f"rel. α {ra:.1e}; log-lik {info['loglik']:.4f} vs {D.loglik[0]:.4f}", "1e-4")
    # The Bayesian model has no reference implementation with the same priors here (pertpy's
    # scCODA is not installable in this environment); its posterior must at least be the same
    # from independent chains, within Monte Carlo error.
    rng = np.random.default_rng([ctx.spec.seed, 57])
    s = simulate.composition_dm(rng, 15, effects={"Macrophage": 0.4})
    runs = [composition.bayesian(s.counts, _design(s), "AKI", "REF", reference="PT", warmup=500, samples=1500,
                                 chains=1, seed=sd) for sd in (11, 12, 13, 14)]
    rows = [_target_row(x, "Macrophage") for x in runs]
    means = np.array([r["estimate"] for r in rows])
    # each chain's Monte Carlo SE from its own posterior SD and effective sample size
    mcse = np.array([r["posterior_sd"] / math.sqrt(max(10.0, r["ess"])) for r in rows])
    w = 1 / mcse ** 2
    pooled = float((w * means).sum() / w.sum())
    chi2 = float((((means - pooled) / mcse) ** 2).sum())
    p_cons = float(sps.chi2.sf(chi2, len(rows) - 1))
    res.add("Bayesian posterior means from independent chains agree within Monte Carlo error",
            p_cons >= 0.001, f"means {', '.join(f'{m:.4f}' for m in means)}; MCSE {mcse.max():.4f}; "
            f"χ² = {chi2:.2f} on {len(rows) - 1} df, p = {p_cons:.3f}", "consistency test p ≥ 0.001")
    res.notes.append("R reference fixtures: " + (F / "R_version.txt").read_text(encoding="utf-8").replace("\n", " ").strip())
    return res


# ---- VV-STAT-08 / 09 ------------------------------------------------------------------


def stat08_problems(ctx: Context) -> Result:
    res = Result()
    rng = np.random.default_rng([ctx.spec.seed, 58])
    rows = []
    s = simulate.features(rng, 10, 0.0, donor_sd=0.0, dataset_sd=0.1, datasets=(2, 3))
    r = features.mixed(s.dataset_values, _design(s), "AKI", "REF")
    rows.append(("mixed model with no donor variance", "singular" in r["warnings"]))
    s = simulate.composition_dm(rng, 10)
    d = _design(s)
    B, cov, info = composition.dm_fit(s.counts.to_numpy(), d.X.to_numpy(), maxiter=1)
    rows.append(("Dirichlet-multinomial fit stopped after one iteration", not info["converged"]))
    rows.append(("…and the analysis reports non-convergence", _dm_warns_on_nonconvergence(s, d)))
    r = composition.bayesian(s.counts, d, "AKI", "REF", reference="PT", warmup=5, samples=20, chains=2, seed=1)
    rows.append(("Bayesian model sampled far too briefly", bool(r["warnings"].iloc[1])))
    tiny = simulate.features(rng, 2, 0.0, datasets=(1, 1))
    from ...stats.analyse import _warn_small
    rows.append(("two donors per group", bool(_warn_small(_design(tiny), "AKI", "REF", "donor"))))
    t = pd.DataFrame(rows, columns=["planted problem", "warned"])
    res.tables["stat08_problems"] = t
    res.add("every planted model problem produces a warning", t.warned.all(), f"{int(t.warned.sum())} of {len(t)}", "100%")
    return res


def _dm_warns_on_nonconvergence(s, d):
    import unittest.mock as mock
    real = composition.dm_fit
    with mock.patch.object(composition, "dm_fit", lambda C, X, maxiter=2000: real(C, X, maxiter=1)):
        r = composition.dirichlet_multinomial(s.counts, d, "AKI", "REF")
    return bool(r["warnings"].str.contains("did not converge").all())


def stat09_agreement(ctx: Context) -> Result:
    res = Result()
    rng = np.random.default_rng([ctx.spec.seed, 59])
    s = simulate.composition_dm(rng, 15, effects={"Macrophage": 0.5})
    d_ref = _design(s)
    fits = [composition.propeller(s.counts, d_ref, "AKI", "REF"), composition.dirichlet_multinomial(s.counts, d_ref, "AKI", "REF"),
            composition.bayesian(s.counts, d_ref, "AKI", "REF", reference="PT", warmup=300, samples=600, chains=1)]
    rows = []
    for f in fits:
        if "q" not in f:
            f = f.assign(q=multiple.bh(f["p"].to_numpy())) if "p" in f else f
        rows.append(f.assign(outcome=0, contrast="AKI vs REF", kind="composition"))
    allres = pd.concat(rows, ignore_index=True)
    ag = agreement(allres)
    exact = True
    for _, row in ag.iterrows():
        for m in allres["model"].unique():
            f = allres[(allres.model == m) & (allres.cell_type == row.cell_type)]
            if f.empty or bool(f.get("reference", pd.Series([False])).fillna(False).iloc[0]):
                continue   # the Bayesian model's reference type has no effect of its own
            if row[f"{m}: estimate"] != f["estimate"].iloc[0]:
                exact = False
    res.add("the agreement view shows each model's estimate exactly as fitted", exact and len(ag) == 6, f"{len(ag)} rows", "6")
    # planted: fitted results with known disagreements
    planted = pd.DataFrame([
        # cell type, model, estimate, q, credible
        ("A", "propeller", 0.5, 0.001, None), ("A", "dirichlet-multinomial", 0.4, 0.002, None), ("A", "bayesian", 0.3, None, True),
        ("B", "propeller", 0.5, 0.001, None), ("B", "dirichlet-multinomial", -0.4, 0.002, None), ("B", "bayesian", 0.3, None, True),
        ("C", "propeller", 0.5, 0.001, None), ("C", "dirichlet-multinomial", 0.1, 0.5, None), ("C", "bayesian", 0.2, None, False),
        ("D", "propeller", 0.01, 0.9, None), ("D", "dirichlet-multinomial", -0.02, 0.8, None), ("D", "bayesian", 0.0, None, False),
    ], columns=["cell_type", "model", "estimate", "q", "credible"]).assign(outcome=0, contrast="AKI vs REF", kind="composition")
    planted["q"] = planted["q"].astype(float)
    ag2 = agreement(planted)
    flagged = set(ag2.loc[ag2.flagged, "cell_type"])
    res.add("exactly the planted disagreements are flagged (direction: B; significance: C)", flagged == {"B", "C"},
            sorted(flagged), "['B', 'C']")
    return res


# ---- VV-PIPE-03 -----------------------------------------------------------------------


MARKERS = {"PT": "LRP2", "Podocyte": "NPHS1", "Macrophage": "CD68", "T cell": "CD3E", "Endothelial": "PECAM1"}
CHANNELS = ["DAPI", "LRP2", "NPHS1", "CD68", "CD3E", "PECAM1"]


def render(rng, p, grid=8, spacing=40, r_nuc=6, r_cell=14, noise=30.0):
    """A 2D multiplex image (T=1, C, Z=1, Y, X) of grid × grid cells whose types are drawn from p,
    and the true counts per type."""
    types = list(simulate.TYPES)
    n = grid * grid
    labels = rng.choice(types, size=n, p=p)
    size = grid * spacing
    yy, xx = np.mgrid[0:size, 0:size]
    img = np.full((len(CHANNELS), size, size), 100.0)
    for i, t in enumerate(labels):
        cy = (i // grid) * spacing + spacing // 2 + int(rng.integers(-3, 4))
        cx = (i % grid) * spacing + spacing // 2 + int(rng.integers(-3, 4))
        d2 = (yy - cy) ** 2 + (xx - cx) ** 2
        nuc, cell = d2 <= r_nuc ** 2, (d2 <= r_cell ** 2) & (d2 > r_nuc ** 2)
        img[0][nuc] = 1000.0
        if t in MARKERS:
            img[CHANNELS.index(MARKERS[t])][cell] = 800.0
    img = img + rng.normal(0, noise, img.shape)
    image = np.clip(np.round(img), 0, 65535).astype(np.uint16)[np.newaxis, :, np.newaxis]
    return image, pd.Series(labels).value_counts().reindex(types, fill_value=0)


def pipe03_chain(ctx: Context) -> Result:
    import csv
    import importlib.util

    import tifffile
    if importlib.util.find_spec("ibif_napari") is None or importlib.util.find_spec("vtea_core") is None:
        raise RuntimeError("needs IBIF napari's processing code and vtea-core")
    from ...engine import Engine
    res = Result()
    rng = np.random.default_rng([ctx.spec.seed, 60])
    man = ctx.scratch("pipe03") / "manifest"
    (man / "data").mkdir(parents=True)
    truth, donors, datasets, files, chans = {}, [], [], [], []
    for g, mult in (("REF", 1.0), ("AKI", 1.5)):
        for i in range(int(ctx.limits["pipe03_donors"])):
            did = f"{g}{i:02d}"
            base = simulate.BASE.copy()
            base[simulate.TYPES.index("Macrophage")] *= mult
            p = rng.dirichlet(150 * base / base.sum())
            image, counts = render(rng, p)
            ds = f"{did}-mif"
            tifffile.imwrite(man / "data" / f"{ds}.ome.tif", image, ome=True, metadata={"axes": "TCZYX"})
            truth[ds] = counts
            donors.append([did, g])
            datasets.append([ds, f"{did}-S1", "multiplex-if", "passed", "", 0.5, 0.5])
            files.append([ds, f"data/{ds}.ome.tif", "raw"])
            chans += [[ds, k, c, c] for k, c in enumerate(CHANNELS)]

    def w(name, header, rows):
        with open(man / f"{name}.csv", "w", newline="", encoding="utf-8") as f:
            x = csv.writer(f, lineterminator="\n")
            x.writerow(header)
            x.writerows(rows)
    w("atlas", ["id", "name"], [["pipe03", "Rendered atlas"]])
    w("cohorts", ["id", "name"], [["REF", "Reference"], ["AKI", "AKI"]])
    w("donors", ["id", "cohorts"], donors)
    w("specimens", ["id", "donor", "type"], [[f"{d}-S1", d, "biopsy"] for d, _ in donors])
    w("datasets", ["id", "specimen", "modality", "qc", "voxel_z_um", "voxel_y_um", "voxel_x_um"], datasets)
    w("files", ["dataset", "path", "role"], files)
    w("channels", ["dataset", "index", "name", "marker"], chans)
    cat = ctx.new_catalog("pipe03")
    if not cat.import_manifest(man).ok:
        raise RuntimeError("the rendered atlas does not import")
    tree = {"format": "vtea-phenotypes", "version": 1, "phenotypes": [
        {"name": t, "rule": f"`cells: {m} mean` > 300", "parent": None} for t, m in MARKERS.items()] +
        [{"name": "Fibroblast", "rule": "", "parent": None}]}
    spec = {"name": "rendered", "version": 1, "adapter": "ibif-napari",
            "requires": {"modality": ["multiplex-if"], "channels": {"nuclei": "DAPI"}},
            "steps": [{"step": "segment", "name": "nuclei", "method": "classic", "channel": "nuclei",
                       "settings": {"threshold": "otsu", "min_size": 20, "smooth": 1.0}},
                      {"step": "secondary", "name": "cells", "from": "nuclei", "kind": "expand", "distance": 4.0},
                      {"step": "measure", "objects": ["nuclei", "cells"]},
                      {"step": "phenotype", "tree": tree}]}
    cat.register_pipeline(spec)
    eng = Engine(cat)
    run = eng.run(eng.plan("rendered@1"))
    if run["summary"]["failed"]:
        raise RuntimeError("pipeline failed: " + "; ".join(str(r.get("error")) for r in run["results"] if r["status"] != "ok")[:500])
    store = eng.objects("rendered@1")
    rows = []
    for ds, counts in truth.items():
        o = store.read(ds)
        got = o["cell_type"].value_counts().reindex(counts.index, fill_value=0)
        n_true, n_found = int(counts.sum()), int(len(o))
        err = float(np.max(np.abs(got / max(1, n_found) - counts / n_true)))
        rows.append({"dataset": ds, "objects_true": n_true, "objects_found": n_found,
                     "count_error": abs(n_found - n_true) / n_true, "max_proportion_error": err})
    t = pd.DataFrame(rows)
    res.tables["pipe03_datasets"] = t
    res.add("objects found per dataset within 10% of the truth", (t.count_error <= 0.10).all(),
            f"worst {t.count_error.max():.1%}", "≤ 10%")
    res.add("every cell type's proportion within 0.05 of the truth", (t.max_proportion_error <= 0.05).all(),
            f"worst {t.max_proportion_error.max():.3f}", "≤ 0.05")
    res.notes.append("Run with IBIF napari's threshold + watershed segmentation (no model weights needed); a "
                     "Cellpose run of the same chain needs the weights and a GPU for speed.")
    return res


CHECKS = {f.__name__: f for f in (h02_metrics, stat01_type1, stat02_pseudoreplication, stat03_coverage, stat04_power,
                                  stat05_batch, stat06_fdr, stat07_reference, stat08_problems, stat09_agreement,
                                  pipe03_chain)}
