# Statistics

Milestone M5 fits the comparison models of an experiment. Each run of an experiment with
contrasts writes `stats/` into its run folder. The donor (or the experiment's unit), never the
cell, is the unit of replication.

```bash
metaatlas experiment run store aki-vs-ref.yaml          # aggregates, then fits the models
metaatlas experiment analyse store aki-vs-ref --models propeller dirichlet-multinomial bayesian
metaatlas power feature --n 8 15 30 --effect 0.2 --sd 0.15     # donors per group needed
pip install -e ".[bayes,report]"                         # the Bayesian model; figures in the report
```

## Choosing the models

In the experiment's `design`:

```yaml
design:
  contrasts: [[AKI, REF], [CKD, REF]]
  covariates: [sex, age_band]          # numbers as they are; text (e.g. "40-49") as categories
  batch: [site]
  models:
    composition: [propeller, dirichlet-multinomial, bayesian]   # default [propeller]
    feature: auto                      # auto (default), mixed or donor-mean
    transform: logit                   # propeller: logit (default) or asin
    moderate: false                    # propeller: limma-style variance moderation (default off, D15)
    multiple_testing: bh               # bh (default), holm or none
    alpha: 0.05
    bayesian: {warmup: 500, samples: 1000, chains: 2, reference: PT, fdr: 0.05}
```

**The design matrix.**
- **Groups:** coded against the contrast's second group.
- **Categorical covariates and batch:** indicator columns, against their first level.
- **Units with a missing covariate:** left out of the model, and listed.
- **Unestimable terms:** a term that cannot be estimated, such as a batch level found in only one
  group, is dropped with a note.
- **Small groups:** a group with fewer than 3 units gives a warning.

## Composition models (decision D4)

| Model | Estimate (`scale`) | Test | Notes |
|---|---|---|---|
| `propeller` | difference in logit (or arcsine square root) proportion; also the ratio of mean proportions | t (moderated t with `moderate: true`) | Each unit's proportions as speckle's propeller makes them, logit((count + 0.5) / (total + 0.5 K)), with a linear model per type. With `moderate: true` the residual variances are moderated across types as in limma's `eBayes` (non-robust); this agrees with limma to 1e-15 (VV-STAT-07), but with a handful of types it is anticonservative for the most variable type, so it is off by default (D15). |
| `dirichlet-multinomial` | log ratio of a type's expected proportion (α_k / Σα) between the groups, other terms at their mean | Wald z (delta method) | Maximum-likelihood DM regression, log α_k = X β_k. The raw log-α coefficient is kept as `alpha_log_ratio`; it also moves with the overall precision, so it is not a composition change by itself. |
| `bayesian` | log ratio of α relative to a reference type | credible effect (Bayesian FDR) | scCODA-style; see below. |

**The Bayesian model.**
- **Likelihood:** the Dirichlet-multinomial.
- **Reference type:** its effects are 0. It is chosen automatically, as scCODA does: among types
  present in at least 95% of units, the one whose proportion varies least.
- **Prior on the other types' effects:** a spike-and-slab, sampled as a continuous relaxation,
  β = sigmoid(10 r) · b · σ.
- **Sampling:** NUTS with a target acceptance of 0.95.

Each effect has a posterior mean, a 95% credible interval and an **inclusion probability**. The
**credible** effects are the most probable ones whose average (1 − inclusion probability) stays at
or below `fdr`. A warning is given for:
- divergences above 1% of draws;
- R-hat above 1.01;
- an effective sample size below 100.

(scCODA's steeper sigmoid(50 r) gave about 13% divergent transitions in NUTS here, and
sigmoid(10 r) about 0.2%.)

**Model agreement** (`agreement.csv`): each composition model's estimate and significance side
by side, per cell type and contrast. A row is flagged when the models disagree on the direction
of a significant effect, or on whether it is significant. The models answer slightly different
questions on different scales, so a flag means "look closer", not "wrong".

## Feature models

Responses are on the log scale; the estimate is a log fold change (`fold_change` = exp).

| Model | Data | When |
|---|---|---|
| `mixed` | one value per dataset (the mean of its cells), a random intercept per donor (REML); Wald statistic against t with (donors − fixed effects) df | `auto` when a donor has several datasets |
| `donor-mean` | one value per unit (the mean of its cells), least squares | `auto` otherwise |

A random-effect variance at 0 is reported as a **singular fit**. A test on pooled cells (cells as
replicates) is not offered. Under the null it rejects far more often than its level, which
VV-STAT-02 shows.

## Spatial outcomes

```yaml
outcomes:
  - spatial: {from: Macrophage, to: PT, radius_um: 30, permutations: 200}
```

Per dataset:
- **The statistic:** the mean number of `to` cells within the radius of each `from` cell.
- **Its null:** cell type labels permuted over the dataset's cells, with positions kept, giving
  a z-score.

Each unit's value is the mean z of its datasets, weighted by their number of `from` cells. It is
modelled by least squares like any unit-level response.

## Multiple testing and the report

Tests are adjusted within each family (one variant, outcome, model and contrast, across cell types
or features) with Benjamini–Hochberg by default. The Bayesian model uses its own Bayesian FDR.

`stats/`:

| File | Contents |
|---|---|
| `results.csv` | one row per test: variant, outcome, kind, contrast, cell type, feature, model, estimate, scale, se, statistic, p, q, ci_low, ci_high, units per group, proportions, inclusion probability, credible, warnings |
| `agreement.csv` | the composition models side by side |
| `influence.csv` | per unit, how much a propeller estimate moves without it |
| `warnings.json` | models that could not be fitted, and why |
| `report.md`, `report.html` | the tables, and a forest plot per outcome and contrast (needs matplotlib) |

## Power

`metaatlas power` (or `metaatlas.stats.power.power`) simulates studies with the effect and donor
SD you give, from a pilot, and fits the same model the analysis uses. For features it also gives
the analytic power of the t-test. VV-STAT-04 checks that the two agree.
