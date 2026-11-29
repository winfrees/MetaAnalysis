"""Write the reference results of R for the statistics checks (VV-STAT-07).

Inputs are simulated in Python (`metaatlas.stats.simulate`, fixed seeds) and fitted by R with:
- limma (lmFit + contrasts.fit + eBayes, robust = FALSE) on propeller's logit-transformed
  proportions;
- lme4 (lmer, REML) for the feature mixed model;
- dirmult for an intercept-only Dirichlet-multinomial fit.

The outputs are committed, so the V&V suite does not need R. Re-run when the models change:

    apt-get install r-base-core r-cran-lme4 r-bioc-limma r-cran-dirmult   # Ubuntu
    python scripts/make_stats_fixtures.py
"""
from __future__ import annotations

import subprocess
import sys
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
from metaatlas.stats import simulate  # noqa: E402
from metaatlas.stats.design import build  # noqa: E402

OUT = ROOT / "src" / "metaatlas" / "vv" / "fixtures" / "stats"

R_SCRIPT = r'''
suppressPackageStartupMessages({library(limma); library(lme4); library(dirmult)})
args <- commandArgs(trailingOnly = TRUE); d <- args[1]
# propeller: logit of (count + 0.5) / (total + 0.5 K), limma with eBayes (robust = FALSE)
counts <- as.matrix(read.csv(file.path(d, "propeller_counts.csv"), row.names = 1, check.names = FALSE))
X <- as.matrix(read.csv(file.path(d, "propeller_design.csv"), check.names = FALSE))
K <- ncol(counts)
pseudo <- (counts + 0.5) / (rowSums(counts) + 0.5 * K)
y <- t(log(pseudo / (1 - pseudo)))
fit <- lmFit(y, X)
cm <- matrix(as.numeric(read.csv(file.path(d, "propeller_contrast.csv"))$c), ncol = 1)
fit2 <- eBayes(contrasts.fit(fit, cm), robust = FALSE)
write.csv(data.frame(cell_type = rownames(y), estimate = fit2$coefficients[, 1], t = fit2$t[, 1],
                     p = fit2$p.value[, 1], df_total = fit2$df.total, df_prior = fit2$df.prior,
                     s2_prior = fit2$s2.prior), file.path(d, "propeller_r.csv"), row.names = FALSE)
# mixed model: log dataset means, group + site, random intercept per donor (REML)
m <- read.csv(file.path(d, "lmer_input.csv"))
m$group <- factor(m$group, levels = c("REF", "AKI")); m$site <- factor(m$site)
f <- lmer(log(mean) ~ group + site + (1 | donor), data = m, REML = TRUE)
b <- fixef(f); se <- sqrt(diag(as.matrix(vcov(f)))); z <- b / se
write.csv(data.frame(term = names(b), estimate = b, se = se, p = 2 * pnorm(-abs(z)),
                     donor_variance = as.data.frame(VarCorr(f))$vcov[1]),
          file.path(d, "lmer_r.csv"), row.names = FALSE)
# Dirichlet-multinomial, intercept only
dm <- as.matrix(read.csv(file.path(d, "dirmult_counts.csv"), row.names = 1, check.names = FALSE))
r <- dirmult(dm, trace = FALSE, epsilon = 1e-10)
write.csv(data.frame(cell_type = colnames(dm), alpha = r$gamma, loglik = r$loglik),
          file.path(d, "dirmult_r.csv"), row.names = FALSE)
cat(R.version.string, "\n", file = file.path(d, "R_version.txt"))
cat(paste0("limma ", packageVersion("limma"), "; lme4 ", packageVersion("lme4"), "; dirmult ",
           packageVersion("dirmult"), "\n"), file = file.path(d, "R_version.txt"), append = TRUE)
'''


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    rng = np.random.default_rng(20261129)
    s = simulate.composition_logit(rng, 12, effect=0.5, sd=0.3)
    d = build(s.design, ["REF", "AKI"], batch=["site"], reference="REF")
    s.counts.reindex(d.units).to_csv(OUT / "propeller_counts.csv")   # rows in the design's order
    d.X.to_csv(OUT / "propeller_design.csv", index=False)
    s.design.to_csv(OUT / "propeller_units.csv", index=False)
    pd.DataFrame({"c": d.contrast("AKI", "REF")}).to_csv(OUT / "propeller_contrast.csv", index=False)
    f = simulate.features(np.random.default_rng(7), 10, effect=0.2, donor_sd=0.15, dataset_sd=0.08, datasets=(2, 4),
                          site_effect=0.1)
    m = f.dataset_values.merge(f.design[["unit", "group", "site"]], left_on="donor", right_on="unit")
    m[["dataset", "donor", "group", "site", "mean"]].to_csv(OUT / "lmer_input.csv", index=False)
    f.design.to_csv(OUT / "lmer_units.csv", index=False)
    dm = simulate.composition_dm(np.random.default_rng(3), 15, precision=120.0)
    dm.counts.to_csv(OUT / "dirmult_counts.csv")
    subprocess.run(["Rscript", "-e", R_SCRIPT, str(OUT)], check=True)
    (OUT / "README.md").write_text("Inputs simulated by scripts/make_stats_fixtures.py; *_r.csv fitted by R "
                                   "(R_version.txt). Do not edit by hand.\n", encoding="utf-8", newline="\n")
    print((OUT / "R_version.txt").read_text())


if __name__ == "__main__":
    main()
