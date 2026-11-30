"""Write the reference results of R for the pseudobulk models (E1.6, requirement VV-XEN-05).

Inputs are simulated in Python (`metaatlas.stats.simulate.pseudobulk`, fixed seeds), filtered
as `stats.pseudobulk.fit` filters them, and fitted by R with:
- edgeR's calcNormFactors (TMM), whose factors scale the library sizes for both models;
- limma: voom (lib.size given) → lmFit → eBayes (robust = FALSE, trend = FALSE);
- edgeR: estimateGLMCommonDisp (Cox–Reid) → glmQLFit (legacy = TRUE, abundance.trend =
  FALSE) → glmQLFTest, with the unshrunk coefficients.

Three cases:
- `two_group`: REF vs AKI with a site covariate;
- `three_group`: the contrast B vs C (neither is the reference), which R fits as a coefficient
  of a design re-levelled to C;
- `sparse`: low counts with zeros and some Poisson genes, so the zero-df rule and the Poisson
  bound are used.

The outputs are committed, so the V&V suite does not need R. Re-run when the models change:

    apt-get install r-base-core r-bioc-limma r-bioc-edger   # Ubuntu
    python scripts/make_pseudobulk_fixtures.py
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

OUT = ROOT / "src" / "metaatlas" / "vv" / "fixtures" / "stats" / "pseudobulk"

R_SCRIPT = r'''
suppressPackageStartupMessages({library(limma); library(edgeR)})
args <- commandArgs(trailingOnly = TRUE); d <- args[1]
for (case in strsplit(args[2], ",")[[1]]) {
  Y <- as.matrix(read.csv(file.path(d, paste0(case, "_counts.csv")), row.names = 1, check.names = FALSE))
  lib <- read.csv(file.path(d, paste0(case, "_lib.csv")))$lib
  X <- as.matrix(read.csv(file.path(d, paste0(case, "_design_r.csv")), check.names = FALSE))
  k <- read.csv(file.path(d, paste0(case, "_coef_r.csv")))$coef
  nf <- calcNormFactors(Y, lib.size = lib, method = "TMM")
  write.csv(data.frame(norm_factor = nf), file.path(d, paste0(case, "_tmm_r.csv")), row.names = FALSE)
  lib <- lib * nf
  v <- voom(Y, X, lib.size = lib)
  f <- eBayes(lmFit(v, X), robust = FALSE)
  disp <- estimateGLMCommonDisp(Y, X, offset = log(lib))
  q <- glmQLFit(Y, X, dispersion = disp, offset = log(lib), abundance.trend = FALSE, legacy = TRUE)
  t <- glmQLFTest(q, coef = k)
  pois <- edgeR:::.isBelowPoissonBound(q)
  write.csv(data.frame(gene = rownames(Y),
                       voom_log2fc = f$coefficients[, k], voom_t = f$t[, k], voom_p = f$p.value[, k],
                       voom_df_total = f$df.total, voom_df_prior = f$df.prior, voom_s2_prior = f$s2.prior,
                       nbql_coef = q$unshrunk.coefficients[, k], nbql_F = t$table$F, nbql_p = t$table$PValue,
                       nbql_df_total = t$df.total, nbql_df_prior = q$df.prior, nbql_s2_prior = q$var.prior,
                       dispersion = disp, below_poisson_bound = pois),
            file.path(d, paste0(case, "_r.csv")), row.names = FALSE)
}
cat(R.version.string, "\n", file = file.path(d, "R_version.txt"))
cat(paste0("limma ", packageVersion("limma"), "; edgeR ", packageVersion("edgeR"), "\n"),
    file = file.path(d, "R_version.txt"), append = TRUE)
'''


def _write(case, s, groups, a, b, covariates=()):
    """The design in metaatlas's coding (reference = the first group) with the contrast a vs b,
    and R's design: the same model re-levelled to b, so that a vs b is one coefficient."""
    d = build(s.design, list(groups), batch=list(covariates), reference=groups[0])
    dr = build(s.design, list(groups), batch=list(covariates), reference=b)
    assert d.units == dr.units
    counts = s.counts[d.units]
    lib = pd.Series(s.lib, index=s.design["unit"]).reindex(d.units)
    keep = (counts >= 10).sum(axis=1) >= min(d.n_per_group(a, b).values())
    counts = counts[keep]
    counts.to_csv(OUT / f"{case}_counts.csv")
    pd.DataFrame({"lib": lib.to_numpy()}).to_csv(OUT / f"{case}_lib.csv", index=False)
    d.X.to_csv(OUT / f"{case}_design.csv", index=False)
    s.design.to_csv(OUT / f"{case}_units.csv", index=False)
    pd.DataFrame({"c": d.contrast(a, b)}).to_csv(OUT / f"{case}_contrast.csv", index=False)
    pd.DataFrame({"gene": s.counts.index, "effect": s.effects}).to_csv(OUT / f"{case}_truth.csv", index=False)
    dr.X.to_csv(OUT / f"{case}_design_r.csv", index=False)
    pd.DataFrame({"coef": [list(dr.X.columns).index(f"group[{a}]") + 1]}).to_csv(OUT / f"{case}_coef_r.csv", index=False)


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    s = simulate.pseudobulk(np.random.default_rng(20261130), 6, genes=400, n_de=40, site_effect=0.2)
    _write("two_group", s, ("REF", "AKI"), "AKI", "REF", covariates=("site",))
    s = simulate.pseudobulk(np.random.default_rng(11), 5, genes=300, n_de=30, groups=("A", "B", "C"))
    _write("three_group", s, ("A", "B", "C"), "B", "C")
    s = simulate.pseudobulk(np.random.default_rng(5), 5, genes=300, n_de=20, base_mean=2.5, base_sd=1.2,
                            dispersion=0.2, donor_sd=0.3, poisson_genes=150, lib=(2e4, 6e4))
    ref = list(s.design.loc[s.design["group"] == "REF", "unit"])
    s.counts.loc[s.counts.mean(axis=1).nlargest(4).index, ref] = 0   # off in a whole group: fitted at zero
    _write("sparse", s, ("REF", "AKI"), "AKI", "REF")
    subprocess.run(["Rscript", "-e", R_SCRIPT, str(OUT), "two_group,three_group,sparse"], check=True)
    (OUT / "README.md").write_text("Inputs simulated by scripts/make_pseudobulk_fixtures.py; *_r.csv fitted by R "
                                   "(R_version.txt). Do not edit by hand.\n", encoding="utf-8", newline="\n")
    print((OUT / "R_version.txt").read_text())


if __name__ == "__main__":
    main()
