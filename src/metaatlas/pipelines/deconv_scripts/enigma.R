# ENIGMA (Wang et al. 2023, Genome Biol 24:59) for metaatlas's deconvolution step.
#
#   command: [conda, run, -n, metaatlas-enigma, Rscript, "{scripts}/enigma.R", "{input}", "{output}", "{reference}"]
#
# ENIGMA's main result is cell-type-specific expression per sample. Its first stage estimates
# each sample's cell-type proportions from a reference; this wrapper treats each spot as a sample
# and returns those proportions. It can also write the cell-type-specific expression (`cse`).
# Settings (all optional; dry_run: true checks the wiring only):
#   proportion_method: RLR      # RLR (robust linear regression), CIBERSORT or NNLS (ENIGMA's options)
#   batch_correct: true         # ENIGMA's correction of the reference-to-spot platform effect
#   cse: false                  # true: also run ENIGMA_L2_max_norm and write cse/<type>.csv
#                               # (genes x spots); slow on many spots
# Environment: envs/enigma.yml (docs/deconvolution.md).

args <- commandArgs(trailingOnly = TRUE)
script_dir <- dirname(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1]))
source(file.path(script_dir, "common.R"))
x <- read_job(args)
if (dry_run(x)) quit(save = "no", status = 0)

suppressPackageStartupMessages(library(ENIGMA))
bulk <- as.matrix(x$spots)
ref <- as.matrix(x$cells)
meta <- data.frame(label = x$types, row.names = colnames(ref))
egm <- ENIGMA::create_ENIGMA(bulk = bulk, ref = ref, ref_type = "single_cell", meta_ref = meta)
# ENIGMA's argument names have changed between releases: pass the cell-type column under the
# names a function accepts.
call_with <- function(f, ...) {
  a <- list(...)
  ok <- names(a) %in% names(formals(f)) | names(a) == ""
  do.call(f, a[ok])
}
if (isTRUE(as.logical(setting(x, "batch_correct", TRUE)))) {
  egm <- call_with(ENIGMA::batch_correct, egm, varname_cell_type = "label",
                   varnames_cell_type = "label")
}
egm <- ENIGMA::get_cell_proportion(egm, method = setting(x, "proportion_method", "RLR"))
p <- as.matrix(egm@result_cell_proportion)
if (nrow(p) != ncol(bulk) && ncol(p) == ncol(bulk)) p <- t(p)  # spots x types
p[p < 0] <- 0
p <- p / pmax(rowSums(p), .Machine$double.eps)
rownames(p) <- colnames(bulk)
write_table(x, p)
if (isTRUE(as.logical(setting(x, "cse", FALSE)))) {
  egm <- ENIGMA::ENIGMA_L2_max_norm(egm)
  dir.create(file.path(x$output, "cse"), showWarnings = FALSE)
  cse <- egm@result_CSE
  for (ty in colnames(p)) {
    m <- SummarizedExperiment::assay(cse)[, cse$cell_type == ty, drop = FALSE]
    utils::write.csv(m, file.path(x$output, "cse", paste0(gsub("[/: ]", "_", ty), ".csv")))
  }
}
message(sprintf("ENIGMA %s: %d spots x %d types", setting(x, "proportion_method", "RLR"), nrow(p), ncol(p)))
