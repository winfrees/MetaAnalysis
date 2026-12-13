# Shared input/output for the R deconvolution wrappers (metaatlas, extension E2, task E2.5).
# Sourced by rctd.R and enigma.R. Needs only Matrix and jsonlite.
#
# The contract (docs/deconvolution.md): {input} holds spots/ (MEX, genes x spots), positions.csv
# and job.json; {reference} holds cells/ (MEX, genes x cells, obs.csv with cell, type, donor,
# dataset); the wrapper writes proportions.csv (barcode + one column per type) to {output}.
# With `dry_run: true` in the step's settings a wrapper reads and checks everything, then writes
# equal proportions instead of running the method: a check of the wiring without the method
# installed. (A setting, not an environment variable, so a dry run never shares a cache key
# with a real one.)

suppressPackageStartupMessages({
  library(Matrix)
  library(jsonlite)
})

read_mex <- function(folder, cols_file, cols_col = NULL) {
  m <- as(Matrix::readMM(gzfile(file.path(folder, "matrix.mtx.gz"))), "CsparseMatrix")
  genes <- readLines(file.path(folder, "genes.tsv"))
  rownames(m) <- genes
  if (is.null(cols_col)) {
    colnames(m) <- readLines(cols_file)
  } else {
    colnames(m) <- as.character(utils::read.csv(cols_file, check.names = FALSE)[[cols_col]])
  }
  m
}

read_job <- function(args) {
  if (length(args) < 2) stop("usage: Rscript <wrapper>.R {input} {output} [{reference}]")
  input <- args[[1]]
  job <- jsonlite::fromJSON(file.path(input, "job.json"), simplifyVector = TRUE)
  ref <- if (length(args) >= 3) args[[3]] else job$reference_folder
  spots <- read_mex(file.path(input, "spots"), file.path(input, "spots", "barcodes.tsv"))
  pos <- utils::read.csv(file.path(input, "spots", "positions.csv"), check.names = FALSE)
  cells <- read_mex(file.path(ref, "cells"), file.path(ref, "cells", "obs.csv"), "cell")
  obs <- utils::read.csv(file.path(ref, "cells", "obs.csv"), check.names = FALSE)
  genes <- intersect(rownames(spots), rownames(cells))
  if (length(genes) < 20) stop(sprintf("only %d genes in both the spots and the reference", length(genes)))
  settings <- job$settings
  if (is.null(settings) || length(settings) == 0) settings <- list()
  list(input = input, output = args[[2]], job = job, settings = settings,
       spots = spots[genes, , drop = FALSE], positions = pos,
       cells = cells[genes, , drop = FALSE], types = as.character(obs$type),
       donors = as.character(obs$donor), datasets = as.character(obs$dataset))
}

setting <- function(x, name, default) {
  v <- x$settings[[name]]
  if (is.null(v)) default else v
}

write_table <- function(x, mat, file = "proportions.csv") {
  # mat: spots x types (rownames = barcodes)
  out <- data.frame(barcode = rownames(mat), as.data.frame(as.matrix(mat), check.names = FALSE),
                    check.names = FALSE)
  utils::write.csv(out, file.path(x$output, file), row.names = FALSE, quote = TRUE)
}

dry_run <- function(x) {
  if (!isTRUE(as.logical(setting(x, "dry_run", FALSE)))) return(FALSE)
  types <- sort(unique(x$types))
  mat <- matrix(1 / length(types), ncol(x$spots), length(types),
                dimnames = list(colnames(x$spots), types))
  write_table(x, mat)
  message(sprintf("dry run: %d spots, %d cells, %d genes, %d types",
                  ncol(x$spots), ncol(x$cells), nrow(x$spots), length(types)))
  TRUE
}
