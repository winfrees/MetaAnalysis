# RCTD (spacexr; Cable et al. 2022, Nat Biotechnol 40:517) for metaatlas's deconvolution step.
#
#   command: [conda, run, -n, metaatlas-rctd, Rscript, "{scripts}/rctd.R", "{input}", "{output}", "{reference}"]
#
# Settings (the step's `settings`, all optional; dry_run: true checks the wiring only):
#   doublet_mode: full          # full (any number of types per spot: the right mode for Visium),
#                               # doublet or multi
#   max_cores: 4
#   cell_min_instance: 25       # types with fewer reference cells are left out by RCTD
#   umi_min: 100                # spots with fewer counts are left out by RCTD
# Writes proportions.csv: RCTD's weights, normalised per spot (spacexr::normalize_weights).
# Spots RCTD leaves out are not in the table (metaatlas reports them as missing).
# Environment: envs/rctd.yml (docs/deconvolution.md).

args <- commandArgs(trailingOnly = TRUE)
script_dir <- dirname(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1]))
source(file.path(script_dir, "common.R"))
x <- read_job(args)
if (dry_run(x)) quit(save = "no", status = 0)

suppressPackageStartupMessages(library(spacexr))
# RCTD wants integer counts and type names without "/".
types <- gsub("/", "_", x$types, fixed = TRUE)
names(types) <- colnames(x$cells)
cells <- x$cells
cells@x <- round(cells@x)
reference <- spacexr::Reference(cells, factor(types), nUMI = Matrix::colSums(cells))
coords <- data.frame(x = x$positions$x_um, y = x$positions$y_um, row.names = x$positions$barcode)
coords <- coords[colnames(x$spots), , drop = FALSE]
spots <- x$spots
spots@x <- round(spots@x)
puck <- spacexr::SpatialRNA(coords, spots, nUMI = Matrix::colSums(spots))
rctd <- spacexr::create.RCTD(puck, reference,
                             max_cores = as.integer(setting(x, "max_cores", 4)),
                             CELL_MIN_INSTANCE = as.integer(setting(x, "cell_min_instance", 25)),
                             UMI_min = as.numeric(setting(x, "umi_min", 100)))
rctd <- spacexr::run.RCTD(rctd, doublet_mode = setting(x, "doublet_mode", "full"))
w <- rctd@results$weights
if (is.null(w)) stop("RCTD returned no weights")
p <- as.matrix(spacexr::normalize_weights(w))
# back to the reference's type names
orig <- setNames(unique(x$types), gsub("/", "_", unique(x$types), fixed = TRUE))
colnames(p) <- unname(orig[colnames(p)])
write_table(x, p)
message(sprintf("RCTD %s: %d spots x %d types", setting(x, "doublet_mode", "full"), nrow(p), ncol(p)))
