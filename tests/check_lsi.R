#!/usr/bin/env Rscript
# From the repository root: Rscript --vanilla tests/check_lsi.R
suppressPackageStartupMessages(library(Matrix))
script <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1L])
entry <- file.path(dirname(dirname(normalizePath(script))), "pctsnet_preprocess",
                   "signac_to_python.R")
tmp <- tempfile("pctsnet-lsi-")
dir.create(tmp)
file <- function(name) file.path(tmp, name)
set.seed(77)
cells <- c("001", "002", "A.01", "A-01", "a_b", paste0("cell", 6:18))
counts <- Matrix(matrix(rpois(64 * length(cells), 2), nrow = 64L), sparse = TRUE)
start <- 100L * seq_len(nrow(counts))
dimnames(counts) <- list(paste0("chr1:", start, "-", start + 50L), cells)
saveRDS(counts, file("counts.RDS"))
meta <- data.frame(label = sprintf("%03d", seq_along(cells)), row.names = cells)
write.table(meta[rev(cells), , drop = FALSE], file("metadata.tsv"), sep = "\t", quote = FALSE)
run <- function(name, ...) {
  status <- system2(file.path(R.home("bin"), "Rscript"),
                    shQuote(c("--vanilla", entry, "--counts", file("counts.RDS"),
                              "--out", file(name), ...)))
  stopifnot(status == 0L)
  readRDS(file.path(file(name), "signac_reductions.RDS"))
}
x <- run("labeled", "--metadata", file("metadata.tsv"), "--dims", "7")
y <- run("unlabeled", "--dims", "7")
z <- run("default")
stopifnot(identical(rownames(x), cells), identical(dim(x), c(18L, 7L)),
          identical(dim(z), c(18L, 17L)), all(is.finite(x)),
          isTRUE(all.equal(abs(x), abs(y), tolerance = 1e-7)),
          !file.exists(file("unlabeled/signac_metadata.tsv")))
aligned <- read.delim(file("labeled/signac_metadata.tsv"), colClasses = "character")
csv <- read.csv(file("labeled/signac_reductions.csv"), colClasses = c(cell_id = "character"))
stopifnot(identical(aligned$cell_id, cells), identical(aligned$label, meta$label),
          identical(csv$cell_id, cells), max(abs(as.matrix(csv[, -1L]) - x)) < 1e-10)
message("PASS: Signac LSI retained cell IDs and order, aligned metadata, and capped dimensions.")
