#!/usr/bin/env Rscript
# Exchange the original matrix with SciPy in a private temporary directory.
# This helper runs only when building windows from an RDS, never during LSI.
suppressPackageStartupMessages(library(Matrix))
args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 2L || !dir.exists(args[2L])) {
  stop("Usage: read_window_counts.R COUNT_RDS TEMP_DIRECTORY")
}
counts <- readRDS(args[1L])
if (is.data.frame(counts)) counts <- as.matrix(counts)
if (!(is.matrix(counts) && (is.numeric(counts) || is.logical(counts))) &&
    !is(counts, "dMatrix") && !is(counts, "nMatrix") && !is(counts, "lMatrix")) {
  stop("Expected a numeric peak-by-cell count matrix")
}
if (any(dim(counts) < 1L) || anyNA(counts) || min(counts) < 0 || !is.finite(max(counts))) {
  stop("Expected a nonempty matrix with finite, nonnegative counts")
}
for (ids in list(rownames(counts), colnames(counts))) {
  if (is.null(ids) || anyNA(ids) || anyDuplicated(ids) || any(!nzchar(trimws(ids))) ||
      any(grepl("[\t\r\n]", ids))) stop("Invalid peak or cell IDs in count matrix")
}
if (!inherits(counts, "dgCMatrix")) {
  counts <- as(as(as(counts, "dMatrix"), "generalMatrix"), "CsparseMatrix")
}
dest <- function(name) file.path(args[2L], name)
writeLines(enc2utf8(rownames(counts)), dest("peaks.txt"), useBytes = TRUE)
writeLines(enc2utf8(colnames(counts)), dest("cells.txt"), useBytes = TRUE)
invisible(Matrix::writeMM(counts, dest("counts.mtx")))
