#!/usr/bin/env Rscript
# Compare actual replayed matrices, not serializer bytes or rounded legacy CSV values.
suppressPackageStartupMessages({
  library(Matrix)
  library(data.table)
})
args <- commandArgs(TRUE)
if (length(args) != 2L) stop("Usage: Rscript example/check_cell_line.R ORIGINAL_FOLDER REPLAY_FOLDER")
for (name in c("count_matrix_filter.RDS", "count_matrix_filter2.RDS",
               "no_motif_peaks_index.RDS", "no_motif_peaks.RDS", "peak_embedding.RDS")) {
  a <- readRDS(file.path(args[1], name))
  b <- readRDS(file.path(args[2], name))
  stopifnot(identical(a, b))
  cat("PASS", name, "identical R objects\n")
  if (name == "peak_embedding.RDS") {
    stopifnot(identical(dim(b), c(157283L, 128L)))
    ids <- rownames(readRDS(file.path(args[2], "count_matrix_filter2.RDS")))
    stopifnot(identical(ids, rownames(b)))
    z <- fread(file.path(args[2], "peak_embedding.csv"), nThread = 2L)
    stopifnot(identical(z[[1]], ids), identical(names(z)[-1L], colnames(b)))
    err <- max(vapply(seq_len(ncol(b)), function(j) max(abs(z[[j+1L]] - b[,j])), 0.0))
    stopifnot(err < 1e-10)
    cat("PASS CSV rows aligned, max |CSV - RDS| =", err, "\n")
  }
  rm(a, b)
  invisible(gc())
}
