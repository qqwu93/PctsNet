#!/usr/bin/env Rscript
# Run with --trained to check freshly trained vectors without assuming their
# values. The expected.tsv vector formulas apply only to the fixed vectors.txt.
suppressPackageStartupMessages(library(Matrix))
args <- commandArgs(trailingOnly = TRUE)
if (!(length(args) %in% 1:2) || (length(args) == 2L && args[2L] != "--trained")) {
    stop("Usage: Rscript --vanilla check_example.R <output-folder> [--trained]")
}
trained <- length(args) == 2L
script <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1L])
expected <- read.delim(file.path(dirname(normalizePath(script)), "expected.tsv"),
                       stringsAsFactors = FALSE, check.names = FALSE)
counts <- as.matrix(readRDS(file.path(args[1L], "count_matrix_filter2.RDS")))
vectors <- as.matrix(readRDS(file.path(args[1L], "peak_embedding.RDS")))
cell_cols <- grep("^cell_", names(expected), value = TRUE)
if (!identical(rownames(counts), expected$peak) ||
    !identical(colnames(counts), cell_cols) ||
    !all(counts == as.matrix(expected[, cell_cols]))) {
    stop("Counts, filtered peaks or cell order do not match expected.tsv")
}
if (!identical(rownames(vectors), expected$peak) || ncol(vectors) != 16L ||
    !is.numeric(vectors) || any(!is.finite(vectors))) {
    stop("Embedding dimensions, peak order or numeric values are invalid")
}
if (any(vectors[3L, ] != 0) || any(rowSums(abs(vectors[1:2, ])) == 0)) {
    stop("Only the peak whose TF is absent from the PPI should have a zero vector")
}
if (trained) {
    tf <- as.matrix(read.table(file.path(args[1L], "node2vec_embeddings.txt"),
                               skip = 1L, header = FALSE, row.names = 1L))
    stopifnot(ncol(tf) == 16L)
    target <- rbind(tf["TF_A", ] + tf["TF_B", ], tf["TF_B", ], rep(0, 16L))
    if (max(abs(vectors - target)) > 1e-12) stop("Incorrect sums of trained TF embeddings")
} else {
    # With the fixed vectors the j-th entry is 3j+1, 2j+1 and 0, respectively.
    reference <- outer(expected$slope, seq_len(16L)) + expected$intercept
    if (!all(vectors == reference)) {
        stop("Fixed vector sums differ from expected.tsv. For trained vectors use --trained.")
    }
}
message("PASS: 3 peaks x 3 cells, 3 x 16 embeddings, correct peak and cell order, ",
        if (trained) "all trained vector sums correct." else "all fixed vector sums correct.")
