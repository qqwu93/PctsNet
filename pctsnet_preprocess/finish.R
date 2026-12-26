#!/usr/bin/env Rscript
# Retain all motif-positive peaks and sum distinct TF vectors in embedding order.
suppressPackageStartupMessages({
  library(Matrix)
  library(data.table)
})
setDTthreads(1L)
args <- commandArgs(trailingOnly = TRUE)
compact <- length(args) == 6L && args[2L] == "--compact"
if (length(args) != 1L && !compact) {
  stop("Usage: finish.R OUT [--compact FILTERED_RDS BED VECTORS METADATA_OR_DASH]")
}
out <- function(name) file.path(args[1L], name)

counts <- readRDS(if (compact) args[3L] else out("count_matrix_filter.RDS"))
if (compact) {
  # embedding_indices.tsv refers to positions in the BED file, not arbitrary peak IDs.
  bed <- fread(args[4L], header = FALSE, sep = "\t", colClasses = "character",
               quote = "", na.strings = NULL)
  if (ncol(bed) != 3L || !identical(rownames(counts), paste0(bed$V1, ":", bed$V2, "-", bed$V3))) {
    stop("BED coordinates and filtered matrix row names must match in the same order")
  }
  if (args[6L] != "-") {
    meta <- read.delim(args[6L], header = TRUE, row.names = 1L, check.names = FALSE,
                       colClasses = "character", na.strings = NULL, quote = "", comment.char = "")
    if (!identical(rownames(meta), colnames(counts))) {
      stop("Filtered metadata rows must match the matrix columns in the same order")
    }
    if (!file.copy(args[6L], out("metadata_filter.tsv"))) stop("Cannot copy filtered metadata")
  }
  writeLines(c(as.character(getRversion()), getNamespaceVersion("Matrix"),
               getNamespaceVersion("data.table")), out("R_versions.txt"))
}
vec_file <- if (compact) args[5L] else out("node2vec_embeddings.txt")
header <- scan(vec_file, what = integer(), nlines = 1L, quiet = TRUE)
if (length(header) != 2L || anyNA(header) || any(header <= 0L)) {
  stop("Expected a word2vec text header with the number of TFs and vector dimension")
}
emb <- read.table(vec_file, header = FALSE, skip = 1L, row.names = 1L,
                  colClasses = c("character", rep("numeric", header[2L])),
                  quote = "", comment.char = "", check.names = FALSE)
emb <- as.matrix(emb)
if (!identical(dim(emb), header) || any(!is.finite(emb))) {
  stop("Invalid word2vec dimensions or non-finite TF embeddings")
}
# Use V2 through V17 for new runs and preserve the width of archived vectors.
colnames(emb) <- paste0("V", seq_len(ncol(emb)) + 1L)

# Keep index columns as text while validating syntax, including single-TF cases.
idx <- read.delim(out("embedding_indices.tsv"), header = TRUE, row.names = NULL,
                  colClasses = "character", check.names = FALSE, na.strings = NULL,
                  quote = "", comment.char = "", fill = FALSE)
if (!identical(names(idx), c("peak_index", "tf_indices")) || !nrow(idx)) {
  stop("Expected nonempty embedding_indices.tsv with peak_index and tf_indices")
}
if (any(!grepl("^[1-9][0-9]*$", idx$peak_index))) stop("Invalid peak_index syntax")
kept <- suppressWarnings(as.integer(idx$peak_index))
if (anyNA(kept) || any(kept > nrow(counts)) || is.unsorted(kept, strictly = TRUE)) {
  stop("peak_index must contain strictly increasing 1-based indices within the filtered matrix")
}
if (any(!nzchar(idx$tf_indices)) || any(grepl("[^0-9,]|^,|,$|,,", idx$tf_indices))) {
  stop("tf_indices must be comma-separated positive integers or a single 0")
}
removed <- setdiff(seq_len(nrow(counts)), kept)
final_counts <- counts[kept, , drop = FALSE]
peak_emb <- matrix(0, nrow = length(kept), ncol = ncol(emb),
                   dimnames = list(rownames(final_counts), colnames(emb)))
num_edges <- 0
zero_tf <- 0L
for (i in seq_along(kept)) {
  # A motif hit is retained even when no matching TF occurs in the PPI vocabulary.
  x <- idx$tf_indices[i]
  if (x == "0") {
    zero_tf <- zero_tf + 1L
    next
  }
  tf <- suppressWarnings(as.integer(strsplit(x, ",", fixed = TRUE)[[1L]]))
  if (anyNA(tf) || min(tf) < 1L || max(tf) > nrow(emb) || is.unsorted(tf, strictly = TRUE)) {
    stop("Invalid or duplicate TF index for peak_index ", kept[i])
  }
  peak_emb[i, ] <- colSums(emb[tf, , drop = FALSE])
  num_edges <- num_edges + length(tf)
}

# Bound the size of dense conversions for wide, sparse count matrices.
write_peak_csv <- function(x, path) {
  chunk <- max(1L, min(4096L, floor(1e6 / ncol(x))))
  for (first in seq.int(1L, nrow(x), by = chunk)) {
    rows <- seq.int(first, min(first + chunk - 1L, nrow(x)))
    block <- as.data.table(as.matrix(x[rows, , drop = FALSE]), keep.rownames = "peak")
    fwrite(block, path, append = first > 1L, col.names = first == 1L, quote = "auto")
  }
}

if (!compact) {
  saveRDS(removed, out("no_motif_peaks_index.RDS"))
  saveRDS(rownames(counts)[removed], out("no_motif_peaks.RDS"))
  write_peak_csv(final_counts, out("count_matrix_filter2.csv"))
  saveRDS(peak_emb, out("peak_embedding.RDS"))
}
saveRDS(final_counts, out("count_matrix_filter2.RDS"))
write_peak_csv(peak_emb, out("peak_embedding.csv"))

stats_path <- out("matrix_stats.tsv")
stats <- data.table(metric = c("motif_peaks", "no_motif_peaks", "zero_tf_peaks",
                               "embedding_dim", "embedding_tfs", "embedded_peak_tf_pairs"),
                    value = c(nrow(final_counts), length(removed), zero_tf,
                              ncol(emb), nrow(emb), num_edges))
if (file.exists(stats_path)) {
  previous <- fread(stats_path, sep = "\t")
  stats <- rbind(previous[!metric %in% stats$metric], stats)
}
fwrite(stats, stats_path, sep = "\t")
message(sprintf("Retained %d motif-positive peaks, including %d with no TF vector",
                length(kept), zero_tf))
