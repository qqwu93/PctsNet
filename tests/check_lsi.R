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
saveRDS(counts, file("count_matrix_filter2.RDS"))
meta <- data.frame(label = sprintf("%03d", seq_along(cells)), row.names = cells)
write.table(meta[rev(cells), , drop = FALSE], file("metadata_filter.tsv"), sep = "\t", quote = FALSE)
run <- function(name, ...) {
  status <- system2(file.path(R.home("bin"), "Rscript"),
                    shQuote(c("--vanilla", entry, "--counts", file("count_matrix_filter2.RDS"),
                              "--out", file(name), ...)))
  stopifnot(status == 0L)
  expected <- "signac_reductions.csv"
  if ("--metadata" %in% c(...)) expected <- c(expected, "signac_metadata.tsv")
  stopifnot(setequal(list.files(file(name), all.files = TRUE, no.. = TRUE), expected))
  tab <- read.csv(file.path(file(name), "signac_reductions.csv"),
                  colClasses = c(cell_id = "character"), check.names = FALSE)
  stopifnot(identical(tab$cell_id, cells))
  rownames(tab) <- tab$cell_id
  as.matrix(tab[, -1L, drop = FALSE])
}
x <- run("labeled", "--metadata", file("metadata_filter.tsv"), "--dims", "7")
y <- run("unlabeled", "--dims", "7")
z <- run("default")
stopifnot(identical(rownames(x), cells), identical(dim(x), c(18L, 7L)),
          identical(dim(z), c(18L, 17L)), all(is.finite(x)),
          isTRUE(all.equal(abs(x), abs(y), tolerance = 1e-7)),
          !file.exists(file("unlabeled/signac_metadata.tsv")))
aligned <- read.delim(file("labeled/signac_metadata.tsv"), colClasses = "character")
stopifnot(identical(aligned$cell_id, cells), identical(aligned$label, meta$label))
message("PASS: Signac LSI retained cell IDs and order, aligned metadata, and capped dimensions.")
