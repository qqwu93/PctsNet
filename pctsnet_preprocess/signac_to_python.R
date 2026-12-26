#!/usr/bin/env Rscript
# Compute the LSI representation consumed by the cell model. Labels are optional
# and are aligned for evaluation only. Peak coordinates stay in the input RDS.
usage <- paste(
  "Rscript --vanilla signac_to_python.R --counts count_matrix_filter2.RDS",
  "--out NEW_DIRECTORY [--metadata metadata_filter.tsv] [--dims 50] [--seed 1234]"
)
argv <- commandArgs(trailingOnly = TRUE)
if (any(argv %in% c("-h", "--help"))) {
  cat(usage, "\n")
  quit(status = 0L)
}
if (!length(argv) || length(argv) %% 2L) stop(usage, call. = FALSE)
flags <- argv[seq.int(1L, length(argv), by = 2L)]
if (anyDuplicated(flags) || !all(c("--counts", "--out") %in% flags) ||
    !all(flags %in% c("--counts", "--out", "--metadata", "--dims", "--seed"))) {
  stop(usage, call. = FALSE)
}
opts <- list(dims = "50", seed = "1234")
opts[substring(flags, 3L)] <- as.list(argv[seq.int(2L, length(argv), by = 2L)])
as_number <- function(value, name, minimum) {
  n <- suppressWarnings(as.integer(value))
  if (!grepl("^[0-9]+$", value) || is.na(n) || n < minimum) {
    stop(name, " must be an integer between ", minimum, " and ", .Machine$integer.max)
  }
  n
}
dims <- as_number(opts$dims, "--dims", 1L)
seed <- as_number(opts$seed, "--seed", 0L)
if (!file.exists(opts$counts)) stop("Missing count matrix: ", opts$counts)
if (!is.null(opts$metadata) && !file.exists(opts$metadata)) {
  stop("Missing cell metadata: ", opts$metadata)
}
if (!nzchar(opts$out) || (file.exists(opts$out) && (!dir.exists(opts$out) ||
    length(list.files(opts$out, all.files = TRUE, no.. = TRUE))))) {
  stop("--out must be a new or empty directory: ", opts$out)
}

suppressPackageStartupMessages(library(Matrix))
for (pkg in c("data.table", "SeuratObject", "Signac")) {
  if (!requireNamespace(pkg, quietly = TRUE)) stop("Missing R package: ", pkg)
}
counts <- readRDS(opts$counts)
if (is.data.frame(counts)) counts <- as.matrix(counts)
if (!(is.matrix(counts) && (is.numeric(counts) || is.logical(counts))) &&
    !is(counts, "dMatrix") && !is(counts, "nMatrix") && !is(counts, "lMatrix")) {
  stop("--counts must contain a numeric peak-by-cell matrix")
}
check_ids <- function(ids, name) {
  if (is.null(ids) || anyNA(ids) || any(!nzchar(trimws(ids))) ||
      any(grepl("[\t\r\n]", ids)) || anyDuplicated(ids)) {
    stop(name, " IDs must be unique and nonempty, without tabs or newlines")
  }
}
cells <- colnames(counts)
peaks <- rownames(counts)
check_ids(cells, "Cell")
check_ids(rownames(counts), "Peak")
if (min(dim(counts)) < 2L || anyNA(counts) || min(counts) < 0 || !is.finite(max(counts))) {
  stop("LSI requires finite nonnegative counts, at least two cells and two peaks")
}
if (any(colSums(counts) == 0)) stop("Zero-depth cells detected after filtering")

if (!is.null(opts$metadata)) {
  # Accept either an explicit cell-ID header or write.table's row-name format.
  meta <- read.delim(opts$metadata, header = TRUE, row.names = 1L, check.names = FALSE,
                     colClasses = "character", na.strings = NULL, quote = "",
                     comment.char = "", fill = FALSE)
  check_ids(rownames(meta), "Metadata cell")
  idx <- match(cells, rownames(meta))
  if (anyNA(idx)) stop("Missing metadata for ", cells[which(is.na(idx))[1L]])
  if (ncol(meta) == 1L) names(meta) <- "label"
  if (sum(names(meta) == "label") != 1L) stop("Metadata needs one label column")
  labels <- data.frame(cell_id = cells, label = meta[["label"]][idx], stringsAsFactors = FALSE)
}

# Signac delegates TF-IDF, feature selection and SVD to the assay. No genome
# annotations, UMAP or Seurat graph clustering are used in this calculation.
# Temporary keys prevent Seurat's feature-name normalization from merging IDs.
keys <- paste0("cell", seq_along(cells))
dimnames(counts) <- list(paste0("peak", seq_len(nrow(counts))), keys)
if (!inherits(counts, "dgCMatrix")) {
  counts <- as(as(as(counts, "dMatrix"), "generalMatrix"), "CsparseMatrix")
}
set.seed(seed)
assay <- SeuratObject::CreateAssayObject(counts = counts, min.cells = 0, min.features = 0)
assay <- Signac::RunTFIDF(assay)
assay <- Signac::FindTopFeatures(assay, min.cutoff = "q10")
n_features <- length(SeuratObject::VariableFeatures(assay))
n <- min(dims, ncol(assay) - 1L, n_features - 1L)
if (n < 1L) stop("At least two peaks must pass Signac feature selection (q10)")
if (n < dims) message("Using ", n, " LSI components for the available cells and peaks")
lsi <- Signac::RunSVD(assay, assay = "peaks", n = n)
reductions <- SeuratObject::Embeddings(lsi)
if (!identical(dim(reductions), c(length(cells), n)) ||
    !setequal(rownames(reductions), keys) || any(!is.finite(reductions))) {
  stop("Unexpected cell IDs, dimensions or nonfinite Signac LSI values")
}
reductions <- reductions[keys, , drop = FALSE]
rownames(reductions) <- cells

if (!dir.exists(opts$out) && !dir.create(opts$out, recursive = TRUE)) {
  stop("Cannot create output directory: ", opts$out)
}
out <- function(name) file.path(opts$out, name)
saveRDS(reductions, out("signac_reductions.RDS"))
# Export from the very same RDS used for LSI. Bound the dense conversion to
# about one million entries even for wide matrices. Keep the original IDs.
chunk <- max(1L, min(4096L, floor(1e6 / ncol(counts))))
for (first in seq.int(1L, nrow(counts), by = chunk)) {
  rows <- seq.int(first, min(first + chunk - 1L, nrow(counts)))
  block <- as.matrix(counts[rows, , drop = FALSE])
  dimnames(block) <- list(peaks[rows], cells)
  tab <- data.table::as.data.table(block, keep.rownames = "peak")
  data.table::fwrite(tab, out("signac_counts.csv"), append = first > 1L,
                     col.names = first == 1L, nThread = 1L)
}
writeLines(c(paste("Signac", as.character(packageVersion("Signac"))),
             paste("SeuratObject", as.character(packageVersion("SeuratObject"))),
             paste("seed", seed), paste("lsi_components", n),
             paste("top_features", n_features)), out("lsi_settings.txt"))
data.table::fwrite(data.frame(cell_id = cells, reductions, check.names = FALSE,
                             row.names = NULL), out("signac_reductions.csv"), nThread = 1L)
if (!is.null(opts$metadata)) {
  data.table::fwrite(labels, out("signac_metadata.tsv"), sep = "\t", nThread = 1L)
}
message(sprintf("Signac %s, q10, seed %d: %d features, %d cells x %d LSI components",
                as.character(packageVersion("Signac")), seed, n_features, nrow(reductions), n))
