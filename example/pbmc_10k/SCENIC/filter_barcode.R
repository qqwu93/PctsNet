#!/usr/bin/env Rscript
# Prepare the PBMC 10K RNA matrix and annotations for a SCENIC loom file.
args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 3L) {
  stop("Usage: Rscript filter_barcode.R RNA_RDS CLUSTER_RDS OUTPUT_DIR", call. = FALSE)
}
suppressPackageStartupMessages(library(Matrix))

rna_filter <- readRDS(args[[1L]])
cluster <- readRDS(args[[2L]])
out <- args[[3L]]

if (!inherits(rna_filter, "sparseMatrix") && !is.matrix(rna_filter)) {
  stop("Expected an RNA count matrix with genes in rows and cells in columns.")
}
genes <- rownames(rna_filter)
barcodes <- colnames(rna_filter)
if (is.null(genes) || is.null(barcodes) || anyNA(genes) || anyNA(barcodes) ||
    any(!nzchar(genes)) || any(!nzchar(barcodes)) || anyDuplicated(barcodes)) {
  stop("The matrix must have gene names and unique cell barcodes.")
}
if (!is.data.frame(cluster) || !("V1" %in% names(cluster)) ||
    nrow(cluster) != ncol(rna_filter) || anyNA(cluster$V1)) {
  stop("Expected one V1 cluster label per RNA column, in the same order.")
}

# Use one index for both the matrix columns and the cell annotations.
labels <- as.character(cluster$V1)
target <- c("0", "3", "5")
if (!all(target %in% labels)) stop("Expected clusters 0, 3 and 5 in cluster.RDS.")
index <- which(labels %in% target)
sub_count <- rna_filter[, index, drop = FALSE]
sub_barcodes <- colnames(sub_count)
sub_genes <- rownames(sub_count)
sub_cluster <- labels[index]

if (!dir.exists(out) && !dir.create(out, recursive = TRUE)) {
  stop("Cannot create output directory: ", out)
}
files <- file.path(out, c("sub_rna.mtx", "sub_genes.tsv", "sub_barcodes.tsv", "sub_cluster.csv"))
if (any(file.exists(files))) stop("Output files already exist. Choose another directory.")

# Matrix Market stores values and dimensions. The three side files have no header.
invisible(writeMM(as(sub_count, "CsparseMatrix"), file = files[1L]))
write.table(sub_genes, files[2L], sep = "\t", quote = FALSE,
            row.names = FALSE, col.names = FALSE)
write.table(sub_barcodes, files[3L], sep = "\t", quote = FALSE,
            row.names = FALSE, col.names = FALSE)
write.table(sub_cluster, files[4L], sep = ",", quote = FALSE,
            row.names = FALSE, col.names = FALSE)

message("Exported ", nrow(sub_count), " genes and ", ncol(sub_count), " cells to ", out)
print(table(cluster = sub_cluster))
