#!/usr/bin/env Rscript
# Plot PctsNet cell embeddings with the predicted cluster labels.
args <- commandArgs(trailingOnly = TRUE)
if (length(args) == 3L) {
  embedding_file <- file.path(args[2L], "cell_embeddings.csv")
  cluster_file <- file.path(args[2L], "cell_clusters.tsv")
} else if (length(args) == 4L) {
  embedding_file <- args[2L]
  cluster_file <- args[3L]
} else {
  stop("Usage: Rscript plot_umap.R COUNTS_RDS (CELLS_DIR | EMBEDDINGS_CSV CLUSTERS_FILE) OUTPUT_PDF",
       call. = FALSE)
}
output <- args[[length(args)]]
if (file.exists(output)) stop("Output already exists: ", output)
for (path in c(args[1L], embedding_file, cluster_file)) {
  if (!file.exists(path)) stop("Missing input: ", path)
}

suppressPackageStartupMessages({
  library(Matrix)
  library(Seurat)
})

counts <- readRDS(args[[1L]])
if (is.data.frame(counts)) counts <- as.matrix(counts)
cells <- colnames(counts)
if (length(cells) < 4L || anyNA(cells) || any(!nzchar(cells)) || anyDuplicated(cells)) {
  stop("The count matrix must have at least four cells with unique, nonempty IDs.")
}

# Preserve cell IDs such as 001 and align each table to the count matrix.
align_cells <- function(tab, filename) {
  if (anyDuplicated(names(tab)) || !"cell_id" %in% names(tab) || anyDuplicated(tab$cell_id) ||
      !setequal(cells, tab$cell_id)) {
    stop("Cell IDs in ", filename, " must match the count matrix exactly.")
  }
  tab[match(cells, tab$cell_id), , drop = FALSE]
}
fields <- names(read.csv(embedding_file, nrows = 0L, check.names = FALSE))
if ("cell_id" %in% fields) {
  # The tables from pctsnet-cells can be in different row orders.
  embeddings <- read.csv(embedding_file, check.names = FALSE, colClasses = "character",
                         na.strings = NULL)
  embeddings <- align_cells(embeddings, embedding_file)
  axes <- paste0("z", seq_len(ncol(embeddings) - 1L))
  if (!all(axes %in% names(embeddings))) stop("Expected consecutive columns z1, z2, ...")
  data <- as.matrix(embeddings[, axes, drop = FALSE])
  cluster <- read.delim(cluster_file, check.names = FALSE, colClasses = "character",
                        na.strings = NULL)
  cluster <- align_cells(cluster, cluster_file)
  if (!"cluster" %in% names(cluster)) stop("Expected a cluster column in ", cluster_file)
  cluster$label <- cluster$cluster
} else {
  # Headerless embedding.csv has no cell IDs. Its rows must follow the count matrix.
  data <- as.matrix(read.csv(embedding_file, header = FALSE))
  cluster <- read.csv(cluster_file, check.names = FALSE, colClasses = "character",
                      na.strings = NULL)
  if (!"label" %in% names(cluster)) stop("Expected a label column in ", cluster_file)
  if ("cell_id" %in% names(cluster)) cluster <- align_cells(cluster, cluster_file)
  if (nrow(data) != length(cells) || nrow(cluster) != length(cells)) {
    stop("Expected one embedding row and one cluster label per cell.")
  }
  message("Using count-matrix column order for inputs without cell IDs.")
}
if (ncol(data) < 30L) stop("UMAP dimensions 2:30 require at least 30 embedding columns.")
storage.mode(data) <- "double"
if (any(!is.finite(data))) stop("Cell embeddings must be finite.")
if (anyNA(cluster$label) || any(!nzchar(trimws(cluster$label)))) {
  stop("Each cell must have a predicted cluster.")
}
rownames(data) <- colnames(counts)

# The "lsi" reduction holds the learned cell embeddings for visualization.
pbmc <- CreateSeuratObject(
  counts = counts,
  assay = "peaks",
  min.cells = 0,
  min.features = 0
)
colnames(data) <- paste0("LSI_", seq_len(ncol(data)))
pbmc[["lsi"]] <- CreateDimReducObject(
  embeddings = data,
  key = "LSI_",
  assay = "peaks"
)
cluster_char <- as.character(cluster$label)
pbmc$label <- cluster_char
Idents(pbmc) <- pbmc$label
pbmc <- RunUMAP(object = pbmc, reduction = "lsi", dims = 2:30, seed.use = 42L,
                n.neighbors = min(30L, length(cells) - 1L), verbose = FALSE)

if (!dir.exists(dirname(output)) && !dir.create(dirname(output), recursive = TRUE)) {
  stop("Cannot create output directory: ", dirname(output))
}
pdf(output, width = 6, height = 5, useDingbats = FALSE)
tryCatch({
  p <- DimPlot(object = pbmc, reduction = "umap", label = TRUE) + NoLegend()
  print(p)
}, finally = dev.off())
