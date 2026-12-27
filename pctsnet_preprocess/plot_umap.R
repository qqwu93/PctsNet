#!/usr/bin/env Rscript
# Plot the cell embeddings and Louvain assignments exported by pctsnet-cells.
args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 3L) {
  stop("Usage: Rscript plot_umap.R COUNTS_RDS CELLS_DIR OUTPUT_PDF", call. = FALSE)
}
output <- args[[3L]]
if (file.exists(output)) stop("Output already exists: ", output)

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
read_cells <- function(filename, sep) {
  tab <- read.table(file.path(args[[2L]], filename), header = TRUE, sep = sep,
                    check.names = FALSE, colClasses = "character",
                    comment.char = "", na.strings = NULL, quote = "\"")
  if (!"cell_id" %in% names(tab) || anyDuplicated(tab$cell_id) ||
      !setequal(cells, tab$cell_id)) {
    stop("Cell IDs in ", filename, " must match the count matrix exactly.")
  }
  tab[match(cells, tab$cell_id), , drop = FALSE]
}
embeddings <- read_cells("cell_embeddings.csv", ",")
clusters <- read_cells("cell_clusters.tsv", "\t")
axes <- paste0("z", 1:30)
if (!all(axes %in% names(embeddings))) stop("Expected embedding columns z1 through z30.")
if (!"cluster" %in% names(clusters) || any(!nzchar(trimws(clusters$cluster)))) {
  stop("Each cell must have a predicted cluster.")
}
z <- as.matrix(embeddings[, axes, drop = FALSE])
storage.mode(z) <- "double"
if (any(!is.finite(z))) stop("Cell embeddings must be finite.")
dimnames(z) <- list(cells, paste0("PCTSNET_", 1:30))

# The learned coordinates replace the LSI coordinates in the original script.
# Cluster assignments supply plot labels only.
pbmc <- CreateSeuratObject(counts = counts, assay = "peaks", min.cells = 0, min.features = 0)
pbmc[["pctsnet"]] <- CreateDimReducObject(embeddings = z, key = "PCTSNET_", assay = "peaks")
pbmc$cluster <- factor(clusters$cluster)
pbmc <- RunUMAP(pbmc, reduction = "pctsnet", dims = 2:30, seed.use = 42L,
                n.neighbors = min(30L, length(cells) - 1L), verbose = FALSE)

if (!dir.exists(dirname(output)) && !dir.create(dirname(output), recursive = TRUE)) {
  stop("Cannot create output directory: ", dirname(output))
}
pdf(output, width = 6, height = 5, useDingbats = FALSE)
tryCatch({
  p <- DimPlot(pbmc, reduction = "umap", group.by = "cluster", label = TRUE) + NoLegend()
  print(p)
}, finally = dev.off())
