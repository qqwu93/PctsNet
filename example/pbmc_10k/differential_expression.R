#!/usr/bin/env Rscript
# PBMC 10K: differential expression among clusters 0, 3 and 5.
# Run from the repository root with the original cell assignments:
# Rscript --vanilla example/pbmc_10k/differential_expression.R \
#   data/pbmc_10k/rna_filter.RDS /path/to/clusters_by_cell.csv \
#   results_pbmc_10k/differential_expression.pdf
#
# The reference PDF uses clusters 0 (1,248 cells), 3 (1,396) and 5 (1,443).
# Supply a CSV with cell_id and cluster columns for this subset or the full data.
# The reference labels are external to the repository. The clusters.csv in the
# UMAP example contains different Signac labels and produces a different heatmap.
args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 3L) {
  stop("Usage: Rscript differential_expression.R RNA_RDS CLUSTERS_CSV OUTPUT_PDF",
       call. = FALSE)
}
output <- args[[3L]]
if (file.exists(output)) stop("Output already exists: ", output)

suppressPackageStartupMessages({
  library(Matrix)
  library(ggplot2)
  library(Seurat)
  library(dplyr)
})

counts <- readRDS(args[[1L]])
cluster <- read.csv(args[[2L]], header = TRUE, colClasses = "character")
cells <- colnames(counts)
if (is.null(cells) || anyNA(cells) || any(!nzchar(cells)) || anyDuplicated(cells)) {
  stop("Expected unique, nonempty cell IDs in the RNA matrix.")
}

if (all(c("cell_id", "cluster") %in% names(cluster))) {
  # The heatmap labels may contain just the three selected clusters.
  ids <- cluster$cell_id
  if (anyNA(ids) || anyDuplicated(ids) || !all(ids %in% cells)) {
    stop("Each cluster-table cell ID must match a unique RNA matrix column.")
  }
  labels <- setNames(cluster$cluster, ids)
} else if (identical(names(cluster), "x") && nrow(cluster) == length(cells)) {
  # A single-column label file must follow the RNA matrix column order.
  labels <- setNames(cluster$x, cells)
} else {
  stop("Provide cell_id and cluster, or a single x column in RNA matrix order.")
}
if (anyNA(labels) || any(!nzchar(labels))) stop("Missing cluster label.")

target <- c("0", "3", "5")
if (!all(target %in% labels)) stop("Expected cells in clusters 0, 3 and 5.")
index <- which(labels[cells] %in% target)
counts <- counts[, index, drop = FALSE]
seurat_obj <- CreateSeuratObject(counts = counts, assay = "RNA")
seurat_obj$cluster <- factor(labels[colnames(seurat_obj)], levels = target)
Idents(seurat_obj) <- "cluster"
print(table(Idents(seurat_obj), useNA = "always"))
if (!identical(as.integer(table(Idents(seurat_obj))), c(1248L, 1396L, 1443L))) {
  warning("Cluster sizes differ from the reference PDF. Check the supplied labels.",
          call. = FALSE)
}
seurat_obj <- NormalizeData(seurat_obj, verbose = FALSE)

# Each cluster is compared with the other two. Keep the order returned by Seurat.
seurat_obj.markers <- FindAllMarkers(seurat_obj, only.pos = TRUE)
if (!nrow(seurat_obj.markers)) stop("No positive markers were found.")
top10 <- seurat_obj.markers %>%
  group_by(cluster) %>%
  dplyr::filter(avg_log2FC > 1) %>%
  slice_head(n = 10) %>%
  ungroup()
if (!all(target %in% as.character(top10$cluster))) {
  stop("At least one cluster has no markers with avg_log2FC > 1.")
}

genes <- unique(as.character(top10$gene))
seurat_obj <- ScaleData(seurat_obj, features = genes, verbose = FALSE)
p <- DoHeatmap(seurat_obj, features = genes) + NoLegend()
if (!dir.exists(dirname(output)) && !dir.create(dirname(output), recursive = TRUE)) {
  stop("Cannot create the output directory: ", dirname(output))
}
# Match the dimensions of the reference PDF.
ggsave(output, plot = p, device = "pdf", width = 14, height = 10, units = "in")
