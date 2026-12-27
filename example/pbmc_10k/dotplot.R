#!/usr/bin/env Rscript
# Figure 5: marker gene expression in the PBMC 10K clusters shown on the UMAP.
args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 3L && !(length(args) == 4L && args[[4L]] == "--figure5")) {
  stop("Usage: Rscript dotplot.R RNA_FILTER_RDS CLUSTERS_CSV OUTPUT_PDF [--figure5]",
       call. = FALSE)
}
figure5 <- length(args) == 4L
output <- args[[3L]]
if (file.exists(output)) stop("Output already exists: ", output)

suppressPackageStartupMessages({
  library(Matrix)
  library(Seurat)
  library(ggplot2)
})

counts <- readRDS(args[[1L]])
cluster <- read.csv(args[[2L]], header = TRUE)
cells <- colnames(counts)
if (is.null(cells) || anyNA(cells) || any(!nzchar(cells)) || anyDuplicated(cells)) {
  stop("The RNA matrix must have unique, nonempty cell IDs.")
}
# As in umap.R, each row is a label for the corresponding RNA matrix column.
if (ncol(cluster) != 1L || !names(cluster)[1L] %in% c("x", "X0") ||
    nrow(cluster) != length(cells)) {
  stop("Expected one column (x or X0) with one cluster label per cell in matrix order.")
}
labels <- cluster[[1L]]
if (anyNA(labels) || any(!nzchar(trimws(as.character(labels))))) {
  stop("Missing cluster label.")
}
names(labels) <- cells

# Display FCGR3A as CD16 in the figure, leaving the input RDS unchanged.
if ("FCGR3A" %in% rownames(counts) && !"CD16" %in% rownames(counts)) {
  rownames(counts)[rownames(counts) == "FCGR3A"] <- "CD16"
}
markers <- c("CD3D", "CD3E", "CD4", "CD8A", "CD8B", "ZNF683",
             "FCER1A", "CD14", "CD68", "CD16", "CD79A", "CD79B")
if (figure5) {
  # Match the ten x-axis labels in the supplied Figure 5 PDF.
  markers <- c("CD3D", "CD3E", "CD4", "CD8A", "CD8B",
               "CD14", "CD68", "CD16", "CD79A", "CD79B")
}

seurat_obj <- CreateSeuratObject(counts = counts)
seurat_obj$cluster <- labels[colnames(seurat_obj)]
seurat_obj <- NormalizeData(seurat_obj, verbose = FALSE)
markers_in_data <- intersect(markers, rownames(seurat_obj))
if (!length(markers_in_data)) stop("No marker genes were found in the RNA matrix.")
if (figure5 && length(markers_in_data) != length(markers)) {
  stop("Missing Figure 5 markers: ", paste(setdiff(markers, markers_in_data), collapse = ", "))
}
seurat_obj <- ScaleData(seurat_obj, features = markers_in_data, verbose = FALSE)

p <- DotPlot(seurat_obj, features = markers_in_data, group.by = "cluster",
             scale = FALSE) +
  RotatedAxis() + ggtitle("Marker gene expression across clusters")
# Keep the original point outline when using ggplot2's theme-based defaults.
if (utils::packageVersion("ggplot2") >= "4.0.0") {
  p <- p + theme(geom = element_geom(borderwidth = 0.5))
}

# With scale = FALSE, Seurat uses log1p(mean normalized expression) for color.
p$data <- subset(p$data, avg.exp.scaled >= 0.42)
if (!nrow(p$data)) stop("No marker and cluster combinations passed the display cutoff.")
# Use ggplot2's default size scale as in the original figure.
p_final <- suppressMessages(
  p + scale_size_continuous() +
    scale_color_gradientn(
      colors = c("#39568C", "#21908C", "#5DC863", "#FDE725"),
      limits = c(0, 3),
      values = scales::rescale(c(0.5, 1.0, 1.5, 2.5)),
      name = "Average Expression"
    )
)

if (!dir.exists(dirname(output)) && !dir.create(dirname(output), recursive = TRUE)) {
  stop("Cannot create the output directory: ", dirname(output))
}
ggsave(output, plot = p_final, device = "pdf", width = 10, height = 6, units = "in")
