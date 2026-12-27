#!/usr/bin/env Rscript
# PBMC 10K trajectory and pseudotime for Figure 5.
args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 4L) {
  stop("Usage: Rscript Trajectory_pseudotime.R RNA_RDS CLUSTER_RDS FA_COORDINATES_CSV OUTPUT_DIR",
       call. = FALSE)
}
out <- args[[4L]]
trajectory_pdf <- file.path(out, "clusters_trajectory.pdf")
pseudotime_pdf <- file.path(out, "clusters_pseudotime.pdf")
if (any(file.exists(c(trajectory_pdf, pseudotime_pdf)))) {
  stop("Output PDF already exists. Choose a new output directory.")
}

suppressPackageStartupMessages({
  library(Matrix)
  library(Seurat)
  library(viridisLite)
})

rna <- readRDS(args[[1L]])
cluster <- readRDS(args[[2L]])
fa_coordinates <- read.csv(args[[3L]])
cells <- colnames(rna)
if (is.null(cells) || anyNA(cells) || anyDuplicated(cells) ||
    !is.data.frame(cluster) || !("V1" %in% names(cluster)) ||
    nrow(cluster) != length(cells) || anyNA(cluster$V1)) {
  stop("Expected one V1 cluster label per RNA matrix column, in the original order.")
}
target <- c("0", "3", "5")
keep <- as.character(cluster$V1) %in% target
if (!all(target %in% as.character(cluster$V1)) ||
    !all(c("x", "y") %in% names(fa_coordinates)) || nrow(fa_coordinates) != sum(keep)) {
  stop("Expected x,y coordinates for clusters 0, 3 and 5. Selected ", sum(keep),
       " cells but found ", nrow(fa_coordinates), " coordinate rows.")
}
rd <- as.matrix(fa_coordinates[, c("x", "y"), drop = FALSE])
if (!is.numeric(rd) || any(!is.finite(rd))) stop("Coordinates must be finite numbers.")
# Both inputs are positional. The coordinates follow the selected RNA columns.
rownames(rd) <- cells[keep]

suppressPackageStartupMessages(library(slingshot))
if (!dir.exists(out) && !dir.create(out, recursive = TRUE)) stop("Cannot create ", out)
pbmc <- CreateSeuratObject(counts = rna)
pbmc <- NormalizeData(pbmc)
pbmc <- FindVariableFeatures(pbmc, selection.method = "vst", nfeatures = 2000)
all.genes <- rownames(pbmc)
pbmc <- ScaleData(pbmc, features = all.genes)
pbmc <- RunPCA(pbmc, features = VariableFeatures(object = pbmc))
pbmc <- FindNeighbors(pbmc, dims = 1:10)
pbmc <- FindClusters(pbmc, resolution = 0.5)
pbmc <- RunUMAP(pbmc, dims = 1:10)
# As in the original analysis, Slingshot uses the supplied labels and coordinates.
pbmc$seurat_clusters <- setNames(as.factor(cluster$V1), cells)
Idents(pbmc) <- "seurat_clusters"
sce_sub <- subset(pbmc, idents = target)
cl <- Idents(sce_sub)[rownames(rd)]
stopifnot(nrow(rd) == length(cl), !anyNA(cl), identical(names(cl), rownames(rd)))
lin <- slingshot(rd, clusterLabels = cl, start.clus = "3")
colors <- c(
  "0" = "#F8766D",
  "3" = "#00BFC4",
  "5" = "#C77CFF"
)
pseudo_values <- slingPseudotime(lin)
if (ncol(pseudo_values) != 1L) stop("Expected a single lineage for this PBMC example.")
colors_pseudo <- viridis(100)[cut(pseudo_values[, 1L], breaks = 100)]

pdf(trajectory_pdf, width = 8, height = 6)
plot(rd, col = colors[as.character(cl)], pch=16, asp = 1, cex = 0.5,
     xlab = "UMAP-1", ylab = "UMAP-2", main = "Clusters Trajectory")
lines(SlingshotDataSet(lin), lwd = 2, col = 'black')
dev.off()

pdf(pseudotime_pdf, width = 8, height = 6)
plot(rd, col = colors_pseudo, pch=16, asp = 1, cex = 0.5,
     xlab = "UMAP-1", ylab = "UMAP-2", main = "Pseudotime")
lines(SlingshotDataSet(lin), lwd = 2, col = 'black')
dev.off()
