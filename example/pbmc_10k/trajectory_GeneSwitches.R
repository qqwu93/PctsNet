#!/usr/bin/env Rscript
# Figure 5. PBMC 10K trajectory, pseudotime, GeneSwitches and expression maps.
args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 4L) {
  stop("Usage: Rscript trajectory_GeneSwitches.R RNA_RDS CLUSTER_RDS FA_COORDINATES_CSV OUTPUT_DIR",
       call. = FALSE)
}
out <- args[[4L]]
outputs <- file.path(out, c(
  "clusters_trajectory.pdf", "clusters_pseudotime.pdf",
  "GeneSwitches_3_5_LEF1_RORA.pdf", "GeneSwitches_5_0_LEF1_RORA.pdf",
  "expressiom_LEF1.pdf", "expressiom_RORA.pdf"
))
if (any(file.exists(outputs))) stop("Output PDF already exists. Choose another directory.")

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

# The reference analysis uses the supplied coordinates and original cluster labels.
# RNA normalization operates per cell, so only the selected columns are needed.
sce_sub <- CreateSeuratObject(counts = rna[, keep, drop = FALSE], assay = "RNA")
sce_sub <- NormalizeData(sce_sub, verbose = FALSE)
sce_sub$seurat_clusters <- setNames(factor(cluster$V1[keep]), cells[keep])
Idents(sce_sub) <- "seurat_clusters"
cl <- Idents(sce_sub)[rownames(rd)]
stopifnot(identical(colnames(sce_sub), rownames(rd)), !anyNA(cl),
          identical(names(cl), rownames(rd)))
expr <- GetAssayData(sce_sub, assay = "RNA", layer = "data")
if (!all(c("LEF1", "RORA") %in% rownames(expr))) stop("Expected LEF1 and RORA in RNA.")

suppressPackageStartupMessages({
  library(slingshot)
  library(SingleCellExperiment)
  library(GeneSwitches)
})
if (!requireNamespace("fields", quietly = TRUE)) stop("Install fields for the color bars.")
if (!dir.exists(out) && !dir.create(out, recursive = TRUE)) stop("Cannot create ", out)

lin <- slingshot(rd, clusterLabels = cl, start.clus = "3")
pseudo_values <- slingPseudotime(lin)
if (ncol(pseudo_values) != 1L) stop("Expected one Slingshot lineage in this example.")
pt <- setNames(pseudo_values[, 1L], rownames(rd))
colors <- c("0" = "#F8766D", "3" = "#00BFC4", "5" = "#C77CFF")

plot_map <- function(path, values, title, by_cluster = FALSE) {
  pdf(path, width = 8, height = 6)
  on.exit(dev.off())
  if (by_cluster) {
    point_colors <- colors[as.character(values)]
  } else {
    par(mar = c(5.1, 4.1, 4.1, 6.1))
    palette <- viridis(100)
    point_colors <- palette[cut(values, breaks = 100)]
  }
  plot(rd, col = point_colors, pch = 16, asp = 1, cex = 0.5,
       xlab = "UMAP-1", ylab = "UMAP-2", main = title)
  lines(SlingshotDataSet(lin), lwd = 2, col = "black")
  if (by_cluster) {
    legend("topleft", legend = paste("Cluster", names(colors)), col = colors,
           pch = 16, bty = "n", title = "Cell Groups")
  } else {
    # Include zero expression in the legend, as in the color mapping above.
    fields::image.plot(legend.only = TRUE, zlim = range(values, na.rm = TRUE),
                       col = palette, smallplot = c(0.87, 0.90, 0.22, 0.80),
                       axis.args = list(cex.axis = 0.8))
  }
}
plot_map(outputs[1L], cl, "Clusters Trajectory", by_cluster = TRUE)
plot_map(outputs[2L], pt, "Pseudotime")

# Use the same fitted pseudotime for both segments and align expression by cell ID.
switch_timeline <- function(groups, top_all = 30L, top_types = 30L) {
  selected <- names(cl)[cl %in% groups & is.finite(pt)]
  pt_ord <- sort(pt[selected])
  expr_ord <- expr[, names(pt_ord), drop = FALSE]
  keep_genes <- Matrix::rowSums(expr_ord > 0) >= 0.05 * ncol(expr_ord)
  expressed <- as.matrix(expr_ord[keep_genes, , drop = FALSE])
  var_genes <- apply(expressed, 1L, stats::var) > 0
  expr_dyn <- expressed[var_genes, , drop = FALSE]
  stopifnot(identical(colnames(expr_dyn), names(pt_ord)))
  sce_gs <- SingleCellExperiment(assays = list(expdata = expr_dyn))
  sce_p1 <- binarize_exp(sce_gs, ncores = if (.Platform$OS.type == "windows") 1L else 3L)
  sce_p1$Pseudotime <- pt_ord
  sce_p1 <- find_switch_logistic_fastglm(sce_p1, downsample = TRUE, show_warnings = FALSE)
  sg_allgenes <- filter_switchgenes(sce_p1, allgenes = TRUE, topnum = top_all)
  # The two gene types share a single limit of 30 in each segment.
  sg_gtypes <- filter_switchgenes(
    sce_p1, allgenes = FALSE, topnum = top_types, genelists = gs_genelists,
    genetype = c("Surface proteins", "TFs")
  )
  additional <- setdiff(rownames(sg_allgenes), rownames(sg_gtypes))
  sg_vis <- rbind(sg_gtypes, sg_allgenes[additional, , drop = FALSE])
  if (!nrow(sg_vis)) stop("No switch genes for clusters ", paste(groups, collapse = ", "))
  plot_timeline_ggplot(sg_vis, timedata = sce_p1$Pseudotime, txtsize = 3)
}

# The combined timeline is available for inspection without an extra output file.
if (interactive()) print(switch_timeline(c("3", "5", "0"), top_all = 15L, top_types = 20L))
save_timeline <- function(groups, path) {
  p <- switch_timeline(groups)
  pdf(path, width = 8, height = 6)
  on.exit(dev.off())
  print(p)
}
save_timeline(c("3", "5"), outputs[3L])
save_timeline(c("5", "0"), outputs[4L])

for (gene_name in c("LEF1", "RORA")) {
  gene_expr <- as.numeric(expr[gene_name, rownames(rd)])
  plot_map(file.path(out, paste0("expressiom_", gene_name, ".pdf")),
           gene_expr, paste(gene_name, "Expression Map"))
}
