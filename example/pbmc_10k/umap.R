#!/usr/bin/env Rscript
# Figure 5: plot PBMC 10K cell embeddings with the supplied cluster labels.
args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 4L) {
  stop("Usage: Rscript umap.R RNA_FILTER_RDS EMBEDDING_CSV CLUSTERS_CSV OUTPUT_PDF",
       call. = FALSE)
}
output <- args[[4L]]
if (file.exists(output)) stop("Output already exists: ", output)

suppressPackageStartupMessages({
  library(Matrix)
  library(Seurat)
  library(ggplot2)
})

rna <- readRDS(args[[1L]])
embedding <- as.matrix(read.csv(args[[2L]], header = FALSE))
cluster <- read.csv(args[[3L]], header = TRUE)

# Both CSVs follow the column order of the RNA matrix and contain no cell IDs.
cells <- colnames(rna)
if (is.null(cells) || anyNA(cells) || any(!nzchar(cells)) || anyDuplicated(cells)) {
  stop("The RNA matrix must have unique, nonempty cell IDs.")
}
if (nrow(embedding) != length(cells) || nrow(cluster) != length(cells)) {
  stop("Each CSV must have one row per cell in RNA matrix column order.")
}
if (!is.numeric(embedding) || any(!is.finite(embedding))) {
  stop("The embedding must be a headerless CSV of finite numeric values.")
}
# The shared file uses x. The original cluster export used X0.
if (ncol(cluster) != 1L || !names(cluster)[1L] %in% c("x", "X0")) {
  stop("Expected a single cluster column named x or X0.")
}
labels <- cluster[[1L]]
if (anyNA(labels) || any(!nzchar(trimws(as.character(labels))))) {
  stop("Missing cluster label.")
}

pbmc <- CreateSeuratObject(counts = rna)
rownames(embedding) <- cells
colnames(embedding) <- paste0("CUST_", seq_len(ncol(embedding)))
pbmc[["custom"]] <- CreateDimReducObject(
  embeddings = embedding,
  key = "CUST_",
  assay = DefaultAssay(pbmc)
)
pbmc <- RunUMAP(pbmc, reduction = "custom",
                dims = seq_len(ncol(embedding)), seed.use = 123)
pbmc$cluster <- as.factor(labels)
Idents(pbmc) <- pbmc$cluster
p <- DimPlot(pbmc, reduction = "umap", label = TRUE, repel = TRUE) +
  ggtitle("UMAP colored by clusters")

if (!dir.exists(dirname(output)) && !dir.create(dirname(output), recursive = TRUE)) {
  stop("Cannot create the output directory: ", dirname(output))
}
pdf(output, width = 7, height = 7)
tryCatch(print(p), finally = dev.off())
