#!/usr/bin/env Rscript
# Figure 4. UMAP of the precomputed tamoxifen-resistant breast cancer results.
args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 4L) {
  stop("Usage: Rscript umap.R ATAC_FILTER_RDS EMBEDDING_CSV CLUSTER_CSV OUTPUT_PDF",
       call. = FALSE)
}
output <- args[[4L]]
if (file.exists(output)) stop("Output already exists: ", output)

suppressPackageStartupMessages({
  library(Matrix)
  library(Seurat)
  library(ggplot2)
})

read_atac <- function(path) {
  if (file.exists(path)) return(readRDS(path))

  # The four files in data/cancer are consecutive bytes of the original RDS.
  parts <- sprintf("%s.%03d", path, 1:4)
  missing <- parts[!file.exists(parts)]
  if (length(missing)) stop("Missing ATAC file parts: ", paste(missing, collapse = ", "))
  tmp <- tempfile(fileext = ".RDS")
  on.exit(unlink(tmp), add = TRUE)
  if (!file.create(tmp)) stop("Cannot create a temporary file for the ATAC matrix.")
  for (part in parts) {
    if (!file.append(tmp, part)) stop("Cannot append ", part)
  }
  expected <- "fb0637bf3fcaff5e42351b0740c4bd60027b98f72016df7667cae31752523447"
  if (digest::digest(tmp, algo = "sha256", file = TRUE) != expected) {
    stop("ATAC matrix checksum mismatch. Check the four files in data/cancer.")
  }
  readRDS(tmp)
}

counts <- read_atac(args[[1L]])
embedding <- as.matrix(read.csv(args[[2L]], header = FALSE))
cluster <- read.csv(args[[3L]], header = TRUE)

# Both CSV files use the original cell order and have no barcode column.
cells <- colnames(counts)
if (is.null(cells) || anyNA(cells) || any(!nzchar(cells)) || anyDuplicated(cells)) {
  stop("The ATAC matrix must have unique, nonempty cell IDs.")
}
if (nrow(embedding) != length(cells) || nrow(cluster) != length(cells)) {
  stop("Each CSV must have one row per cell in ATAC matrix column order.")
}
if (!is.numeric(embedding) || any(!is.finite(embedding))) {
  stop("Expected a headerless embedding CSV with finite numeric values.")
}
if (!identical(names(cluster), "cluster") || anyNA(cluster$cluster) ||
    any(!nzchar(trimws(as.character(cluster$cluster))))) {
  stop("Expected a single column named cluster with one label per cell.")
}

tumor <- CreateSeuratObject(counts = counts)
rownames(embedding) <- cells
colnames(embedding) <- paste0("CUST_", seq_len(ncol(embedding)))
tumor[["custom"]] <- CreateDimReducObject(
  embeddings = embedding, key = "CUST_", assay = DefaultAssay(tumor)
)
tumor <- RunUMAP(tumor, reduction = "custom", dims = seq_len(ncol(embedding)), seed.use = 123)
tumor$cluster <- as.factor(cluster$cluster)
Idents(tumor) <- tumor$cluster
p <- DimPlot(tumor, reduction = "umap", label = TRUE, repel = TRUE) +
  ggtitle("UMAP colored by clusters")

if (!dir.exists(dirname(output)) && !dir.create(dirname(output), recursive = TRUE)) {
  stop("Cannot create the output directory: ", dirname(output))
}
pdf(output, width = 7, height = 7)
tryCatch(print(p), finally = dev.off())
