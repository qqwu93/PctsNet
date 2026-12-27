#!/usr/bin/env Rscript
# GO Biological Process enrichment of the PBMC 10K marker genes.
args <- commandArgs(trailingOnly = TRUE)
if (length(args) == 0L) args <- c("markers.RDS", "GO_enrichment.pdf")
if (length(args) != 2L) {
  stop("Usage: Rscript GO_enrichment.R MARKERS_RDS OUTPUT_PDF", call. = FALSE)
}
output <- args[[2L]]
if (file.exists(output)) stop("Output already exists: ", output)

suppressPackageStartupMessages({
  library(clusterProfiler)
  library(org.Hs.eg.db)
  library(dplyr)
  library(tidyr)
  library(pheatmap)
  library(ggplot2)
})

markers <- readRDS(args[[1L]])
if (!is.data.frame(markers) || !all(c("gene", "cluster") %in% names(markers))) {
  stop("The marker table must contain gene and cluster columns.")
}
clusters <- unique(as.character(markers$cluster))
go_list <- list()
for (cl in clusters) {
  # Use all marker genes for this cluster before selecting heatmap features.
  genes <- markers %>%
    dplyr::filter(cluster == cl) %>%
    dplyr::pull(gene)
  genes_entrez <- clusterProfiler::bitr(
    genes, fromType = "SYMBOL", toType = "ENTREZID", OrgDb = org.Hs.eg.db
  )
  ego <- clusterProfiler::enrichGO(
    gene = genes_entrez$ENTREZID, OrgDb = org.Hs.eg.db,
    keyType = "ENTREZID", ont = "BP", pvalueCutoff = 0.05, qvalueCutoff = 0.2
  )
  if (is.null(ego) || !nrow(ego@result)) stop("No GO terms for cluster ", cl)
  # Preserve the original analysis: rank the full result table by adjusted P value.
  ego@result$cluster <- cl
  go_list[[cl]] <- ego@result
}

go_all <- dplyr::bind_rows(go_list)
top_pathways <- go_all %>%
  dplyr::group_by(cluster) %>%
  dplyr::arrange(p.adjust) %>%
  dplyr::slice_head(n = 20) %>%
  dplyr::pull(Description) %>%
  unique()
mat <- go_all %>%
  dplyr::filter(Description %in% top_pathways) %>%
  dplyr::mutate(score = -log10(p.adjust)) %>%
  dplyr::select(Description, cluster, score) %>%
  tidyr::pivot_wider(names_from = cluster, values_from = score, values_fill = 0)

df <- as.data.frame(mat)
rownames(df) <- df$Description
df$Description <- NULL
# The reference PDF shows clusters 3, 5 and 0 from left to right.
col_order <- if (setequal(names(df), c("3", "5", "0"))) c("3", "5", "0") else names(df)

if (!dir.exists(dirname(output)) && !dir.create(dirname(output), recursive = TRUE)) {
  stop("Cannot create the output directory: ", dirname(output))
}
# Compute the original row dendrogram without writing an intermediate figure.
grDevices::pdf(NULL)
tryCatch({
  p <- pheatmap::pheatmap(
    df, cluster_cols = TRUE, cluster_rows = TRUE, scale = "row",
    color = colorRampPalette(c("blue", "white", "red"))(100), silent = TRUE
  )
  df_reordered <- df[p$tree_row$order, col_order, drop = FALSE]
  p2 <- pheatmap::pheatmap(
    df_reordered, cluster_rows = FALSE, cluster_cols = FALSE, scale = "row",
    color = colorRampPalette(c("blue", "white", "indianred"))(100),
    cellwidth = 30, cellheight = 8, border_color = NA, silent = TRUE
  )
  ggplot2::ggsave(output, plot = p2$gtable, device = "pdf",
                  width = 18, height = 14, units = "in")
}, finally = invisible(grDevices::dev.off()))
