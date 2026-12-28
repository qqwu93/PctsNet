#!/usr/bin/env Rscript
# Figure 4. Differential chromatin accessibility in breast cancer cluster 5.
args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 3L) {
  stop("Usage: Rscript differ_peaks.R ATAC_FILTER_RDS CLUSTER_CSV OUTPUT_DIR",
       call. = FALSE)
}
script <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1L])
source(file.path(dirname(script), "read_atac.R"))
out <- args[[3L]]
if (!dir.exists(out) && !dir.create(out, recursive = TRUE)) stop("Cannot create ", out)

suppressPackageStartupMessages({
  library(Matrix)
  library(edgeR)
  library(ggplot2)
})

# The cluster CSV follows ATAC column order. Each sample contributes one
# pseudobulk count vector, calculated from its cells in cluster 5 only.
pseudobulk <- function(matrix_path, cluster_path) {
  counts <- read_atac(matrix_path)
  labels <- read.csv(cluster_path, header = TRUE)
  cells <- colnames(counts)
  peaks <- rownames(counts)
  if (is.null(cells) || anyNA(cells) || anyDuplicated(cells) ||
      is.null(peaks) || anyNA(peaks) || anyDuplicated(peaks)) {
    stop("The ATAC matrix must have unique cell and peak IDs.")
  }
  if (!identical(names(labels), "cluster") || nrow(labels) != ncol(counts) ||
      anyNA(labels$cluster)) {
    stop("Expected a single cluster column in ATAC matrix column order.")
  }
  selected <- labels$cluster == 5
  sample_id <- sub("_.*", "", cells[selected])
  samples <- unique(sample_id)
  if (!setequal(samples, c("PT1", "PT2", "PT3", "RT1", "RT2", "RT3"))) {
    stop("Expected cluster 5 cells from PT1, PT2, PT3, RT1, RT2 and RT3.")
  }
  selected_counts <- counts[, selected, drop = FALSE]
  bulk <- vapply(samples, function(s) {
    Matrix::rowSums(selected_counts[, sample_id == s, drop = FALSE])
  }, numeric(nrow(counts)))
  dimnames(bulk) <- list(peaks, samples)
  message("Cluster 5 cells per sample: ",
          paste(samples, as.integer(table(factor(sample_id, levels = samples))), collapse = ", "))
  bulk
}

bulk <- pseudobulk(args[[1L]], args[[2L]])
# With Primary as the reference, positive logFC means higher accessibility in RT.
group <- factor(ifelse(startsWith(colnames(bulk), "PT"), "Primary", "Recurrent"),
                levels = c("Primary", "Recurrent"))
design <- model.matrix(~ group)
y <- DGEList(counts = bulk, group = group)
y <- calcNormFactors(y)
y <- estimateDisp(y, design)
fit <- glmQLFit(y, design)
res <- glmQLFTest(fit, coef = 2)
dar <- topTags(res, n = Inf)$table

primary <- which(dar$FDR < 0.05 & dar$logFC < -1)
recurrent <- which(dar$FDR < 0.05 & dar$logFC > 1)
primary_peaks <- dar[primary, , drop = FALSE]
recurrent_peaks <- dar[recurrent, , drop = FALSE]
saveRDS(primary_peaks, file.path(out, "cluster5_primary_peaks.RDS"))
saveRDS(recurrent_peaks, file.path(out, "cluster5_recurrent_peaks.RDS"))
message("Primary-enriched peaks: ", nrow(primary_peaks),
        ". Recurrent-enriched peaks: ", nrow(recurrent_peaks), ".")

dar$significant <- "Not sig"
dar$significant[primary] <- "Primary-enriched"
dar$significant[recurrent] <- "Recurrent-enriched"
volcano <- ggplot(dar, aes(x = logFC, y = -log10(FDR), color = significant)) +
  geom_point(alpha = 0.6) +
  scale_color_manual(values = c("Primary-enriched" = "blue",
                                "Recurrent-enriched" = "red", "Not sig" = "grey")) +
  theme_classic() +
  xlab("log2 Fold Change") + ylab("-log10 FDR") +
  ggtitle("Cluster 5 DAR Volcano Plot")
ggsave(file.path(out, "cluster5_volcano.pdf"), plot = volcano, width = 10, height = 6)

# Use the hg38 annotation and the same transcription start site window for both groups.
suppressPackageStartupMessages({
  library(ChIPseeker)
  library(TxDb.Hsapiens.UCSC.hg38.knownGene)
  library(org.Hs.eg.db)
})
annotate_group <- function(peaks) {
  if (!nrow(peaks)) stop("ChIPseeker requires at least one peak in each group.")
  ids <- rownames(peaks)
  if (!all(grepl("^[^:]+:[0-9]+-[0-9]+$", ids))) {
    stop("Expected peak coordinates in chr:start-end format.")
  }
  gr <- GenomicRanges::GRanges(
    seqnames = sub(":.*", "", ids),
    ranges = IRanges::IRanges(start = as.integer(sub("^.*:([0-9]+)-.*$", "\\1", ids)),
                              end = as.integer(sub("^.*-", "", ids)))
  )
  ChIPseeker::annotatePeak(gr, tssRegion = c(-3000, 3000),
                           TxDb = TxDb.Hsapiens.UCSC.hg38.knownGene,
                           annoDb = "org.Hs.eg.db")
}
anno_list <- list(Primary = annotate_group(primary_peaks),
                  Recurrent = annotate_group(recurrent_peaks))
feature_plot <- ChIPseeker::plotAnnoBar(anno_list)
# ChIPseeker reverses the legend. Keep promoter bins in distance order
# even when the local sort order places "<=" after numeric labels.
features <- feature_plot$data$Feature
promoters <- c("Promoter (<=1kb)", "Promoter (1-2kb)", "Promoter (2-3kb)")
legend_order <- rev(levels(features))
if (all(promoters %in% legend_order)) {
  legend_order[legend_order %in% promoters] <- promoters
  feature_plot$data$Feature <- factor(features, levels = rev(legend_order))
}
ggsave(file.path(out, "ChIPseeker_Annotation_Results1.pdf"),
       plot = feature_plot, width = 8, height = 10)
ggsave(file.path(out, "ChIPseeker_Annotation_Results2.pdf"),
       plot = ChIPseeker::plotDistToTSS(anno_list), width = 8, height = 10)
