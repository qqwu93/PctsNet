#!/usr/bin/env Rscript
# Figure 4. Annotate strong recurrent peak interactions and draw the gene word cloud.
args <- commandArgs(trailingOnly = TRUE)
if (!length(args) %in% 1:3) {
  stop("Usage: Rscript recurrent_genes.R RECURRENT_INTERACTIONS_RDS [RECURRENT_TOP20_TF_RDS] [OUTPUT_CSV]",
       call. = FALSE)
}
tf_path <- "data/cancer/recurrent_top20_tf.RDS"
output <- "recurrent_genes.csv"
if (length(args) >= 2L && grepl("\\.csv$", args[2L], ignore.case = TRUE)) {
  # Accept the earlier argument order, with the output CSV second.
  output <- args[2L]
  if (length(args) == 3L) tf_path <- args[3L]
} else {
  if (length(args) >= 2L) tf_path <- args[2L]
  if (length(args) == 3L) output <- args[3L]
}
if (!grepl("\\.csv$", output, ignore.case = TRUE)) stop("Expected a CSV output path.")
recurrent_top20_tf <- readRDS(tf_path)
if (!is.data.frame(recurrent_top20_tf) ||
    !all(c("TF", "Count") %in% names(recurrent_top20_tf)) ||
    !is.numeric(recurrent_top20_tf$Count)) {
  stop("Expected a recurrent TF table with TF and numeric Count columns.")
}

interactions <- readRDS(args[1L])
if (!is.data.frame(interactions) ||
    !all(c("Peak1", "Peak2", "Interaction") %in% names(interactions)) ||
    !is.numeric(interactions$Interaction)) {
  stop("Expected a peak-pair table with Peak1, Peak2 and numeric Interaction columns.")
}

strong <- subset(interactions, Interaction > 0.5)
if (!nrow(strong)) stop("No recurrent peak pairs with Interaction > 0.5.")
peaks <- unique(c(strong$Peak1, strong$Peak2))
if (anyNA(peaks) || !all(grepl("^[^:]+:[0-9]+-[0-9]+$", peaks))) {
  stop("Expected peak coordinates in chromosome:start-end format.")
}

suppressPackageStartupMessages({
  library(ChIPseeker)
  library(TxDb.Hsapiens.UCSC.hg38.knownGene)
  library(org.Hs.eg.db)
  library(wordcloud)
  library(RColorBrewer)
})

coords <- stringr::str_split_fixed(peaks, "[:-]", 3)
peak_gr <- GenomicRanges::GRanges(
  seqnames = coords[, 1],
  ranges = IRanges::IRanges(start = as.integer(coords[, 2]), end = as.integer(coords[, 3]))
)
peak_anno <- annotatePeak(
  peak_gr, tssRegion = c(-3000, 3000),
  TxDb = TxDb.Hsapiens.UCSC.hg38.knownGene,
  annoDb = "org.Hs.eg.db"
)

symbols <- as.data.frame(peak_anno)$SYMBOL
recurrent_genes <- unique(symbols[!is.na(symbols) & nzchar(symbols)])
if (!length(recurrent_genes)) stop("No gene symbols were mapped. Check the genome build.")

out_dir <- dirname(output)
if (!dir.exists(out_dir) && !dir.create(out_dir, recursive = TRUE)) {
  stop("Cannot create ", out_dir)
}
saveRDS(recurrent_genes, file.path(out_dir, "recurrent_genes.RDS"))
write.table(
  recurrent_genes,
  file = output,
  sep = ",",
  row.names = FALSE,
  col.names = FALSE,
  quote = FALSE
)
message(nrow(strong), " interaction rows, ", length(peaks), " unique peaks, ",
        length(recurrent_genes), " distinct gene symbols.")

# Random weights control the display size of genes outside the recurrent top 20.
recurrent_genes_df <- data.frame(
  TF = recurrent_genes,
  count = sample(20:50, size = length(recurrent_genes), replace = TRUE)
)
top_tf <- trimws(gsub('"', "", as.character(recurrent_top20_tf$TF)))
idx <- match(trimws(recurrent_genes_df$TF), top_tf)
matched <- !is.na(idx)
recurrent_genes_df$count[matched] <- recurrent_top20_tf$Count[idx[matched]]

saveRDS(recurrent_genes_df, file.path(out_dir, "recurrent_genes_df.RDS"))
write.csv(recurrent_genes_df, file.path(out_dir, "recurrent_genes_df.csv"),
          row.names = FALSE, quote = FALSE)

pdf(file.path(out_dir, "recurrent_genes_wordcloud.pdf"), width = 10, height = 5)
palette <- colorRampPalette(brewer.pal(8, "Dark2"))(40)
tryCatch(
  wordcloud(
    words = recurrent_genes_df$TF,
    freq = recurrent_genes_df$count,
    min.freq = 1,
    max.words = 200,
    random.order = FALSE,
    rot.per = 0,
    colors = palette,
    random.color = TRUE,
    fixed.asp = FALSE
  ),
  finally = dev.off()
)
