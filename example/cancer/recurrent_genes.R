#!/usr/bin/env Rscript
# Figure 4. Annotate both ends of strong recurrent tumor peak interactions.
args <- commandArgs(trailingOnly = TRUE)
if (!length(args) %in% 1:2) {
  stop("Usage: Rscript recurrent_genes.R RECURRENT_INTERACTIONS_RDS [OUTPUT_CSV]",
       call. = FALSE)
}
output <- if (length(args) == 2L) args[2L] else "recurrent_genes.csv"
if (!grepl("\\.csv$", output, ignore.case = TRUE)) stop("Expected a CSV output path.")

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
