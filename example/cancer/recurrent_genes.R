#!/usr/bin/env Rscript
# Figure 4. Annotate both ends of recurrent tumor peak interactions in hg38.
args <- commandArgs(trailingOnly = TRUE)
if (!length(args) %in% 1:2) {
  stop("Usage: Rscript recurrent_genes.R RECURRENT_INTERACTIONS_RDS [OUTPUT_CSV]",
       call. = FALSE)
}
output <- if (length(args) == 2L) args[2L] else "recurrent_genes.csv"
if (!grepl("\\.csv$", output, ignore.case = TRUE)) stop("Expected a CSV output path.")

interactions <- readRDS(args[1L])
if (!is.data.frame(interactions) || !all(c("Peak1", "Peak2") %in% names(interactions))) {
  stop("Expected a table with Peak1 and Peak2 columns.")
}

# A peak may occur in either column and in multiple interactions.
peaks <- unique(c(as.character(interactions$Peak1), as.character(interactions$Peak2)))
if (!length(peaks) || anyNA(peaks) ||
    !all(grepl("^[^:]+:[0-9]+-[0-9]+$", peaks))) {
  stop("Expected nonempty peak coordinates in chromosome:start-end format.")
}
starts <- as.integer(sub("^.*:([0-9]+)-.*$", "\\1", peaks))
ends <- as.integer(sub("^.*-", "", peaks))
if (anyNA(starts) || anyNA(ends) || any(starts < 1L | ends < starts)) {
  stop("Invalid genomic coordinates in the interaction table.")
}

suppressPackageStartupMessages({
  library(ChIPseeker)
  library(TxDb.Hsapiens.UCSC.hg38.knownGene)
  library(org.Hs.eg.db)
})

peak_ranges <- GenomicRanges::GRanges(
  seqnames = sub(":.*", "", peaks),
  ranges = IRanges::IRanges(start = starts, end = ends)
)
annotations <- ChIPseeker::annotatePeak(
  peak_ranges,
  tssRegion = c(-3000, 3000),
  TxDb = TxDb.Hsapiens.UCSC.hg38.knownGene,
  annoDb = "org.Hs.eg.db"
)

symbols <- as.character(as.data.frame(annotations)$SYMBOL)
recurrent_genes <- unique(symbols[!is.na(symbols) & nzchar(symbols)])
if (!length(recurrent_genes)) stop("No gene symbols were mapped. Check the genome build.")

out_dir <- dirname(output)
if (!dir.exists(out_dir) && !dir.create(out_dir, recursive = TRUE)) {
  stop("Cannot create ", out_dir)
}
write.csv(data.frame(SYMBOL = recurrent_genes), output, row.names = FALSE)
message(length(peaks), " unique peaks mapped to ", length(recurrent_genes),
        " distinct gene symbols. Saved ", output)
