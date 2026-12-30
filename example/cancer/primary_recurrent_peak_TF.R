#!/usr/bin/env Rscript
# Figure 4g. Match differential peaks to TFs and export the two ranked TF lists.
args <- commandArgs(trailingOnly = TRUE)
if (!length(args) %in% c(5L, 7L)) {
  stop(paste("Usage: Rscript primary_recurrent_peak_TF.R PRIMARY_PEAKS_RDS",
             "RECURRENT_PEAKS_RDS MOTIF_TF_RDS PEAK_MOTIF_RDS OUTPUT_DIR",
             "[CLUSTER_PT_RDS CLUSTER_RT_RDS]"), call. = FALSE)
}

suppressPackageStartupMessages(library(ggplot2))
motif_TF_predict <- readRDS(args[3L])
peak_motif_have <- readRDS(args[4L])
out <- args[5L]
if (!is.list(motif_TF_predict) || is.null(names(motif_TF_predict)) ||
    anyDuplicated(names(motif_TF_predict)) ||
    !all(vapply(motif_TF_predict, is.character, logical(1L)))) {
  stop("Expected a named list of TF vectors indexed by motif ID.")
}
if (!is.data.frame(peak_motif_have) ||
    !all(c("combined", "motifs") %in% names(peak_motif_have)) ||
    !is.list(peak_motif_have$motifs) || anyDuplicated(peak_motif_have$combined)) {
  stop("Expected one row per peak with 'combined' and 'motifs' columns.")
}
motif_TF_predict <- lapply(motif_TF_predict, unique)
if (!dir.exists(out) && !dir.create(out, recursive = TRUE)) stop("Cannot create ", out)

match_tfs <- function(peaks) {
  by_peak <- lapply(peaks$motifs, function(ids) {
    tfs <- unlist(motif_TF_predict[as.character(ids)], use.names = FALSE)
    unique(tfs[!is.na(tfs) & nzchar(tfs)])
  })
  peaks$TF <- I(by_peak)
  peaks
}

annotate_tfs <- function(peaks, path) {
  annotation <- readRDS(path)
  ids <- paste0(annotation$seqnames, ":", annotation$start, "-", annotation$end)
  rows <- match(peaks$combined, ids)
  if (anyNA(rows) || anyDuplicated(ids)) stop("Inconsistent peak annotations in ", path)
  fields <- c("annotation", "geneChr", "geneStart", "geneEnd", "geneId",
              "transcriptId", "distanceToTSS", "ENSEMBL", "SYMBOL", "GENENAME")
  cbind(peaks, annotation[rows, fields, drop = FALSE])
}

rank_tfs <- function(peaks) {
  # Use the original Figure 4g counting rule and resolve ties consistently across locales.
  tokens <- unlist(strsplit(as.character(peaks$TF), ",\\s*"), use.names = FALSE)
  tf_df <- as.data.frame(table(tokens))
  names(tf_df) <- c("TF", "Count")
  tf_df$Percentage <- tf_df$Count / nrow(peaks)
  labels <- as.character(tf_df$TF)
  idx <- order(-tf_df$Percentage, tolower(labels), labels, method = "radix")
  top20_tf <- head(tf_df[idx, ], 20L)
  selected <- gsub('"', '', as.character(top20_tf$TF), fixed = TRUE)
  if (length(selected) != 20L || anyDuplicated(selected) ||
      !all(selected %in% unlist(peaks$TF, use.names = FALSE))) {
    stop("Could not recover 20 distinct Figure 4g TF labels from these inputs.")
  }
  top20_tf
}

plot_tfs <- function(top, group) {
  p <- ggplot(top, aes(x = reorder(TF, -Percentage), y = Percentage)) +
    geom_col(fill = "steelblue", width = 0.7) +
    geom_text(aes(label = scales::percent(Percentage, accuracy = 0.1)), size = 3.5) +
    scale_y_continuous(labels = scales::percent) +
    labs(title = paste("Top 20 TFs in", group, "differential peaks"),
         x = "Transcription factor (TF)", y = "Proportion of peaks (%)") +
    theme_minimal() +
    theme(axis.text.x = element_text(angle = 45, hjust = 1))
  ggsave(file.path(out, paste0("probability_TF_in_", group, ".pdf")),
         plot = p, width = 10, height = 6)
}

# The original peak-pair tables come from the PT and RT prediction networks.
# Their construction is independent of the selection of TF labels.
filter_network <- function(path, peaks) {
  networks <- readRDS(path)
  if (!is.list(networks) || !length(networks) || is.data.frame(networks)) {
    stop("Expected a list of peak-pair tables in ", path)
  }
  filtered <- lapply(networks, function(d) {
    if (!all(c("Peak1", "Peak2", "Interaction") %in% names(d))) {
      stop("Missing Peak1, Peak2 or Interaction in ", path)
    }
    keep <- (d$Peak1 %in% peaks | d$Peak2 %in% peaks) &
      !is.na(d$Interaction) & d$Interaction > 0.2
    d[keep, , drop = FALSE]
  })
  do.call(rbind, filtered)
}

for (i in 1:2) {
  group <- c("primary", "recurrent")[i]
  peaks <- rownames(readRDS(args[i]))
  matched <- which(peak_motif_have$combined %in% peaks)
  if (!length(matched)) stop("No matching peak coordinates for ", group)
  peak_tf <- match_tfs(peak_motif_have[matched, , drop = FALSE])
  saveRDS(peak_tf, file.path(out, paste0("peak_TF_", group, ".RDS")))
  annotation_path <- file.path(out, paste0("peak_anno_", group, ".RDS"))
  if (file.exists(annotation_path)) {
    peak_tf <- annotate_tfs(peak_tf, annotation_path)
    saveRDS(peak_tf, file.path(out, paste0("peak_TF_annotation_", group, ".RDS")))
  }

  tf_text <- as.character(peak_tf$TF)
  for (tf in c("FOXA1", "Jun")) {
    count <- sum(grepl(tf, tf_text))
    message(group, " ", tf, ": ", count, "/", nrow(peak_tf), " matched peaks")
  }

  top20_tf <- rank_tfs(peak_tf)
  if (group == "recurrent") {
    tf_path <- file.path(out, "recurrent_top20_tf.RDS")
    saveRDS(top20_tf, tf_path)
    message("Saved the recurrent TF table for recurrent_genes.R to ", tf_path)

    fox_members <- c("FOXN3", "FOXF2", "Foxo1", "Foxo3", "FOXD1",
                     "FOXO6", "FOXA1", "FOXA2", "FOXA3", "Foxf1")
    fox_matrix <- sapply(fox_members, function(fox) {
      grepl(paste0("\\b", fox, "\\b"), tf_text, ignore.case = TRUE, perl = TRUE)
    })
    peak_tf$FOX_count <- rowSums(fox_matrix)
    core_peaks <- peak_tf[peak_tf$FOX_count == length(fox_members), , drop = FALSE]
    message(nrow(core_peaks), " recurrent peaks match all ", length(fox_members), " FOX factors.")
  }
  plot_tfs(top20_tf, group)
  labels <- gsub('"', '', as.character(top20_tf$TF), fixed = TRUE)
  edges <- data.frame(Source = "Difference Peaks", Target = labels)
  write.table(edges, file.path(out, paste0(group, "_top20_TF.tsv")),
              sep = "\t", row.names = FALSE, quote = FALSE)
  message(group, ": ", length(matched), "/", length(peaks),
          " peaks matched, ", nrow(edges), " TF labels exported.")

  if (length(args) == 7L) {
    pairs <- filter_network(args[5L + i], peak_tf$combined)
    saveRDS(pairs, file.path(out, paste0(group, "_diff_peaks_interaction.RDS")))
  }
}
