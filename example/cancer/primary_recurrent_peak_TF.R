#!/usr/bin/env Rscript
# Reproduce the two TF label sets used in the Cytoscape panels of Figure 4g.
args <- commandArgs(trailingOnly = TRUE)
if (!length(args) %in% c(5L, 7L)) {
  stop(paste("Usage: Rscript primary_recurrent_peak_TF.R PRIMARY_PEAKS_RDS",
             "RECURRENT_PEAKS_RDS MOTIF_TF_RDS PEAK_MOTIF_RDS OUTPUT_DIR",
             "[CLUSTER_PT_RDS CLUSTER_RT_RDS]"), call. = FALSE)
}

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

figure_labels <- function(motifs) {
  by_peak <- lapply(motifs, function(ids) {
    tfs <- unlist(motif_TF_predict[as.character(ids)], use.names = FALSE)
    unique(tfs[!is.na(tfs) & nzchar(tfs)])
  })

  # Preserve the original Figure 4g script's list-to-text conversion and
  # ordering to reproduce its labels. Export only the labels for Cytoscape.
  tokens <- unlist(strsplit(as.character(I(by_peak)), ",\\s*"), use.names = FALSE)
  counts <- table(tokens)
  labels <- names(counts)
  idx <- order(-as.integer(counts), tolower(labels), labels, method = "radix")
  selected <- gsub('"', '', head(labels[idx], 20L), fixed = TRUE)
  if (length(selected) != 20L || anyDuplicated(selected) ||
      !all(selected %in% unlist(by_peak, use.names = FALSE))) {
    stop("Could not recover 20 distinct Figure 4g TF labels from these inputs.")
  }
  selected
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
  labels <- figure_labels(peak_motif_have$motifs[matched])
  edges <- data.frame(Source = "Difference Peaks", Target = labels)
  write.table(edges, file.path(out, paste0(group, "_top20_TF.tsv")),
              sep = "\t", row.names = FALSE, quote = FALSE)
  message(group, ": ", length(matched), "/", length(peaks),
          " peaks matched, ", nrow(edges), " TF labels exported.")

  if (length(args) == 7L) {
    pairs <- filter_network(args[5L + i], peak_motif_have$combined[matched])
    saveRDS(pairs, file.path(out, paste0(group, "_diff_peaks_interaction.RDS")))
  }
}
