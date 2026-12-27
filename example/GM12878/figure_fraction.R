#!/usr/bin/env Rscript
# Reference-side coverage of matched PCHi-C contacts by the predicted network.
script <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1L])
source(file.path(dirname(normalizePath(script)), "pchic_bins.R"))
suppressPackageStartupMessages(library(ggplot2))
args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 1L) stop("Usage: figure_fraction.R OUTPUT_DIR")
root <- args[1L]
dest <- file.path(root, "fraction_odd")
input <- file.path(root, "interaction_pearson_PCHIC_matched1000_PctsNet.RDS")
if (!file.exists(input)) stop("Run fraction2.R first.")
pdfs <- file.path(dest, paste0("fraction_PCHIC_", c(5, 8, 11, 20), ".pdf"))
report <- file.path(dest, "fraction_by_distance.tsv")
if (any(file.exists(c(pdfs, report)))) stop("Coverage outputs already exist.")
ref <- readRDS(input)
if (!all(c("Interaction", "distance", "in_PctsNet1000_1000_1000") %in% names(ref)) ||
    !is.logical(ref$in_PctsNet1000_1000_1000) || anyNA(ref$in_PctsNet1000_1000_1000) ||
    any(!is.finite(ref$Interaction))) stop("Invalid PCHi-C coverage table.")

groups <- c("score <= 7", "7 < score <= 10", "10 < score <= 20", "score > 20")
score <- cut(ref$Interaction, c(-Inf, 7, 10, 20, Inf), labels = groups, right = TRUE)
estimates <- lapply(seq_along(groups), function(i) {
  selected <- score == groups[i]
  total <- bin_counts(ref$distance[selected])
  covered <- bin_counts(ref$distance[selected & ref$in_PctsNet1000_1000_1000])
  data.frame(score_group = groups[i], distance_bin = factor(bin_labels, levels = bin_labels),
             total, covered, fraction = ifelse(total > 0, covered / total, NA_real_))
})

if (!dir.exists(dest) && !dir.create(dest, recursive = TRUE)) stop("Cannot create ", dest)
for (i in seq_along(groups)) {
  tab <- estimates[[i]]
  tab$segment <- cumsum(is.na(tab$fraction))
  plot <- ggplot(tab, aes(distance_bin, fraction, group = segment)) +
    geom_line(linewidth = 1, colour = "#E97A6F", na.rm = TRUE) +
    geom_point(size = 2.4, colour = "#E97A6F", na.rm = TRUE) +
    scale_x_discrete(drop = FALSE) +
    scale_y_continuous(limits = c(0, 1), labels = function(x) paste0(round(100 * x), "%")) +
    labs(title = paste("PctsNet | PCHi-C", groups[i]),
         x = "Distance bin upper bound (kb)", y = "Fraction of PCHi-C contacts recovered",
         caption = "The denominator is the number of eligible PCHi-C contacts in each bin.") +
    theme_classic(base_size = 12) +
    theme(axis.text.x = element_text(angle = 45, hjust = 1))
  ggsave(pdfs[i], plot = plot, width = 8, height = 5, units = "in", useDingbats = FALSE)
}
write.table(do.call(rbind, estimates), report, sep = "\t", row.names = FALSE, quote = FALSE)
