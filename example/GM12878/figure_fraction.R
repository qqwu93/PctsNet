#!/usr/bin/env Rscript
# Reference-side coverage of matched PCHi-C contacts by the predicted network.
script <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1L])
source(file.path(dirname(normalizePath(script)), "pchic_bins.R"))
suppressPackageStartupMessages({
  library(dplyr)
  library(ggplot2)
})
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
    !is.logical(ref$in_PctsNet1000_1000_1000) ||
    !is.numeric(ref$Interaction) || !is.numeric(ref$distance)) stop("Invalid PCHi-C coverage table.")

# The four score groups and PDF suffixes follow the GM12878 PCHi-C example.
groups <- c("5-7", "8-10", "11-20", ">20")
summary_df_our <- ref %>%
  mutate(
    score_group = case_when(
      Interaction <= 7 ~ "5-7",
      Interaction <= 10 ~ "8-10",
      Interaction <= 20 ~ "11-20",
      Interaction > 20 ~ ">20"
    ),
    score_group = factor(score_group, levels = groups),
    distance_bin = distance_bin(distance)
  ) %>%
  filter(!is.na(score_group), !is.na(distance_bin)) %>%
  group_by(score_group, distance_bin, .drop = FALSE) %>%
  summarise(
    total = sum(!is.na(in_PctsNet1000_1000_1000)),
    covered = sum(in_PctsNet1000_1000_1000, na.rm = TRUE),
    fraction = if (total > 0) mean(in_PctsNet1000_1000_1000, na.rm = TRUE) else NA_real_,
    .groups = "drop"
  )

if (!dir.exists(dest) && !dir.create(dest, recursive = TRUE)) stop("Cannot create ", dest)
for (i in seq_along(groups)) {
  tab <- summary_df_our %>%
    filter(score_group == groups[i], total > 0) %>%
    mutate(method = "PctsNet")
  plot <- ggplot(tab, aes(x = distance_bin, y = fraction, color = method, group = method)) +
    geom_line(linewidth = 1.2) +
    geom_point(size = 2) +
    scale_color_manual(values = c("PctsNet" = "#E97A6F")) +
    scale_y_continuous(labels = scales::percent_format(accuracy = 1)) +
    labs(x = "Distance between pairs (Kb)",
         y = if (i == 1L) "PC Hi-C in methods" else "PCHIC in methods",
         color = "PCHIC score") +
    theme_minimal() +
    theme(
      panel.grid = element_blank(),
      axis.line = element_line(color = "black"),
      axis.ticks = element_line(color = "black"),
      axis.text.x = element_text(angle = 45, hjust = 1)
    )
  ggsave(pdfs[i], plot = plot, width = 8, height = 5, units = "in", useDingbats = FALSE)
}
write.table(summary_df_our, report, sep = "\t", row.names = FALSE, quote = FALSE)
