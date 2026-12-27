#!/usr/bin/env Rscript
# PCHi-C support odds for positive predictions versus the same-chromosome
# background, stratified by Pearson score and genomic distance.
script <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1L])
source(file.path(dirname(normalizePath(script)), "pchic_bins.R"))
suppressPackageStartupMessages(library(ggplot2))
args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 1L) stop("Usage: figure_odd.R OUTPUT_DIR")
root <- args[1L]
dest <- file.path(root, "fraction_odd")
pred_file <- file.path(root, "interaction_pearson_dt_matched_interaction.RDS")
bg_file <- file.path(root, "background_by_distance.tsv")
if (!all(file.exists(c(pred_file, bg_file)))) stop("Run odd2.R first.")
pdfs <- file.path(dest, paste0("odd_PCHIC_", 1:3, ".pdf"))
report <- file.path(dest, "odds_by_distance.tsv")
if (any(file.exists(c(pdfs, report)))) stop("Odds ratio outputs already exist.")
pred <- readRDS(pred_file)
bg <- read.delim(bg_file, colClasses = c(distance_bin = "character"))
if (!identical(bg$distance_bin, bin_labels) ||
    anyNA(bg) || any(bg$supported < 0 | bg$unsupported < 0)) stop("Invalid background counts.")
if (!all(c("Interaction", "distance", "in_PCHIC1000") %in% names(pred)) ||
    !is.logical(pred$in_PCHIC1000) || anyNA(pred$in_PCHIC1000) ||
    any(!is.finite(pred$Interaction) | pred$Interaction <= 0)) stop("Invalid prediction table.")

groups <- c("0 < r < 0.1", "0.1 <= r < 0.2", "r >= 0.2")
score <- cut(pred$Interaction, c(0, 0.1, 0.2, Inf), right = FALSE, labels = groups)
hit <- pred$in_PCHIC1000
estimates <- lapply(seq_along(groups), function(i) {
  selected <- score == groups[i]
  # Each unordered pair contributes to exactly one cell of the 2 x 2 table.
  A <- bin_counts(pred$distance[selected & hit])
  B <- bin_counts(pred$distance[selected & !hit])
  C <- bg$supported
  D <- bg$unsupported
  valid <- (A + B > 0) & (C + D > 0)
  # Add a half count to each cell for the log odds ratio and its Wald interval.
  log_or <- log(A + 0.5) - log(B + 0.5) - log(C + 0.5) + log(D + 0.5)
  log_or[!valid] <- NA_real_
  se <- sqrt(1/(A + 0.5) + 1/(B + 0.5) + 1/(C + 0.5) + 1/(D + 0.5))
  p <- rep(NA_real_, length(A))
  for (j in which(valid)) {
    counts <- matrix(c(A[j], B[j], C[j], D[j]), nrow = 2, byrow = TRUE)
    if (all(colSums(counts) > 0)) p[j] <- fisher.test(counts)$p.value
  }
  data.frame(score_group = groups[i], distance_bin = bin_labels, A, B, C, D,
             odds_ratio = exp(log_or), lower_ci = exp(log_or - 1.96 * se),
             upper_ci = exp(log_or + 1.96 * se), fisher_p = p)
})

if (!dir.exists(dest) && !dir.create(dest, recursive = TRUE)) stop("Cannot create ", dest)
# Preserve the displayed bins of the original panels, including (90, 100] kb.
shown <- c("10", "20", "30", "40", "50", "100", "150", "200", "250", "300", "350")
for (i in seq_along(groups)) {
  tab <- estimates[[i]]
  tab <- tab[match(shown, tab$distance_bin), ]
  tab$distance_bin <- factor(tab$distance_bin, levels = shown)
  tab$segment <- cumsum(is.na(tab$odds_ratio))
  plot <- ggplot(tab, aes(distance_bin, odds_ratio, group = segment)) +
    geom_hline(yintercept = 1, linetype = "dashed", colour = "grey35") +
    geom_errorbar(aes(ymin = lower_ci, ymax = upper_ci), width = 0.18,
                  colour = "#E97A6F", na.rm = TRUE) +
    geom_line(linewidth = 0.9, colour = "#E97A6F", na.rm = TRUE) +
    geom_point(size = 2.4, shape = 15, colour = "#E97A6F", na.rm = TRUE) +
    scale_x_discrete(drop = FALSE) +
    labs(title = paste("PctsNet | Pearson", groups[i]),
         x = "Distance bin upper bound (kb)", y = "Odds ratio for PCHi-C support",
         caption = "Error bars show 95% Wald intervals. The dashed line marks an odds ratio of 1.") +
    theme_classic(base_size = 12) +
    theme(axis.text.x = element_text(angle = 45, hjust = 1))
  ggsave(pdfs[i], plot = plot, width = 8, height = 5, units = "in", useDingbats = FALSE)
}
write.table(do.call(rbind, estimates), report, sep = "\t", row.names = FALSE, quote = FALSE)
