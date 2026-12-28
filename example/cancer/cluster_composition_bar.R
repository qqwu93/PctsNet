#!/usr/bin/env Rscript
# Figure 4. Proportion of cells from each sample within each predicted cluster.
args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 3L) {
  stop("Usage: Rscript cluster_composition_bar.R CLUSTER_CSV ATAC_FILTER_RDS OUTPUT_PDF",
       call. = FALSE)
}
output <- args[[3L]]
if (file.exists(output)) stop("Output already exists: ", output)

suppressPackageStartupMessages({
  library(Matrix)
  library(ggplot2)
})
script <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1L])
source(file.path(dirname(script), "read_atac.R"))

# The cluster CSV has no barcodes. Its rows follow ATAC matrix column order.
cluster <- read.csv(args[[1L]], header = TRUE)
if (!identical(names(cluster), "cluster")) stop("Expected a single column named cluster.")
cluster_id <- as.character(cluster$cluster)
cell_names <- colnames(read_atac(args[[2L]]))
if (is.null(cell_names) || anyNA(cell_names) || anyDuplicated(cell_names) ||
    length(cell_names) != length(cluster_id)) {
  stop("Expected a unique ATAC cell ID for each row of cluster.csv.")
}

sample_id <- sub("_.*", "", cell_names)
sample_colors <- c(
  PT1 = "#fdf4e3", PT2 = "#f0c8be", PT3 = "#fae0de",
  RT1 = "#DFE9DF", RT2 = "#c9e2cb", RT3 = "#daeacd"
)
cluster_levels <- as.character(0:15)
if (!all(sample_id %in% names(sample_colors))) {
  stop("Expected cell names beginning with PT1, PT2, PT3, RT1, RT2 or RT3.")
}
if (!all(cluster_id %in% cluster_levels)) stop("Expected cluster labels from 0 to 15.")

counts <- table(
  sample = factor(sample_id, levels = names(sample_colors)),
  cluster = factor(cluster_id, levels = cluster_levels)
)
df_long <- as.data.frame(counts, responseName = "count")
p <- ggplot(df_long, aes(x = cluster, y = count, fill = sample)) +
  geom_bar(stat = "identity", position = "fill") +
  scale_y_continuous(labels = scales::percent) +
  scale_fill_manual(values = sample_colors) +
  theme_classic()

if (!dir.exists(dirname(output)) && !dir.create(dirname(output), recursive = TRUE)) {
  stop("Cannot create the output directory: ", dirname(output))
}
ggsave(output, plot = p, device = "pdf", width = 10, height = 6)
message("Saved ", output, " (", sum(counts), " cells across ", sum(colSums(counts) > 0), " clusters).")
