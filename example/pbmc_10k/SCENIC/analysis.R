#!/usr/bin/env Rscript
# Plot regulon specificity in PBMC 10K clusters 3, 5 and 0.
args <- commandArgs(trailingOnly = TRUE)
if (!length(args) %in% c(2L, 3L)) {
  stop("Usage: Rscript analysis.R STEP4_OPTIONS INPUT_LOOM [OUTPUT_PDF]", call. = FALSE)
}
options_path <- normalizePath(args[[1L]], mustWork = TRUE)
loom_path <- normalizePath(args[[2L]], mustWork = TRUE)
pdf_path <- if (length(args) == 3L) args[[3L]] else {
  file.path(dirname(options_path), "rssPlot_regulon.pdf")
}
if (!grepl("\\.pdf$", pdf_path, ignore.case = TRUE)) stop("OUTPUT_PDF must end in .pdf")
suppressPackageStartupMessages(library(ggplot2))

read_activity <- function(path) {
  opts <- readRDS(path)
  # SCENIC records the location of the AUCell matrix relative to the run directory.
  rel <- attr(opts, "fileNames")$int["aucell_regulonAUC", "fileName"]
  if (length(rel) != 1L || is.na(rel) || !nzchar(rel)) stop("Invalid Step 4 options.")
  auc_path <- file.path(dirname(path), as.character(rel))
  if (!file.exists(auc_path)) stop("Keep the SCENIC int/ directory with the options. Missing ", auc_path)
  result <- readRDS(auc_path)
  if (requireNamespace("AUCell", quietly = TRUE)) {
    return(as.matrix(AUCell::getAUC(result)))
  }
  # The saved PBMC AUCell object also contains a named, directly readable AUC matrix.
  assays <- attr(attr(result, "assays"), "data")
  mat <- attr(assays, "listData")[["AUC"]]
  if (!is.matrix(mat)) stop("Install AUCell to read this version of the activity scores.")
  mat
}

read_clusters <- function(path, cells) {
  loom <- hdf5r::H5File$new(path, mode = "r")
  on.exit(loom$close_all())
  ids <- as.character(loom[["col_attrs/CellID"]][])
  labels <- as.character(loom[["col_attrs/cluster"]][])
  if (length(ids) != length(labels) || anyNA(ids) || anyDuplicated(ids) ||
      anyNA(cells) || anyDuplicated(cells) || !setequal(cells, ids)) {
    stop("The loom and AUCell matrix must contain the same unique cell barcodes.")
  }
  labels[match(cells, ids)]
}

entropy <- function(p) {
  p <- p[p > 0]
  -sum(p * log2(p))
}

calc_rss <- function(auc, labels, groups) {
  # For each regulon, compare its distribution over cells with each cluster.
  prob <- auc / rowSums(auc)
  scores <- vapply(groups, function(group) {
    q <- as.numeric(labels == group)
    q <- q / sum(q)
    hq <- entropy(q)
    apply(prob, 1L, function(p) {
      jsd <- entropy((p + q) / 2) - (entropy(p) + hq) / 2
      1 - sqrt(max(0, jsd))
    })
  }, numeric(nrow(auc)))
  matrix(scores, nrow = nrow(auc), dimnames = list(Regulon = rownames(auc), Cluster = groups))
}

auc <- read_activity(options_path)
if (is.null(rownames(auc)) || is.null(colnames(auc)) || anyDuplicated(rownames(auc))) {
  stop("Expected a named regulon-by-cell activity matrix with unique regulons.")
}
groups <- c("3", "5", "0")
labels <- read_clusters(loom_path, colnames(auc))
if (!setequal(labels, groups)) stop("Expected PBMC clusters 3, 5 and 0.")
auc <- auc[!grepl("extended", rownames(auc)), , drop = FALSE]
if (!nrow(auc) || any(!is.finite(auc)) || any(auc < 0) || any(rowSums(auc) <= 0)) {
  stop("Each retained regulon needs finite nonnegative AUC scores with a positive sum.")
}
rss <- calc_rss(auc, labels, groups)
points <- as.data.frame(as.table(rss), responseName = "RSS", stringsAsFactors = FALSE)
points$Cluster <- factor(points$Cluster, levels = groups)

palette_rss <- grDevices::colorRampPalette(c("dodgerblue", "floralwhite", "brown1"))
rss_plot <- ggplot(points, aes(x = Cluster, y = Regulon)) +
  geom_point(aes(size = RSS, colour = RSS)) +
  scale_radius(range = c(1, 6)) +
  scale_colour_gradientn(colours = palette_rss(10)) +
  theme_bw() +
  theme(axis.title = element_blank(),
        axis.text.x = element_text(angle = 90, hjust = 1, size = 10),
        axis.text.y = element_text(size = 10))

if (!dir.exists(dirname(pdf_path))) dir.create(dirname(pdf_path), recursive = TRUE)
ggsave(pdf_path, rss_plot, device = grDevices::pdf, width = 7, height = 7, family = "sans")
message("Saved ", pdf_path, " (", nrow(rss), " regulons, ", length(labels), " cells).")
