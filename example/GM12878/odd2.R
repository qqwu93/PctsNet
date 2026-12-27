#!/usr/bin/env Rscript
# Prediction-side support and distance-binned same-chromosome background.
script <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1L])
source(file.path(dirname(normalizePath(script)), "pchic_utils.R"))
source(file.path(dirname(normalizePath(script)), "pchic_bins.R"))
args <- commandArgs(trailingOnly = TRUE)
if (!length(args) || length(args) > 2L || (length(args) == 2L && args[2L] != "--all-pairs")) {
  stop("Usage: odd2.R OUTPUT_DIR [--all-pairs]")
}
out <- args[1L]
full <- length(args) == 2L
x <- read_matched(out)
if (!nrow(x$pred) || !nrow(x$ref)) stop("Both matched sets must be nonempty")
pred_file <- rds(out, "dt_matched_interaction")
all_file <- rds(out, "df_combs_distance")
bg_file <- rds(out, "df_no_interaction")
summary_file <- file.path(out, "support_summary.tsv")
bins_file <- file.path(out, "background_by_distance.tsv")
if (any(file.exists(c(pred_file, summary_file, bins_file, if (full) c(all_file, bg_file))))) {
  stop("Support output exists. Choose the desired mode before running odd2.R.")
}

pred <- x$pred
names(pred)[names(pred) == "pearson"] <- "Interaction"
a <- pred$Peak1
b <- pred$Peak2
pred$Peak1 <- pmin(a, b)
pred$Peak2 <- pmax(a, b)
pred$distance <- pair_distance(pred)
ids <- x$ids
pred_keys <- keys_for(pred, ids)
if (anyDuplicated(pred_keys)) stop("Duplicate unordered prediction")
if (full) {
  by_chr <- split(seq_along(ids), sub(":.*", "", ids))
  by_chr <- by_chr[lengths(by_chr) >= 2L]
  total <- sum(choose(lengths(by_chr), 2))
  message("Enumerating ", total, " within-chromosome pairs")
  if (total < 1 || total > .Machine$integer.max) stop("Unsupported background size")
  blocks <- lapply(by_chr, function(idx) {
    pairs <- utils::combn(idx, 2L)
    data.table::data.table(i = pairs[1L, ], j = pairs[2L, ])
  })
  ij <- data.table::rbindlist(blocks)
  rm(blocks)
  keys <- pair_key(ij$i, ij$j, length(ids))
  hit <- match(keys, pred_keys)
  p1 <- ids[ij$i]
  p2 <- ids[ij$j]
  scores <- pred$Interaction[hit]
  scores[is.na(hit)] <- 0
  candidates <- data.frame(Peak1 = pmin(p1, p2), Peak2 = pmax(p1, p2), Interaction = scores,
                           stringsAsFactors = FALSE)
  candidates$distance <- pair_distance(candidates)
  saveRDS(candidates, all_file)
  background <- candidates[is.na(hit), , drop = FALSE]
  bg_keys <- keys[is.na(hit)]
  rm(candidates, ij, p1, p2, keys, hit, scores)
}
stats <- function(flags, group, gap) {
  data.frame(group = group, gap_bp = gap, pairs = length(flags), supported = sum(flags),
             fraction = if (length(flags)) mean(flags) else NA_real_)
}
rows <- list()
for (gap in gaps) {
  supported <- unique(support_map(ids, x$ref, gap)$key)
  column <- paste0("in_PCHIC", gap)
  pred[[column]] <- pred_keys %in% supported
  if (gap == 1000L) {
    bins <- background_counts(ids, pred_keys, pred$distance, supported)
  }
  rows[[length(rows) + 1L]] <- stats(pred[[column]], "positive_predictions", gap)
  if (full) {
    background[[column]] <- bg_keys %in% supported
    rows[[length(rows) + 1L]] <- stats(background[[column]], "background", gap)
  }
}
saveRDS(pred, pred_file)
if (full) saveRDS(background, bg_file)
data.table::fwrite(bins, bins_file, sep = "\t")
summary <- do.call(rbind, rows)
data.table::fwrite(summary, summary_file, sep = "\t", na = "NA")
print(summary, row.names = FALSE)
