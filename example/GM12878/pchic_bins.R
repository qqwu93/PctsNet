# Distance intervals are right-closed. Overlapping anchors belong to the first bin.
upper_bp <- c(seq(10000, 100000, 10000), seq(150000, 350000, 50000), Inf)
bin_labels <- c(as.character(head(upper_bp, -1L) / 1000), "350+")
distance_bin <- function(bp) {
  cut(bp, breaks = c(0, upper_bp), labels = bin_labels, include.lowest = TRUE)
}

bin_counts <- function(bp) {
  tabulate(as.integer(distance_bin(bp)), nbins = length(upper_bp))
}

# For intervals ordered by start, the distance to a later interval j is
# max(0, start[j] - end[i]). Count all j > i within each upper bound without
# materializing the full set of within-chromosome pairs.
cis_pair_counts <- function(coords) {
  totals <- numeric(length(upper_bp))
  for (idx in split(seq_len(nrow(coords)), coords$chrom)) {
    if (length(idx) < 2L) next
    idx <- idx[order(coords$left[idx])]
    left <- coords$left[idx]
    right <- as.double(coords$right[idx])
    cumulative <- vapply(upper_bp, function(bound) {
      sum(findInterval(right + bound, left) - seq_along(left))
    }, numeric(1L))
    totals <- totals + diff(c(0, cumulative))
  }
  totals
}

background_counts <- function(ids, pred_keys, pred_distances, supported) {
  coords <- parse_peaks(ids)
  total <- cis_pair_counts(coords) - bin_counts(pred_distances)
  # Invert the one-based unordered pair keys used by support_map().
  keys <- setdiff(supported, pred_keys) - 1
  a <- keys %/% length(ids) + 1
  b <- keys %% length(ids) + 1
  cis <- coords$chrom[a] == coords$chrom[b]
  d <- pmax(0L, coords$left[a] - coords$right[b], coords$left[b] - coords$right[a])
  hits <- bin_counts(d[cis])
  if (any(total < hits)) stop("Inconsistent PCHi-C background counts")
  data.frame(distance_bin = bin_labels, supported = hits, unsupported = total - hits)
}
