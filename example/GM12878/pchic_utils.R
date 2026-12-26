# Shared coordinate and matching functions for the GM12878 example.
for (pkg in c("data.table", "GenomicRanges", "IRanges", "S4Vectors")) {
  if (!requireNamespace(pkg, quietly = TRUE)) stop("Missing R package ", pkg)
}
data.table::setDTthreads(1L)
gaps <- c(0L, 100L, 500L, 1000L)
peak_ids <- function(pairs) unique(c(pairs$Peak1, pairs$Peak2))
rds <- function(folder, stem) file.path(folder, paste0("interaction_pearson_", stem, ".RDS"))

parse_peaks <- function(x) {
  if (anyNA(x) || any(!grepl("^[^:]+:[0-9]+-[0-9]+$", x))) stop("Expected chr:start-end coordinates")
  chrom <- sub(":.*", "", x)
  left <- as.integer(sub("^[^:]+:([0-9]+)-.*", "\\1", x))
  right <- as.integer(sub("^.*-", "", x))
  if (anyNA(left) || anyNA(right) || any(left > right)) stop("Invalid peak interval")
  data.frame(chrom, left, right, stringsAsFactors = FALSE)
}

as_ranges <- function(x) {
  p <- parse_peaks(x)
  GenomicRanges::GRanges(p$chrom, IRanges::IRanges(p$left, p$right))
}

overlaps <- function(query, subject, gap) {
  if (gap == 0L) {
    GenomicRanges::findOverlaps(query, subject, minoverlap = 1L, ignore.strand = TRUE)
  } else {
    GenomicRanges::findOverlaps(query, subject, maxgap = gap, ignore.strand = TRUE)
  }
}

pair_distance <- function(x) {
  ids <- peak_ids(x)
  coords <- parse_peaks(ids)
  a <- match(x$Peak1, ids)
  b <- match(x$Peak2, ids)
  d <- pmax(0L, coords$left[a] - coords$right[b], coords$left[b] - coords$right[a])
  d[coords$chrom[a] != coords$chrom[b]] <- NA_integer_
  d
}

# Map each reference contact to the unordered pairs of distinct prediction
# anchors that can match BOTH ends of that same contact, in either orientation.
# A numeric key avoids building a string for every background pair.
pair_key <- function(i, j, n) {
  if (anyNA(i) || anyNA(j) || as.double(n)^2 > 2^53) stop("Invalid peak index")
  (as.double(pmin(i, j)) - 1) * n + pmax(i, j)
}

keys_for <- function(pairs, ids) {
  pair_key(match(pairs$Peak1, ids), match(pairs$Peak2, ids), length(ids))
}

support_map <- function(ids, reference, gap) {
  query <- as_ranges(ids)
  anchor_hits <- function(anchors, name) {
    hits <- overlaps(query, as_ranges(anchors), gap)
    tab <- data.table::data.table(ref = S4Vectors::subjectHits(hits),
                                  peak = S4Vectors::queryHits(hits))
    data.table::setnames(tab, "peak", name)
    tab
  }
  left <- anchor_hits(reference$Peak1, "i")
  right <- anchor_hits(reference$Peak2, "j")
  links <- merge(left, right, by = "ref", allow.cartesian = TRUE, sort = FALSE)
  links <- links[links$i != links$j, ]
  data.frame(ref = links$ref, key = pair_key(links$i, links$j, length(ids)))
}

read_matched <- function(folder) {
  if (!file.exists(file.path(folder, "peak_match_summary.tsv"))) {
    stop("Run same_peak_pchic.R first and supply its output directory.")
  }
  list(pred = readRDS(rds(folder, "matched1000")),
       ref = readRDS(rds(folder, "PCHIC_matched1000")),
       ids = readRDS(rds(folder, "candidate_peaks1000")))
}
