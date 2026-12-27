#!/usr/bin/env Rscript
# Start from precomputed GM12878 peak pairs. No cell model is trained here.
script <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1L])
source(file.path(dirname(normalizePath(script)), "pchic_utils.R"))
args <- commandArgs(trailingOnly = TRUE)
if (!length(args) %in% 2:3) stop("Usage: same_peak_pchic.R DATA_DIR OUTPUT_DIR [PAIRS_CSV_GZ]")
input <- args[1L]
out <- args[2L]
if (dir.exists(out) && length(list.files(out, all.files = TRUE, no.. = TRUE))) {
  stop("Choose a new or empty output directory")
}
ref_file <- file.path(input, "PCHIC", "GSE81503_GM12878_PCHiC_merge_final_washU_text.txt.gz")
bed_file <- file.path(input, "PCHIC", "GM12878_subcompartments_filter.bed")
pairs_file <- if (length(args) == 3L) args[3L] else file.path(input, "pairs_1.csv.gz")
for (f in c(ref_file, bed_file, pairs_file)) if (!file.exists(f)) stop("Missing ", f)

# BED is zero-based, half-open. Preserve the other two files' coordinates.
bed <- data.table::fread(bed_file, header = FALSE, sep = "\t",
                        col.names = c("chr", "start", "end", "compartment"))
comp <- GenomicRanges::GRanges(bed$chr, IRanges::IRanges(bed$start + 1L, bed$end))
raw <- read.table(ref_file, header = FALSE, sep = "", stringsAsFactors = FALSE)
format_anchor <- function(x) sub("^([^,]+),([0-9]+),([0-9]+)$", "\\1:\\2-\\3", x)
ref <- data.frame(Peak1 = format_anchor(raw[[1L]]), Peak2 = format_anchor(raw[[2L]]),
                  Interaction = raw[[3L]], stringsAsFactors = FALSE)
compartment <- function(x, regions, labels) {
  hits <- overlaps(as_ranges(x), regions, 0L)
  value <- rep(NA_character_, length(x))
  # As in the supplied example, the last BED hit wins at a boundary.
  value[S4Vectors::queryHits(hits)] <- labels[S4Vectors::subjectHits(hits)]
  value
}
ca <- compartment(ref$Peak1, comp, bed$compartment)
cb <- compartment(ref$Peak2, comp, bed$compartment)
ref <- ref[!is.na(ca) & !is.na(cb) & nzchar(ca) & ca == cb, , drop = FALSE]
if (!nrow(ref)) stop("No PCHi-C contacts passed the compartment filter")

cols <- c("peak1", "peak2", "pearson", "n_windows")
fields <- names(read.csv(pairs_file, nrows = 0L, check.names = FALSE))
if (anyDuplicated(fields) || !all(cols %in% fields)) stop("Expected columns ", paste(cols, collapse = ", "))
classes <- rep("NULL", length(fields))
classes[match(cols, fields)] <- c("character", "character", "numeric", "integer")
pairs <- read.csv(pairs_file, stringsAsFactors = FALSE, check.names = FALSE, colClasses = classes)
pairs <- pairs[, cols, drop = FALSE]
all_ids <- unique(c(pairs$peak1, pairs$peak2))
pairs <- pairs[is.finite(pairs$pearson) & pairs$pearson > 0, , drop = FALSE]
if (!nrow(pairs)) stop("No positive Pearson scores")
if (anyNA(all_ids) || any(pairs$peak1 == pairs$peak2) ||
    anyDuplicated(pair_key(match(pairs$peak1, all_ids), match(pairs$peak2, all_ids), length(all_ids)))) {
  stop("Use a merged, self-pair-free table with one record per unordered peak pair")
}
if (!dir.exists(out) && !dir.create(out, recursive = TRUE)) stop("Cannot create ", out)
saveRDS(pairs, file.path(out, "interaction_pearson.RDS"))
names(pairs)[1:2] <- c("Peak1", "Peak2")
pids <- peak_ids(pairs)
rids <- peak_ids(ref)
pr <- as_ranges(pids)
rr <- as_ranges(rids)
keep_both <- function(x, ids) x[x$Peak1 %in% ids & x$Peak2 %in% ids, , drop = FALSE]
summaries <- lapply(gaps, function(gap) {
  hits <- overlaps(pr, rr, gap)
  equivalent <- unique(c(pids[S4Vectors::queryHits(hits)], rids[S4Vectors::subjectHits(hits)]))
  pred <- keep_both(pairs, equivalent)
  selected <- keep_both(ref, equivalent)
  saveRDS(equivalent, rds(out, paste0("equivalent_peaks", gap)))
  saveRDS(pred, rds(out, paste0("matched", gap)))
  saveRDS(selected, rds(out, paste0("PCHIC_matched", gap)))
  # The example's pair IDs are a subset of the original filtered count rows.
  # Use all endpoints from the input, before restricting to positive scores.
  if (gap == 1000L) saveRDS(intersect(all_ids, equivalent), rds(out, "candidate_peaks1000"))
  data.frame(gap_bp = gap, positive_pairs = nrow(pairs), same_compartment_contacts = nrow(ref),
             matched_predictions = nrow(pred), matched_reference = nrow(selected))
})
data.table::fwrite(do.call(rbind, summaries), file.path(out, "peak_match_summary.tsv"), sep = "\t")
message("Anchor filtering complete. Results in ", out)
