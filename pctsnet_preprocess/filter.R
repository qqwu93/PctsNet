#!/usr/bin/env Rscript
# Apply the original independent peak/cell count filters, without changing coordinates.
suppressPackageStartupMessages({
  library(Matrix)
  library(data.table)
})
setDTthreads(1L)

args <- commandArgs(trailingOnly = TRUE)
compact <- length(args) == 6L && args[6L] == "--compact"
if (length(args) != 5L && !compact) {
  stop("Usage: filter.R COUNT_RDS METADATA_OR_DASH OUT MIN_PEAK MIN_CELL [--compact]")
}
out <- function(name) file.path(args[3L], name)
if (!dir.exists(args[3L])) stop("Output directory does not exist: ", args[3L])
limits <- suppressWarnings(as.numeric(args[4:5]))
if (any(!is.finite(limits)) || any(limits < 0)) {
  stop("MIN_PEAK and MIN_CELL must be finite, nonnegative numbers")
}

check_ids <- function(ids, type) {
  if (is.null(ids) || anyNA(ids) || any(!nzchar(trimws(ids))) ||
      any(grepl("[\t\r\n]", ids)) || anyDuplicated(ids)) {
    stop(type, " identifiers must be nonempty, unique and free of tabs or newlines")
  }
}

counts <- readRDS(args[1L])
if (is.data.frame(counts)) counts <- as.matrix(counts)
if (!(is.matrix(counts) && (is.numeric(counts) || is.logical(counts))) &&
    !is(counts, "dMatrix") && !is(counts, "lMatrix") && !is(counts, "nMatrix")) {
  stop("COUNT_RDS must contain a numeric peak-by-cell matrix")
}
if (any(dim(counts) == 0L) || anyNA(counts) || min(counts) < 0 ||
    !is.finite(max(counts))) {
  stop("Counts must be nonempty, finite and nonnegative")
}
check_ids(rownames(counts), "Peak")
check_ids(colnames(counts), "Cell")
input_dim <- dim(counts)

# Match the last two coordinates so a contig such as chrUn-alt-3 is preserved.
pattern <- "^([^[:space:]:]+)[:-]([0-9]+)-([0-9]+)$"
invalid <- which(!grepl(pattern, rownames(counts)))
if (length(invalid)) {
  stop("Expected chr:start-end or chr-start-end, found ", rownames(counts)[invalid[1L]])
}
peak_ids <- sub(pattern, "\\1:\\2-\\3", rownames(counts))
check_ids(peak_ids, "Normalized peak")
parts <- tstrsplit(peak_ids, ":", fixed = TRUE)
coords <- tstrsplit(parts[[2L]], "-", fixed = TRUE)
starts <- as.numeric(coords[[1L]])
ends <- as.numeric(coords[[2L]])
if (any(!is.finite(ends)) || any(!is.finite(starts)) || any(ends < starts)) {
  stop("Invalid peak coordinates: expected finite start <= end")
}
rownames(counts) <- peak_ids

# Both masks must be computed before removing any rows or columns.
keep_peaks <- rowSums(counts) >= limits[1L]
keep_cells <- colSums(counts) >= limits[2L]
if (!any(keep_peaks) || !any(keep_cells)) {
  stop("Count filters retained no peaks or no cells. Check the thresholds and input.")
}
if (compact && any(ends[keep_peaks] <= starts[keep_peaks])) {
  stop("BED intervals for sequence extraction require start < end")
}
counts <- counts[keep_peaks, keep_cells, drop = FALSE]

if (args[2L] != "-") {
  # read.delim also accepts legacy R tables whose header omits the row-name field.
  meta <- read.delim(args[2L], header = TRUE, row.names = 1L, check.names = FALSE,
                     colClasses = "character", na.strings = NULL, quote = "",
                     comment.char = "", fill = FALSE)
  check_ids(rownames(meta), "Metadata cell")
  idx <- match(colnames(counts), rownames(meta))
  if (anyNA(idx)) stop("No metadata for retained cell: ", colnames(counts)[which(is.na(idx))[1L]])
  # Arc.py reads this R row-name convention without pandas index_col.
  ordered <- meta[idx, , drop = FALSE]
  if (anyDuplicated(names(ordered))) stop("Metadata column names must be unique")
  write.table(ordered, out("metadata_filter.tsv"), sep = "\t", quote = FALSE,
              row.names = TRUE, col.names = TRUE)
}

saveRDS(counts, out("count_matrix_filter.RDS"))
writeLines(rownames(counts), out("peak_filter.txt"))
if (!compact) {
  bed <- data.table(chrom = parts[[1L]][keep_peaks], start = coords[[1L]][keep_peaks],
                    end = coords[[2L]][keep_peaks])
  fwrite(bed, out("peak.bed"), sep = "\t", col.names = FALSE, quote = FALSE)
  stats <- data.table(metric = c("input_peaks", "input_cells", "filtered_peaks", "filtered_cells"),
                      value = c(input_dim, dim(counts)))
  fwrite(stats, out("matrix_stats.tsv"), sep = "\t")
  writeLines(c(as.character(getRversion()), getNamespaceVersion("Matrix"),
               getNamespaceVersion("data.table")), out("R_versions.txt"))
}
message(sprintf("Count filtering: %d x %d -> %d x %d (peaks x cells)",
                input_dim[1L], input_dim[2L], nrow(counts), ncol(counts)))
