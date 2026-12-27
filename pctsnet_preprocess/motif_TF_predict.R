#!/usr/bin/env Rscript
# Export the named list used by stringdata_filter.R before peak embedding.
args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 3L) {
  stop("Usage: motif_TF_predict.R TOMTOM_TSV JASPAR_MEME OUTPUT_RDS")
}
if (file.exists(args[3L])) stop("Output already exists: ", args[3L])

tomtom <- read.delim(args[1L], header = TRUE, sep = "\t", quote = "", comment.char = "#",
                     colClasses = "character", check.names = FALSE, na.strings = NULL)
if (!all(c("Query_ID", "Target_ID") %in% names(tomtom)) || !nrow(tomtom) ||
    anyNA(tomtom$Query_ID) || any(!nzchar(tomtom$Query_ID))) {
  stop("Expected Tomtom matches with Query_ID and Target_ID columns")
}

# Each JASPAR MEME declaration has the form MOTIF <target ID> <TF name>.
lines <- trimws(readLines(args[2L], warn = FALSE, encoding = "UTF-8"))
motifs <- strsplit(grep("^MOTIF[[:space:]]", lines, value = TRUE), "[[:space:]]+")
if (!length(motifs) || any(lengths(motifs) != 3L)) {
  stop("Expected MOTIF ID TF annotations in the Tomtom target database")
}
ids <- vapply(motifs, "[[", character(1L), 2L)
names_tf <- vapply(motifs, "[[", character(1L), 3L)
if (anyDuplicated(ids)) stop("Duplicate JASPAR target ID")
idx <- match(tomtom$Target_ID, ids)
if (anyNA(idx)) {
  stop("Tomtom target missing from JASPAR: ", tomtom$Target_ID[which(is.na(idx))[1L]])
}

# As in the original lapply(unique(Query_ID), ...), keep first-seen query
# order and every matched TF in Tomtom row order, including repeated names.
queries <- factor(tomtom$Query_ID, levels = unique(tomtom$Query_ID))
motif_TF_predict <- split(names_tf[idx], queries)
saveRDS(motif_TF_predict, args[3L])
message("Saved ", length(motif_TF_predict), " motif mappings to ", args[3L])
