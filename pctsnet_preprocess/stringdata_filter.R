#!/usr/bin/env Rscript
# Build the cell-line TF network from STRING v12.0 and the original ID lookups.
# The cached lists replace the two sets of per-protein API requests.
args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 5L) {
  stop("Usage: stringdata_filter.R LINKS NAME1_RDS NAME2_RDS MOTIF_TF_RDS OUTPUT_TXT")
}
if (file.exists(args[5L])) stop("Output already exists: ", args[5L])
if (!requireNamespace("data.table", quietly = TRUE)) stop("Install data.table")

read_lookup <- function(path) {
  lookup <- readRDS(path)
  ids <- names(lookup)
  if (!is.list(lookup) || is.null(ids) || anyNA(ids) || any(!nzchar(ids)) ||
      anyDuplicated(ids) || any(lengths(lookup) > 1L)) {
    stop("Expected a named STRING ID list with at most one name per ID: ", path)
  }
  # The historical queries were run separately for each endpoint. Missing
  # names must stay missing, even if the other endpoint has that STRING ID.
  resolved <- lengths(lookup) == 1L
  symbols <- unlist(lookup[resolved], use.names = FALSE)
  if (!is.character(symbols) || anyNA(symbols) || any(!nzchar(symbols))) {
    stop("Invalid cached protein names: ", path)
  }
  setNames(symbols, ids[resolved])
}

read_links <- function(path, first, second) {
  input <- if (endsWith(path, ".xz")) xzfile(path, "rt") else gzfile(path, "rt")
  on.exit(close(input))
  header <- readLines(input, n = 1L)
  if (!length(header)) stop("Empty STRING file: ", path)
  fields <- strsplit(trimws(header), "[[:space:]]+")[[1L]]
  columns <- match(c("protein1", "protein2", "experimental"), fields)
  if (anyNA(columns)) stop("Expected protein1, protein2 and experimental in ", path)
  pieces <- list()
  repeat {
    lines <- readLines(input, n = 100000L, warn = FALSE)
    if (!length(lines)) break
    # Keep the source order and both directions. Read only the three needed
    # columns and avoid materializing the entire human STRING table in RAM.
    chunk <- data.table::fread(text = paste(c(lines, ""), collapse = "\n"),
                               header = FALSE, select = columns, quote = "",
                               showProgress = FALSE, nThread = 1L)
    if (ncol(chunk) != 3L || !is.numeric(chunk[[3L]]) || anyNA(chunk[[3L]])) {
      stop("Invalid STRING experimental scores")
    }
    keep <- which(chunk[[3L]] > 0)
    if (!length(keep)) next
    a <- unname(first[chunk[[1L]][keep]])
    b <- unname(second[chunk[[2L]][keep]])
    hit <- !is.na(a) & !is.na(b)
    if (any(hit)) {
      pieces[[length(pieces) + 1L]] <- data.frame(protein1 = a[hit], protein2 = b[hit])
    }
  }
  if (!length(pieces)) stop("No matching STRING edges. Check motif IDs and protein names.")
  data.table::rbindlist(pieces)
}

motif_TF_predict <- readRDS(args[4L])
if (!is.list(motif_TF_predict) || is.null(names(motif_TF_predict)) ||
    !all(vapply(motif_TF_predict, is.character, logical(1L)))) {
  stop("Expected a named list of TF vectors from motif_TF_predict.R")
}
tf <- unique(unlist(motif_TF_predict, use.names = FALSE))
if (!length(tf) || anyNA(tf) || any(!nzchar(tf))) stop("Missing TF names")
first <- read_lookup(args[2L])
second <- read_lookup(args[3L])
edges <- read_links(args[1L], first[first %in% tf], second[second %in% tf])
data.table::fwrite(edges, args[5L], sep = "\t", quote = FALSE, eol = "\n", nThread = 1L)
message("Saved ", nrow(edges), " STRING rows to ", args[5L])
