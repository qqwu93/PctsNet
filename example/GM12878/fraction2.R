#!/usr/bin/env Rscript
# Reference-side coverage within the 1,000 bp anchor-matched PCHi-C subset.
script <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1L])
source(file.path(dirname(normalizePath(script)), "pchic_utils.R"))
args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 1L) stop("Usage: fraction2.R OUTPUT_DIR")
out <- args[1L]
x <- read_matched(out)
target <- rds(out, "PCHIC_matched1000_PctsNet")
report <- file.path(out, "fraction_summary.tsv")
if (any(file.exists(c(target, report)))) stop("Coverage output already exists")
if (!nrow(x$ref)) stop("No eligible reference contacts at 1,000 bp")
links <- support_map(x$ids, x$ref, 1000L)
matched <- links$ref[links$key %in% keys_for(x$pred, x$ids)]
ref <- x$ref
ref$distance <- pair_distance(ref)
ref$in_PctsNet1000_1000_1000 <- seq_len(nrow(ref)) %in% matched
saveRDS(ref, target)
covered <- sum(ref$in_PctsNet1000_1000_1000)
summary <- data.frame(gap_bp = 1000L, matched_reference = nrow(ref),
                      covered_reference = covered, fraction = covered / nrow(ref))
data.table::fwrite(summary, report, sep = "\t")
print(summary, row.names = FALSE)
