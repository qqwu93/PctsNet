#!/usr/bin/env Rscript
# Synthetic interface test only. All counts, labels, motifs and FIMO-format
# hits are simulated. No sequences, external databases or real scans are used.
suppressPackageStartupMessages(library(Matrix))
args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 1L) stop("Usage: Rscript --vanilla make_pipeline_example.R INPUT_DIR")
dest <- args[[1L]]
if (!dir.exists(dest) && !dir.create(dest, recursive = TRUE)) stop("Cannot create ", dest)
if (length(list.files(dest, all.files = TRUE, no.. = TRUE))) stop("Use an empty input directory")
path <- function(name) file.path(dest, name)
script <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1L])
network <- file.path(dirname(normalizePath(script)), "protein_protein.txt")
if (!file.copy(network, path("protein_protein.txt"))) stop("Cannot copy example PPI file")

set.seed(1234)
# With 500 kb windows, a 250 kb step and a ten-peak minimum the two retained
# windows contain 112 and 64 peaks. They share 56 peaks.
starts <- 1000L + 4500L * (0:119)
peaks <- paste0("chr1:", starts, "-", starts + 200L)
cells <- sprintf("cell_%03d", 1:64)
cell_group <- rep(1:3, length.out = length(cells))
peak_group <- rep(1:3, length.out = length(peaks))

# Each cell has 35 active peaks from its group and sparse background counts.
# Their positions vary across cells, even after binarization.
counts <- matrix(rbinom(length(peaks) * length(cells), 1L, 0.05), nrow = length(peaks),
                 dimnames = list(peaks, cells))
for (j in seq_along(cells)) {
  active <- sample(which(peak_group == cell_group[j]), 35L)
  counts[active, j] <- 6L + rpois(length(active), 2)
}
stopifnot(all(rowSums(counts) >= 10L), all(colSums(counts) >= 200L))
saveRDS(Matrix(counts, sparse = TRUE), path("count_matrix.RDS"))
labels <- data.frame(cell_id = cells, label = paste0("synthetic_", cell_group))
# Reverse the metadata to exercise ID-based alignment in the preprocessing stage.
write.table(labels[rev(seq_along(cells)), ], path("metadata.tsv"), sep = "\t",
            row.names = FALSE, quote = FALSE)

# Match each peak by ID, using the same input convention as a direct JASPAR
# scan. Every fifth peak has a second hit to exercise TF-vector summation.
ids <- paste0("SYN", 1:3)
writeLines(paste("MOTIF", ids, c("TF_A", "TF_B", "TF_C")), path("motif_TF.txt"))
second <- seq.int(5L, length(peaks), by = 5L)
hits <- data.frame(motif_id = ids[c(peak_group, peak_group[second] %% 3L + 1L)],
                   sequence_name = c(peaks, peaks[second]),
                   start = c(rep(10L, length(peaks)), rep(50L, length(second))))
hits$stop <- hits$start + 15L
write.table(hits, path("fimo.tsv"), sep = "\t", row.names = FALSE, quote = FALSE)
message("Synthetic demo: 120 peaks, 64 cells, 3 reference labels and 144 simulated motif hits.")
