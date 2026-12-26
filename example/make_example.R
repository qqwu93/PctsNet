#!/usr/bin/env Rscript
# Generate a synthetic, non-biological input fixture. No downloads are needed.
suppressPackageStartupMessages(library(Matrix))
args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 1L) stop("Usage: Rscript --vanilla make_example.R <input-folder>")
dest <- args[[1L]]
if (!dir.exists(dest)) dir.create(dest, recursive = TRUE)
if (!dir.exists(dest) || length(list.files(dest, all.files = TRUE, no.. = TRUE))) {
    stop("Please choose an empty or new input directory: ", dest)
}
path <- function(name) file.path(dest, name)

# The last row and column fail the default filters. The fourth peak and
# third cell are exactly at the inclusive row and column cutoffs (10, 200).
peaks <- c("chr1:1000-1096", "chr1:2000-2096", "chr2:3000-3096",
           "chr2:4000-4096", "chr3:5000-5096")
cells <- c("cell_Z", "cell_A", "cell_B", "cell_low")
counts <- Matrix(rbind(c(92, 80, 65, 1),
                       c(72, 83, 69, 3),
                       c(58, 41, 56, 0),
                       c(0, 0, 10, 0),
                       c(1, 1, 0, 0)), sparse = TRUE)
dimnames(counts) <- list(sub(":", "-", peaks, fixed = TRUE), cells)
stopifnot(identical(unname(which(rowSums(counts) < 10)), 5L),
          identical(unname(which(colSums(counts) < 200)), 4L))
saveRDS(counts, path("count_matrix.RDS"))
metadata <- data.frame(label = c("type_I", "type_I", "type_II", "type_II"),
                       row.names = cells)
write.table(metadata, path("metadata.tsv"), sep = "\t", quote = FALSE)

# Only peaks that pass the count filter need a sequence. All coordinates
# follow the original end - start convention. The sequences are synthetic.
seqs <- c(
  "ATGTCATAATTCAATCTAGGCTTGTCACCTGGATCCCATCGTTCGTTGCCGGCTGTTAGACAGTTTGCGAAGAACCTCACCGAGTTTTGACTATGT",
  "TGCCCTAGGACGGGCGGTTTGCGAAGAACCTCACCCGCTAAGACTATTAGCTATATCACACCAACATTTTCTCACTCGGCTGTTATAAGTGTGCTT",
  "TAGGTTCCATGAGGTTCAGTAACGCACCTTCGGTAAGAGAAGTAGTAAAAAATCGGTTCGGCTGTCGCCGTAACACACAGGCGCGAAAACGGAGCG",
  "ACGTACCCTTTTTATCGACGACTCTGGCAACTCCCTACTTCCATAGGAGACCAATTAGTTTTTACCACACTGTGAGCCACTATTTTACGTCTGGTA"
)
stopifnot(all(nchar(seqs) == 96L))
writeLines(as.vector(rbind(paste0(">", peaks[1:4]), seqs)), path("peak_seq.txt"))

# SYN1 and SYN2 both map to TF_A. TF_OUT has no protein network entry.
motifs <- c(SYN1 = "TAATTCAATCTAGGCT", SYN2 = "ATCCCATCGTTCGTTG",
            SYN3 = "TGCGAAGAACCTCACC", SYN4 = "GCTGTCGCCGTAACAC")
ids <- names(motifs)
tf <- c("TF_A", "TF_A", "TF_B", "TF_OUT")
headers <- paste("MOTIF", ids, tf)
writeLines(headers, path("motif_TF.txt"))
meme <- c("MEME version 4", "", "ALPHABET= ACGT", "", "strands: + -", "",
          "Background letter frequencies", "A 0.25 C 0.25 G 0.25 T 0.25", "")
for (i in seq_along(motifs)) {
    pwm <- vapply(strsplit(motifs[[i]], "", fixed = TRUE)[[1L]], function(base) {
        paste(ifelse(c("A", "C", "G", "T") == base, "0.997", "0.001"), collapse = " ")
    }, character(1))
    meme <- c(meme, headers[i],
              "letter-probability matrix: alength= 4 w= 16 nsites= 1000 E= 0",
              unname(pwm), "")
}
writeLines(meme, path("motifs.meme"))

# This mock FIMO table records explicit planted matches. Scores and p/q
# values are illustrative only. Coordinates are local, 1-based and inclusive.
peak_i <- c(1L, 1L, 1L, 2L, 3L)
motif_i <- c(1L, 2L, 3L, 3L, 4L)
starts <- c(7L, 33L, 66L, 20L, 61L)
stops <- starts + 15L
matched <- substr(seqs[peak_i], starts, stops)
stopifnot(all(matched == motifs[motif_i]))
hits <- data.frame(motif_id = ids[motif_i], motif_alt_id = tf[motif_i],
                   sequence_name = peaks[peak_i], start = starts, stop = stops,
                   strand = "+", score = 31.9, "p-value" = 2.33e-10,
                   "q-value" = 1e-6, matched_sequence = matched, check.names = FALSE)
write.table(hits, path("fimo.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)

script <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1L])
ppi <- file.path(dirname(normalizePath(script)), "protein_protein.txt")
if (!file.copy(ppi, path("protein_protein.txt"))) stop("Cannot copy example PPI file")
# Fixed Word2Vec-format values make the sum over *distinct* TFs testable.
# They are not the result of training on the tiny example graph.
j <- seq_len(16L)
vector_line <- function(name, values) paste(c(name, values), collapse = " ")
writeLines(c("3 16", vector_line("TF_A", j), vector_line("TF_B", 2 * j + 1),
             vector_line("TF_C", rep(-1, 16L))), path("vectors.txt"))
message("Created synthetic inputs in ", dest)
