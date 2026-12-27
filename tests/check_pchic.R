#!/usr/bin/env Rscript
# Run all five commands on synthetic contacts and check the grouped results
# against an explicit enumeration of the same-chromosome background.
script <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1L])
src <- file.path(dirname(dirname(normalizePath(script))), "example", "GM12878")
source(file.path(src, "pchic_bins.R"))
work <- tempfile("pchic-example-")
dir.create(file.path(work, "PCHIC"), recursive = TRUE)
setwd(work)
run <- function(name, ...) {
  status <- system2(file.path(R.home("bin"), "Rscript"),
                    shQuote(c("--vanilla", file.path(src, name), ...)))
  stopifnot(status == 0L)
}
write_gz <- function(path, lines) {
  con <- gzfile(path, "wt")
  on.exit(close(con))
  writeLines(lines, con)
}

# Include overlapping intervals, repeated starts, exact boundaries and gaps
# above 350 kb in a direct check of the fast counting algorithm.
coords <- data.frame(chrom = rep(c("chr1", "chr2"), each = 7L),
                     left = rep(c(1L, 1L, 51L, 10100L, 10101L, 350100L, 351001L), 2),
                     right = rep(c(100L, 20L, 60L, 10150L, 10200L, 350120L, 351051L), 2))
idx <- combn(seq_len(nrow(coords)), 2L)
a <- idx[1L, ]
b <- idx[2L, ]
d <- pmax(0, coords$left[b] - coords$right[a], coords$left[a] - coords$right[b])
stopifnot(all(cis_pair_counts(coords) == bin_counts(d[coords$chrom[a] == coords$chrom[b]])))

writeLines(c("chr1\t0\t1000000\tA1", "chr2\t0\t1000000\tB1"),
           "PCHIC/GM12878_subcompartments_filter.bed")
start <- rep(seq(1500L, by = 5000L, length.out = 80L), 2L)
chr <- rep(c("chr1", "chr2"), each = 80L)
peaks <- paste0(chr, ":", start, "-", start + 100L)
anchors <- paste(chr, start, start + 100L, sep = ",")
ij <- combn(seq_along(peaks), 2L)
i <- ij[1L, ]
j <- ij[2L, ]
cis <- chr[i] == chr[j]
pred <- which(cis & (j == i + 1L | (i + j) %% 3L == 0L))
ref <- c(which(cis & (j == i + 1L | (i + j) %% 4L == 0L)), which(!cis)[1L])
scores <- rep(c(0.05, 0.1, 0.2), length.out = length(pred))
write_gz("network_7.csv.gz", c("peak1,peak2,pearson,n_windows",
         paste(peaks[i[pred]], peaks[j[pred]], scores, 1L, sep = ",")))
write_gz("PCHIC/GSE81503_GM12878_PCHiC_merge_final_washU_text.txt.gz",
         paste(anchors[j[ref]], anchors[i[ref]], rep(c(7, 10, 20, 21), length.out = length(ref))))
run("same_peak_pchic.R", ".", "output", "network_7.csv.gz")
dir.create("enumerated")
inputs <- list.files("output", full.names = TRUE)
stopifnot(all(file.copy(inputs, "enumerated")))
run("odd2.R", "output")
run("fraction2.R", "output")
run("figure_odd.R", "output")
run("figure_fraction.R", "output")
run("odd2.R", "enumerated", "--all-pairs")

bg <- readRDS("enumerated/interaction_pearson_df_no_interaction.RDS")
bins <- read.delim("output/background_by_distance.tsv")
odds <- read.delim("output/fraction_odd/odds_by_distance.tsv")
frac <- read.delim("output/fraction_odd/fraction_by_distance.tsv")
positive <- pred %in% ref
stopifnot(!file.exists("output/interaction_pearson_df_no_interaction.RDS"),
          nrow(bg) == sum(cis) - length(pred),
          all(bins$supported == bin_counts(bg$distance[bg$in_PCHIC1000])),
          all(bins$unsupported == bin_counts(bg$distance[!bg$in_PCHIC1000])),
          sum(odds$A) == sum(positive), sum(odds$B) == sum(!positive),
          all(rowSums(matrix(odds$A + odds$B, nrow = 3L, byrow = TRUE)) == table(scores)),
          sum(frac$total) == length(ref) - 1L, sum(frac$covered) == sum(positive),
          identical(unique(frac$score_group), c("5-7", "8-10", "11-20", ">20")),
          all(is.na(frac$fraction[frac$total == 0L])),
          all(abs(frac$fraction - frac$covered / frac$total) < 1e-12 | frac$total == 0L),
          all(file.exists(paste0("output/fraction_odd/fraction_PCHIC_", c(5, 8, 11, 20), ".pdf"))),
          length(list.files("output/fraction_odd", pattern = "[.]pdf$")) == 7L)
message("PCHi-C example checks passed.")
