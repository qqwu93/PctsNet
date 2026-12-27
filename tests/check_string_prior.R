#!/usr/bin/env Rscript
# Run with Rscript --vanilla tests/check_string_prior.R. No network access.
script <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1L])
pkg <- file.path(dirname(dirname(normalizePath(script))), "pctsnet_preprocess")
root <- tempfile("pctsnet-prior-")
dir.create(root)
path <- function(name) file.path(root, name)
run <- function(name, ...) {
  status <- system2(file.path(R.home("bin"), "Rscript"),
                    shQuote(c("--vanilla", file.path(pkg, name), ...)))
  stopifnot(status == 0L)
}
writeLines(c("MEME version 4", "MOTIF MA1 TF1", "MOTIF MA2 TF2", "MOTIF MA3 TF1"),
           path("jaspar.meme"))
writeLines(c("Query_ID\tTarget_ID", "B\tMA1", "A\tMA2", "B\tMA2", "B\tMA3", "# end"),
           path("tomtom.tsv"))
run("motif_TF_predict.R", path("tomtom.tsv"), path("jaspar.meme"), path("motif_TF_predict.RDS"))
stopifnot(identical(readRDS(path("motif_TF_predict.RDS")),
                    list(B = c("TF1", "TF2", "TF1"), A = "TF2")))

# An unmapped endpoint cannot borrow the result of the other lookup.
saveRDS(list(p1 = "TF1", p2 = "TF2", p3 = "OTHER", p4 = NULL), path("protein_name1.RDS"))
saveRDS(list(p2 = "TF2", p4 = "TF1", p1 = "TF1"), path("protein_name2.RDS"))
con <- xzfile(path("links.txt.xz"), open = "wt")
writeLines(c("protein1 protein2 experimental combined_score",
             "p1 p2 100 120", "p2 p1 1 10", "p1 p2 0 999",
             "p3 p2 800 900", "p4 p2 100 120", "p1 p2 8 55"), con)
close(con)
run("stringdata_filter.R", path("links.txt.xz"), path("protein_name1.RDS"),
    path("protein_name2.RDS"), path("motif_TF_predict.RDS"), path("protein_protein.txt"))
stopifnot(identical(readLines(path("protein_protein.txt")),
                    c("protein1\tprotein2", "TF1\tTF2", "TF2\tTF1", "TF1\tTF2")))
message("PASS: Tomtom order, one-to-many matches, endpoint-specific names and experimental edges.")
