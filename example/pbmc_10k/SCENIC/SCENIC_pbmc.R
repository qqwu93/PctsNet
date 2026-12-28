#!/usr/bin/env Rscript
# PBMC 10K. Infer the regulons and score their activity in clusters 0, 3 and 5.
args <- commandArgs(trailingOnly = TRUE)
if (!length(args) %in% c(3L, 4L)) {
  stop("Usage: Rscript SCENIC_pbmc.R INPUT_LOOM DATABASE_DIR OUTPUT_DIR [CORES]",
       call. = FALSE)
}
loom_path <- normalizePath(args[[1L]], mustWork = TRUE)
db_dir <- normalizePath(args[[2L]], mustWork = TRUE)
out <- args[[3L]]
cores <- if (length(args) == 4L) args[[4L]] else "8"
if (!grepl("^[1-9][0-9]*$", cores)) stop("CORES must be a positive integer.")
cores <- as.integer(cores)
dbs <- c(
  "500bp" = "hg19-500bp-upstream-7species.mc9nr.feather",
  "10kb" = "hg19-tss-centered-10kb-7species.mc9nr.feather"
)
missing_db <- dbs[!file.exists(file.path(db_dir, dbs))]
if (length(missing_db)) stop("Missing hg19 ranking files: ", paste(missing_db, collapse = ", "))
if (any(file.exists(file.path(out, c("int", "output", "scenicOptions_step4_AUCell_score.rds"))))) {
  stop("Choose a fresh SCENIC output directory to avoid mixing runs.")
}

suppressPackageStartupMessages({
  library(AUCell)
  library(GENIE3)
  library(RcisTarget)
  library(SCENIC)
  library(SCopeLoomR)
  library(doParallel)
  library(doRNG)
  library(Rtsne)
})

read_counts <- function(path) {
  loom <- open_loom(path)
  on.exit(close_loom(loom))
  counts <- get_dgem(loom)
  info <- get_cell_annotation(loom)
  if (!"cluster" %in% colnames(info) ||
      !setequal(as.character(info$cluster), c("0", "3", "5"))) {
    stop("Expected the filtered loom for clusters 0, 3 and 5.")
  }
  if (is.null(colnames(counts)) || anyDuplicated(colnames(counts)) ||
      !setequal(colnames(counts), rownames(info))) {
    stop("RNA matrix columns and cell annotations do not match.")
  }
  counts
}

exprMat <- read_counts(loom_path)
if (!dir.exists(out) && !dir.create(out, recursive = TRUE)) stop("Cannot create ", out)
# SCENIC writes relative paths to int/ and output/ in its options object.
setwd(out)
set.seed(123)
scenicOptions <- initializeScenic(org = "hgnc", dbDir = db_dir, dbs = dbs, nCores = cores)
scenicOptions@settings$seed <- 123L
data(list = "motifAnnotations_hgnc_v9", package = "RcisTarget")
if (!exists("motifAnnotations_hgnc_v9")) stop("RcisTarget must include the human v9 annotations.")
motifAnnotations_hgnc <- motifAnnotations_hgnc_v9

# 1. Infer TF-target links with GENIE3.
genesKept <- geneFiltering(
  exprMat, scenicOptions, minCountsPerGene = 3 * 0.01 * ncol(exprMat),
  minSamples = 0.01 * ncol(exprMat)
)
exprMat_filtered <- exprMat[genesKept, , drop = FALSE]
runCorrelation(exprMat_filtered, scenicOptions)
runGenie3(log2(exprMat_filtered + 1), scenicOptions)
saveRDS(scenicOptions, "scenicOptions_step1_adj.rds")
rm(exprMat_filtered)

# 2. Build co-expression modules. The original run uses the 10 kb database from here on.
scenicOptions@settings$dbs <- scenicOptions@settings$dbs["10kb"]
modules <- runSCENIC_1_coexNetwork2modules(scenicOptions)
if (inherits(modules, "ScenicOptions")) scenicOptions <- modules
saveRDS(scenicOptions, "scenicOptions_step2_modules.rds")

# 3. Retain motif-supported regulons.
scenicOptions <- runSCENIC_2_createRegulons(
  scenicOptions, minGenes = 10, coexMethods = "top5perTarget"
)
saveRDS(scenicOptions, "scenicOptions_step3_regulons.rds")

# 4. Use continuous AUCell activity scores for the RSS plot.
scored <- runSCENIC_3_scoreCells(scenicOptions, log2(exprMat + 1))
if (inherits(scored, "ScenicOptions")) scenicOptions <- scored
auc_file <- getIntName(scenicOptions, "aucell_regulonAUC")
if (!file.exists(auc_file)) stop("Missing AUCell output: ", auc_file)
saveRDS(scenicOptions, "scenicOptions_step4_AUCell_score.rds")
message("Saved Step 4 options and ", auc_file, " under ", getwd())
