#!/usr/bin/env Rscript
# =============================================================================
# convert_time_ram_to_h5ad.R
#
# Converts every dengue time/RAM benchmark input to .h5ad with
# quasar_h5adexporter(), into one folder with substructure:
#
#   time_ram/h5ad/
#     reference/train_dengue.h5ad                  single cell (cells x genes)
#     train_time_ram/train_bulk_n<N>.h5ad          training pseudobulk series
#     test_time_ram/test_bulk_n<N>.h5ad            test pseudobulk series
#     standard/train_bulk_n10000_trainstandard.h5ad
#     standard/test_bulk_n1000_teststandard.h5ad
#
#   Rscript convert_time_ram_to_h5ad.R          # everything, in order
#   Rscript convert_time_ram_to_h5ad.R 7        # one task (array index)
#   Rscript convert_time_ram_to_h5ad.R list     # print the task table
# =============================================================================

rm(list = ls())

suppressPackageStartupMessages({
  library(Seurat)
  library(Matrix)
  library(rhdf5)
})

# ---- source quasar (quasar_h5adexporter lives here) -------------------------
quasar_files <- list.files(
  "/mnt/ceph-hdd/cold/nhr_ni_starter_26854/bulk_deconvolution/code/quasar_method/quasar_workflow/R",
  full.names = TRUE)
invisible(lapply(quasar_files, source))

if (!exists("quasar_h5adexporter", mode = "function"))
  stop("quasar_h5adexporter() was not found after sourcing the workflow")

# ---- paths ------------------------------------------------------------------
BASE    <- "/mnt/ceph-hdd/cold/nhr_ni_starter_26854/bulk_deconvolution/data/data_derived/dengue/time_ram"
OUT     <- file.path(BASE, "h5ad")

TRAIN_DIR <- file.path(BASE, "train_time_ram")
TEST_DIR  <- file.path(BASE, "test_time_ram")

TRAIN_SIZES <- c(1000, 1668, 2783, 4642, 7743, 12915, 21544, 35938, 59948, 100000)
TEST_SIZES  <- c(100, 278, 774, 2154, 5995, 16681, 46416, 129155, 359381, 1000000)

for (d in c("reference", "train_time_ram", "test_time_ram", "standard"))
  dir.create(file.path(OUT, d), recursive = TRUE, showWarnings = FALSE)

# ---- task table -------------------------------------------------------------
jobs <- rbind(
  data.frame(kind = "train_bulk", n = TRAIN_SIZES, stringsAsFactors = FALSE),
  data.frame(kind = "test_bulk",  n = TEST_SIZES,  stringsAsFactors = FALSE),
  data.frame(kind = "standard_train", n = NA_real_, stringsAsFactors = FALSE),
  data.frame(kind = "standard_test",  n = NA_real_, stringsAsFactors = FALSE),
  data.frame(kind = "reference",      n = NA_real_, stringsAsFactors = FALSE)
)

job_paths <- function(i) {
  kind <- jobs$kind[i]; n <- jobs$n[i]
  switch(kind,
    train_bulk = list(
      infile  = file.path(TRAIN_DIR, sprintf("train_bulk_n%d.rds", n)),
      outfile = file.path(OUT, "train_time_ram", sprintf("train_bulk_n%d.h5ad", n)),
      type    = "bulk"),
    test_bulk = list(
      infile  = file.path(TEST_DIR, sprintf("test_bulk_n%d.rds", n)),
      outfile = file.path(OUT, "test_time_ram", sprintf("test_bulk_n%d.h5ad", n)),
      type    = "bulk"),
    standard_train = list(
      infile  = file.path(BASE, "train_bulk_n10000_trainstandard.rds"),
      outfile = file.path(OUT, "standard", "train_bulk_n10000_trainstandard.h5ad"),
      type    = "bulk"),
    standard_test = list(
      infile  = file.path(BASE, "test_bulk_n1000_teststandard.rds"),
      outfile = file.path(OUT, "standard", "test_bulk_n1000_teststandard.h5ad"),
      type    = "bulk"),
    reference = list(
      infile  = file.path(BASE, "train_dengue.RDS"),
      outfile = file.path(OUT, "reference", "train_dengue.h5ad"),
      type    = "singlecell"),
    stop("unknown kind: ", kind))
}

jobs$infile  <- vapply(seq_len(nrow(jobs)), function(i) job_paths(i)$infile,  character(1))
jobs$outfile <- vapply(seq_len(nrow(jobs)), function(i) job_paths(i)$outfile, character(1))
jobs$type    <- vapply(seq_len(nrow(jobs)), function(i) job_paths(i)$type,    character(1))
jobs$task_id <- seq_len(nrow(jobs)) - 1L      # 0-based, matches SLURM_ARRAY_TASK_ID

# ---- conversion -------------------------------------------------------------
convert_one <- function(i) {
  kind <- jobs$kind[i]; infile <- jobs$infile[i]; outfile <- jobs$outfile[i]
  cat(sprintf("\n[task %d] %s\n  in:  %s\n  out: %s\n",
              jobs$task_id[i], kind, infile, outfile))
  if (!file.exists(infile)) stop("input not found: ", infile)

  started <- Sys.time()
  obj <- readRDS(infile)

  if (jobs$type[i] == "singlecell") {
    # Seurat: counts layer, cells become obs, genes become var
    quasar_h5adexporter(
      obj, outfile,
      assay             = "RNA",
      layer             = "counts",
      export_reductions = TRUE,
      overwrite         = TRUE,
      verbose           = TRUE
    )
  } else {
    # the pseudobulk .rds files hold a genes x samples expression matrix
    if (is.list(obj) && !is.null(obj$bulk_expression_profiles))
      obj <- obj$bulk_expression_profiles
    quasar_h5adexporter(
      obj, outfile,
      bulk_orientation = "genes_x_samples",
      overwrite        = TRUE,
      verbose          = TRUE
    )
  }

  elapsed <- as.numeric(difftime(Sys.time(), started, units = "secs"))
  cat(sprintf("  done in %.1fs | %.2f GiB on disk\n",
              elapsed, file.info(outfile)$size / 1024^3))
  rm(obj); invisible(gc())
  invisible(outfile)
}

# ---- driver -----------------------------------------------------------------
args <- commandArgs(trailingOnly = TRUE)

if (length(args) && identical(tolower(args[[1]]), "list")) {
  print(jobs[, c("task_id", "kind", "n", "infile", "outfile")], row.names = FALSE)
  quit(save = "no", status = 0)
}

if (length(args)) {
  task <- as.integer(args[[1]])
  i <- which(jobs$task_id == task)
  if (!length(i)) stop("task id ", task, " out of range (0-", max(jobs$task_id), ")")
  convert_one(i)
} else {
  for (i in seq_len(nrow(jobs))) convert_one(i)
}

cat("\nDone.\n")