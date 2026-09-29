#!/usr/bin/env Rscript
# =============================================================================
# convert_time_ram_to_h5ad.R
#
# Converts every HIV time/RAM benchmark input to .h5ad with
# quasar_h5adexporter(), into one folder with substructure:
#
#   time_ram/h5ad/
#     reference/train_hiv.h5ad                     single cell (cells x genes)
#     train_time_ram/train_bulk_n<N>.h5ad          training pseudobulks, with the
#                                                  ground-truth fractions in obs
#     test_time_ram/test_bulk_n<N>.h5ad            test pseudobulks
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

source("time_ram_config.R")

for (d in c("reference", "train_time_ram", "test_time_ram"))
  dir.create(file.path(TR_H5AD, d), recursive = TRUE, showWarnings = FALSE)

# ---- task table -------------------------------------------------------------
jobs <- rbind(
  data.frame(kind = "train_bulk", n = TRAIN_SIZES, stringsAsFactors = FALSE),
  data.frame(kind = "test_bulk",  n = TEST_SIZES,  stringsAsFactors = FALSE),
  data.frame(kind = "reference",  n = NA_real_, stringsAsFactors = FALSE)
)

job_paths <- function(i) {
  kind <- jobs$kind[i]; n <- jobs$n[i]
  switch(kind,
    train_bulk = list(
      infile  = train_bulk_file(n),
      outfile = file.path(TR_H5AD, "train_time_ram", sprintf("train_bulk_n%d.h5ad", n)),
      type    = "train_bulk"),
    test_bulk = list(
      infile  = test_bulk_file(n),
      outfile = file.path(TR_H5AD, "test_time_ram", sprintf("test_bulk_n%d.h5ad", n)),
      type    = "test_bulk"),
    reference = list(
      infile  = SC_TRAIN_FILE,
      outfile = file.path(TR_H5AD, "reference", "train_hiv.h5ad"),
      type    = "singlecell"),
    stop("unknown kind: ", kind))
}

jobs$infile  <- vapply(seq_len(nrow(jobs)), function(i) job_paths(i)$infile,  character(1))
jobs$outfile <- vapply(seq_len(nrow(jobs)), function(i) job_paths(i)$outfile, character(1))
jobs$type    <- vapply(seq_len(nrow(jobs)), function(i) job_paths(i)$type,    character(1))
jobs$task_id <- seq_len(nrow(jobs)) - 1L      # 0-based, matches SLURM_ARRAY_TASK_ID

# ---- conversion -------------------------------------------------------------
train_fractions <- function(obj, samples) {
  if (!is.list(obj) || is.null(obj$ground_truth_proportions))
    stop("training pseudobulk holds no ground_truth_proportions - rerun create_bulks.R")
  prop <- as.matrix(obj$ground_truth_proportions)
  if (nrow(prop) != length(samples) && ncol(prop) == length(samples)) prop <- t(prop)
  if (!is.null(rownames(prop)) && all(samples %in% rownames(prop)))
    prop <- prop[samples, , drop = FALSE]
  rownames(prop) <- samples
  prop
}

convert_one <- function(i) {
  kind <- jobs$kind[i]; infile <- jobs$infile[i]; outfile <- jobs$outfile[i]
  cat(sprintf("\n[task %d] %s\n  in:  %s\n  out: %s\n",
              jobs$task_id[i], kind, infile, outfile))
  if (!file.exists(infile)) stop("input not found: ", infile)

  started <- Sys.time()
  obj <- readRDS(infile)

  if (jobs$type[i] == "singlecell") {
    # quasar_h5adexporter() writes no column-order attribute for a var table
    # without columns, and anndata then refuses to read the file, so give the
    # feature metadata at least the gene names
    rna <- obj[["RNA"]]
    if (!ncol(rna[[]])) {
      rna[["gene"]] <- rownames(rna)
      obj[["RNA"]] <- rna
    }
    rm(rna)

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
    expr <- bulk_expression(obj)
    samples <- colnames(expr)
    obs <- data.frame(sample = samples, row.names = samples, check.names = FALSE)
    fractions <- if (jobs$type[i] == "train_bulk") train_fractions(obj, samples) else NULL

    # the supervised methods read the training fractions from obs
    quasar_h5adexporter(
      expr, outfile,
      obs              = obs,
      fractions        = fractions,
      fractions_to     = "obs",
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
