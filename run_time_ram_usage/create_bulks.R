#!/usr/bin/env Rscript
# =============================================================================
# create_bulks.R
#
# Generates one HIV pseudobulk dataset per invocation from the donor split
# written by split_hiv.R. The whole simulation result is kept: the genes x
# samples expression matrix AND the ground-truth proportions, because the
# deep-learning methods are trained supervised on the training pseudobulks.
#
#   task 0-9    train_time_ram/train_bulk_n<N>.rds   (from train_hiv.RDS)
#   task 10-19  test_time_ram/test_bulk_n<N>.rds     (from test_hiv.RDS)
#
#   Rscript create_bulks.R <task_id>
#   Rscript create_bulks.R list
# =============================================================================

rm(list = ls())

suppressPackageStartupMessages({
  library(Seurat)
  library(Matrix)
})

quasar <- list.files(
  "/mnt/ceph-hdd/cold/nhr_ni_starter_26854/bulk_deconvolution/code/quasar_method/quasar_workflow/R",
  full.names = TRUE)
invisible(lapply(quasar, source))

source("time_ram_config.R")

# ---- task table -------------------------------------------------------------
jobs <- rbind(
  data.frame(split = "train", n = SIZES, stringsAsFactors = FALSE),
  data.frame(split = "test",  n = SIZES, stringsAsFactors = FALSE)
)
jobs$task_id <- seq_len(nrow(jobs)) - 1L
# every file gets its own seed; train and test never share one
jobs$seed <- ifelse(jobs$split == "train", 1000L, 2000L) + match(jobs$n, SIZES)

args <- commandArgs(trailingOnly = TRUE)
if (length(args) && identical(tolower(args[[1]]), "list")) {
  print(jobs, row.names = FALSE)
  quit(save = "no", status = 0)
}
task <- suppressWarnings(as.integer(if (length(args)) args[[1]] else
                                      Sys.getenv("SLURM_ARRAY_TASK_ID", "")))
if (is.na(task) || !task %in% jobs$task_id)
  stop("usage: Rscript create_bulks.R <task_id 0-", max(jobs$task_id), "|list>")

job      <- jobs[jobs$task_id == task, ]
split    <- job$split
n_bulks  <- job$n
seed     <- job$seed
out_file <- if (split == "train") train_bulk_file(n_bulks) else test_bulk_file(n_bulks)
dir.create(dirname(out_file), recursive = TRUE, showWarnings = FALSE)

cat(sprintf("split=%s  n_bulk_samples=%d  cells_per_bulk=%d  seed=%d\n",
            split, n_bulks, CELLS_PER_BULK, seed))
cat("output:", out_file, "\n")

# ---- gene selection ---------------------------------------------------------
# N_GENES genes, all with row sums > 0 in both splits so train and test share
# an identical feature space. Deterministic, so every task picks the same genes.
cat("selecting genes\n")
train_obj <- readRDS(SC_TRAIN_FILE)
test_obj  <- readRDS(SC_TEST_FILE)

train_sums <- Matrix::rowSums(train_obj[["RNA"]]$counts)
test_sums  <- Matrix::rowSums(test_obj[["RNA"]]$counts)

shared  <- intersect(names(train_sums), names(test_sums))
nonzero <- shared[train_sums[shared] > 0 & test_sums[shared] > 0]
if (length(nonzero) < N_GENES)
  stop(sprintf("only %d genes are non-empty in both splits, %d requested",
               length(nonzero), N_GENES))

genes <- sort(names(sort(train_sums[nonzero] + test_sums[nonzero],
                         decreasing = TRUE))[seq_len(N_GENES)])
cat(sprintf("kept %d genes\n", length(genes)))

obj <- if (split == "train") train_obj else test_obj
rm(train_obj, test_obj); invisible(gc())

obj <- subset(obj, features = genes)
stopifnot(all(Matrix::rowSums(obj[["RNA"]]$counts) > 0))

celltype_order <- sort(unique(as.character(obj[[CELLTYPE_COLUMN]][, 1])))
cat(sprintf("%d cell types: %s\n", length(celltype_order),
            paste(celltype_order, collapse = ", ")))

# ---- simulate ---------------------------------------------------------------
started <- Sys.time()

sim <- quasar_sim_bulk(
  obj,
  n_bulk_samples          = n_bulks,
  cells_per_bulk          = CELLS_PER_BULK,
  mode                    = "bulk",
  cell_type_column        = CELLTYPE_COLUMN,
  select_ct               = celltype_order,
  dirich_alpha            = 1,
  seet                    = seed,
  return_used_samples     = FALSE,
  return_patient_metadata = FALSE,
  return_signature_matrix = FALSE,
  verbose                 = TRUE
)
rm(obj); invisible(gc())

bulk <- list(
  bulk_expression_profiles = sim$bulk_expression_profiles,
  ground_truth_proportions = sim$ground_truth_proportions,
  cells_per_sample         = sim$cells_per_sample,
  split                    = split,
  seed                     = seed
)
rm(sim); invisible(gc())

cat(sprintf("simulated %d x %d in %.1f min\n",
            nrow(bulk$bulk_expression_profiles), ncol(bulk$bulk_expression_profiles),
            as.numeric(difftime(Sys.time(), started, units = "mins"))))

# ---- export -----------------------------------------------------------------
saveRDS(bulk, out_file, compress = FALSE)
cat(sprintf("wrote %s (%.1f GB)\n", out_file, file.info(out_file)$size / 1024^3))
cat("done\n")
