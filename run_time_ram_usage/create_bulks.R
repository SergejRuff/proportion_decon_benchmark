#!/usr/bin/env Rscript
# =============================================================================
# create_bulks.R
#
# Generates one pseudobulk dataset per invocation and writes only the
# genes x samples expression matrix.
#
#   Rscript create_bulks.R <split> <n_bulk_samples>
#     e.g. Rscript create_bulks.R train 100000
#          Rscript create_bulks.R test  1000000
# =============================================================================

rm(list = ls())

suppressPackageStartupMessages({
  library(Seurat)
  library(Matrix)
})

# ---- source quasar ----------------------------------------------------------
quasar <- list.files(
  "/mnt/ceph-hdd/cold/nhr_ni_starter_26854/bulk_deconvolution/code/quasar_method/quasar_workflow/R",
  full.names = TRUE)
invisible(lapply(quasar, source))

# ---- settings ---------------------------------------------------------------
BASE_DIR <- "/mnt/ceph-hdd/cold/nhr_ni_starter_26854/bulk_deconvolution/data/data_derived/dengue/time_ram"

TRAIN_FILE <- file.path(BASE_DIR, "train_dengue.RDS")
TEST_FILE  <- file.path(BASE_DIR, "test_dengue.RDS")
TRAIN_OUT  <- file.path(BASE_DIR, "train_time_ram")
TEST_OUT   <- file.path(BASE_DIR, "test_time_ram")

N_GENES        <- 10000L
CELLS_PER_BULK <- 100L
SEED           <- 123L

# ---- arguments --------------------------------------------------------------
args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 2L) stop("usage: Rscript create_bulks.R <train|test> <n_bulk_samples>")
split    <- tolower(args[[1]])
n_bulks  <- as.integer(args[[2]])
if (!split %in% c("train", "test")) stop("split must be 'train' or 'test'")

out_dir <- if (split == "train") TRAIN_OUT else TEST_OUT
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
out_file <- file.path(out_dir, sprintf("%s_bulk_n%d.rds", split, n_bulks))

cat(sprintf("split=%s  n_bulk_samples=%d  cells_per_bulk=%d\n",
            split, n_bulks, CELLS_PER_BULK))
cat("output:", out_file, "\n")

# ---- gene selection ---------------------------------------------------------
# 10,000 genes, all with row sums > 0 in both splits so train and test share an
# identical feature space.
cat("selecting genes\n")
train_obj <- readRDS(TRAIN_FILE)
test_obj  <- readRDS(TEST_FILE)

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

deng <- if (split == "train") train_obj else test_obj
rm(train_obj, test_obj); invisible(gc())

deng <- subset(deng, features = genes)
stopifnot(all(Matrix::rowSums(deng[["RNA"]]$counts) > 0))

celltype_order <- sort(unique(as.character(deng$cell_type)))
cat(sprintf("%d cell types: %s\n", length(celltype_order),
            paste(celltype_order, collapse = ", ")))

# ---- simulate ---------------------------------------------------------------
started <- Sys.time()

sim <- quasar_sim_bulk(
  deng,
  n_bulk_samples          = n_bulks,
  cells_per_bulk          = CELLS_PER_BULK,
  mode                    = "bulk",
  cell_type_column        = "cell_type",
  select_ct               = celltype_order,
  dirich_alpha            = 1,
  seet                    = SEED,
  return_patient_metadata = FALSE,
  return_signature_matrix = FALSE,
  verbose                 = TRUE
)

bulk_expression <- sim$bulk_expression_profiles
rm(sim, deng); invisible(gc())

cat(sprintf("simulated %d x %d in %.1f min\n",
            nrow(bulk_expression), ncol(bulk_expression),
            as.numeric(difftime(Sys.time(), started, units = "mins"))))

# ---- export -----------------------------------------------------------------
saveRDS(bulk_expression, out_file, compress = FALSE)
cat(sprintf("wrote %s (%.1f GB)\n", out_file,
            file.info(out_file)$size / 1024^3))
cat("done\n")