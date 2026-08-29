#!/usr/bin/env Rscript

rm(list = ls())

suppressPackageStartupMessages({
  library(Seurat)
  library(Matrix)
})

# ---- QUASAR -----------------------------------------------------------------
quasar_files <- list.files(
  "/mnt/ceph-hdd/cold/nhr_ni_starter_26854/bulk_deconvolution/code/quasar_method/quasar_workflow/R",
  full.names = TRUE
)
invisible(lapply(quasar_files, source))

# ---- Paths/settings ----------------------------------------------------------
BASE <- "/mnt/ceph-hdd/cold/nhr_ni_starter_26854/bulk_deconvolution/data/data_derived/dengue/time_ram"

train <- readRDS(file.path(BASE, "train_dengue.RDS"))
test  <- readRDS(file.path(BASE, "test_dengue.RDS"))

N_GENES <- 10000L
SEED <- 123L

# ---- Same 10,000 genes in train and test ------------------------------------
train_sums <- Matrix::rowSums(train[["RNA"]]$counts)
test_sums  <- Matrix::rowSums(test[["RNA"]]$counts)

shared <- intersect(names(train_sums), names(test_sums))
shared <- shared[train_sums[shared] > 0 & test_sums[shared] > 0]

genes <- names(sort(
  train_sums[shared] + test_sums[shared],
  decreasing = TRUE
))[seq_len(N_GENES)]

train <- subset(train, features = genes)
test  <- subset(test,  features = genes)

# ---- Simulate function -------------------------------------------------------
make_bulk <- function(obj, n, file) {

  celltypes <- sort(unique(as.character(obj$cell_type)))

  sim <- quasar_sim_bulk(
    obj,
    n_bulk_samples = n,
    cells_per_bulk = 100,
    mode = "bulk",
    cell_type_column = "cell_type",
    select_ct = celltypes,
    dirich_alpha = 1,
    seet = SEED,
    return_patient_metadata = FALSE,
    return_signature_matrix = FALSE,
    verbose = TRUE
  )

  saveRDS(sim$bulk_expression_profiles, file, compress = FALSE)
}

# ---- Generate ---------------------------------------------------------------
make_bulk(
  train, 10000,
  file.path(BASE, "train_bulk_n10000_trainstandard.rds")
)

make_bulk(
  test, 1000,
  file.path(BASE, "test_bulk_n1000_teststandard.rds")
)

cat("Done.\n")