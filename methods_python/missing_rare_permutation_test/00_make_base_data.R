rm(list = ls())

# Shared base data for all benchmarks, simulated with the fixed quasar_sim_bulk:
#   - base training pseudobulks (complete reference)
#   - base test pseudobulks (unchanged = baseline for noise, shift and missing)
#   - rarity baseline test set (same simulator as 03, no forced rare type)
# Writes manifest_baseline.tsv with the two baseline tasks.

suppressPackageStartupMessages({
  library(Matrix)
  library(SeuratObject)
})
source("bench_helpers.R")
source_quasar_io()

dir.create(BASE_DIR, recursive = TRUE, showWarnings = FALSE)

# --- filtered single-cell references -----------------------------------------
prepare_sc <- function(src, dst, label) {
  if (file.exists(dst)) {
    log_msg("%s reference present: %s", label, dst)
    return(readRDS(dst))
  }
  stopifnot(file.exists(src))
  sc <- readRDS(src)
  stopifnot(all(c(CELLTYPE_COL, PATIENT_COL) %in% colnames(sc[[]])))
  sc <- filter_small_donor_groups(sc)
  sc[[CELLTYPE_COL]] <- factor(as.character(sc[[CELLTYPE_COL]][, 1]))
  log_msg("%s reference: %d genes x %d cells", label, nrow(sc), ncol(sc))
  print(table(sc[[CELLTYPE_COL]][, 1]))
  saveRDS(sc, dst)
  sc
}

sc_train <- prepare_sc(SC_TRAIN, BASE_SC_TRAIN, "train")
sc_test  <- prepare_sc(SC_TEST,  BASE_SC_TEST,  "test")

# --- base training pseudobulks -------------------------------------------------
# Same settings as the reduced references in 02 (n = cell types x 1000,
# 500 cells, donor-aware, seed SEED); only the reference content differs.
if (!outputs_exist(BASE_TRAIN_RDS, BASE_TRAIN_H5AD, label = "base training set")) {
  pb <- quasar_sim_bulk(
    sc_train,
    n_bulk_samples          = NULL,
    cells_per_bulk          = TRAIN_CELLS_PER_BULK,
    cell_type_column        = CELLTYPE_COL,
    patient_id_column       = PATIENT_COL,
    seet                    = SEED,
    return_used_samples     = TRUE,
    return_patient_metadata = TRUE,
    verbose                 = TRUE
  )
  check_pseudobulk(pb, sc_counts(sc_train), sc_celltypes(sc_train), "base training set")
  saveRDS(pb, BASE_TRAIN_RDS)
  export_bulk_h5ad(pb, BASE_TRAIN_H5AD, with_fractions = TRUE)
  rm(pb); gc(verbose = FALSE)
}

# --- base test pseudobulks (baseline) ------------------------------------------
if (!outputs_exist(BASE_TEST_RDS, BASE_TEST_H5AD, label = "base test set")) {
  pb <- quasar_sim_bulk(
    sc_test,
    n_bulk_samples          = TEST_N_SAMPLES,
    cells_per_bulk          = TEST_CELLS_PER_BULK,
    cell_type_column        = CELLTYPE_COL,
    patient_id_column       = PATIENT_COL,
    seet                    = SEED + 1L,
    return_used_samples     = TRUE,
    return_patient_metadata = TRUE,
    verbose                 = TRUE
  )
  check_pseudobulk(pb, sc_counts(sc_test), sc_celltypes(sc_test), "base test set")
  saveRDS(pb, BASE_TEST_RDS)
  export_bulk_h5ad(pb, BASE_TEST_H5AD)
  rm(pb); gc(verbose = FALSE)
}

# --- rarity baseline (no forced rare cell type) --------------------------------
if (!outputs_exist(RARE_BASE_RDS, RARE_BASE_H5AD, label = "rarity baseline")) {
  counts <- sc_counts(sc_test)
  pb <- sim_rare_bulk(counts, as.character(sc_test[[CELLTYPE_COL]][, 1]),
                      as.character(sc_test[[PATIENT_COL]][, 1]), level = NULL,
                      n_samples = RARE_N_SAMPLES, cells_per_bulk = RARE_CELLS_PER_BULK,
                      seed = SEED + 2L)
  check_pseudobulk(pb, counts, sc_celltypes(sc_test), "rarity baseline")
  saveRDS(pb, RARE_BASE_RDS)
  export_bulk_h5ad(pb, RARE_BASE_H5AD)
  rm(pb, counts); gc(verbose = FALSE)
}

write_manifest(list(
  manifest_row("baseline", "baseline_test", BASE_TEST_RDS, BASE_TEST_H5AD),
  manifest_row("baseline", "baseline_rare", RARE_BASE_RDS, RARE_BASE_H5AD)
), "baseline")
