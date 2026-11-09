rm(list = ls())

# Missing cell type: one reduced training reference per cell type, evaluated
# on the base test set. The complete-reference result is the baseline task
# "baseline_test" (same base test set, training on all cell types with the
# same simulation settings).

suppressPackageStartupMessages({
  library(Matrix)
  library(SeuratObject)
})
source("bench_helpers.R")
source_quasar_io()
require_base_data()

ct_tag <- function(x) gsub("^_+|_+$", "", gsub("[^A-Za-z0-9]+", "_", x))

sc <- readRDS(BASE_SC_TRAIN)
ct_all <- as.character(sc[[CELLTYPE_COL]][, 1])
cts    <- sort(unique(ct_all[!is.na(ct_all) & nzchar(ct_all)]))
tags   <- ct_tag(cts)
if (anyDuplicated(tags)) stop("cell type names collide after sanitising: ",
                              paste(cts[duplicated(tags)], collapse = ", "))

log_msg("reference: %d genes x %d cells", nrow(sc), ncol(sc))
log_msg("cell types (%d): %s", length(cts), paste(cts, collapse = ", "))

rows <- list()
for (i in seq_along(cts)) {
  ct       <- cts[i]
  scenario <- paste0("minus_", tags[i])
  out_dir  <- file.path(BENCH_DATA, "missing", scenario)
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

  sc_file <- file.path(out_dir, "sc_ref.RDS")
  pb_rds  <- file.path(out_dir, "train_bulk.rds")
  pb_h5ad <- file.path(out_dir, "train_bulk.h5ad")

  log_msg("[%d/%d] removing '%s' -> %s", i, length(cts), ct, out_dir)

  if (!outputs_exist(sc_file, pb_rds, pb_h5ad, label = scenario)) {
    sub <- sc[, ct_all != ct]
    sub[[CELLTYPE_COL]] <- factor(as.character(sub[[CELLTYPE_COL]][, 1]))
    saveRDS(sub, sc_file)

    pb <- quasar_sim_bulk(
      sub,
      n_bulk_samples          = NULL,
      cells_per_bulk          = TRAIN_CELLS_PER_BULK,
      cell_type_column        = CELLTYPE_COL,
      patient_id_column       = PATIENT_COL,
      seet                    = SEED,
      return_used_samples     = TRUE,
      return_patient_metadata = TRUE,
      verbose                 = TRUE
    )
    pb$missing_celltype <- ct
    stopifnot(!ct %in% colnames(pb$ground_truth_proportions))
    check_pseudobulk(pb, sc_counts(sub), sc_celltypes(sub), scenario)

    saveRDS(pb, pb_rds)
    export_bulk_h5ad(pb, pb_h5ad, with_fractions = TRUE)
    rm(sub, pb); gc(verbose = FALSE)
  }

  rows[[length(rows) + 1L]] <- manifest_row(scenario, scenario, BASE_TEST_RDS, BASE_TEST_H5AD,
                                            train_rds = pb_rds, train_h5ad = pb_h5ad,
                                            sc_rds = sc_file)
}

write.table(data.frame(scenario = paste0("minus_", tags), missing_celltype = cts),
            file.path(BENCH_DATA, "missing", "missing_celltypes.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)

write_manifest(rows, "missing")
