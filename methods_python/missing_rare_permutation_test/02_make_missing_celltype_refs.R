rm(list = ls())

suppressPackageStartupMessages({
  library(Matrix)
  library(SeuratObject)
})

source("bench_helpers.R")
source_quasar_io()

CELLTYPE_COL   <- "cell_type"
PATIENT_COL    <- "donor_id"
CELLS_PER_BULK <- 500
SEED           <- 100

ct_tag <- function(x) gsub("^_+|_+$", "", gsub("[^A-Za-z0-9]+", "_", x))

stopifnot(file.exists(SC_TRAIN), file.exists(TRAIN_RDS))

test_files <- list_test_runs()
test_names <- tools::file_path_sans_ext(basename(test_files))
test_h5ad  <- file.path(TEST_H5AD_DIR, paste0(test_names, ".h5ad"))

if (!all(file.exists(test_h5ad))) {
  stop("Missing test h5ad files:\n",
       paste(test_h5ad[!file.exists(test_h5ad)], collapse = "\n"))
}

sc <- readRDS(SC_TRAIN)

stopifnot(all(c(CELLTYPE_COL, PATIENT_COL) %in% colnames(sc[[]])))

ct_all <- as.character(sc[[CELLTYPE_COL]][, 1])
cts    <- sort(unique(ct_all[!is.na(ct_all) & nzchar(ct_all)]))
tags   <- ct_tag(cts)

if (anyDuplicated(tags)) stop("cell type names collide after sanitising: ",
                              paste(cts[duplicated(tags)], collapse = ", "))

log_msg("reference: %d genes x %d cells", nrow(sc), ncol(sc))
log_msg("cell types (%d): %s", length(cts), paste(cts, collapse = ", "))
print(table(ct_all))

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
    sub <- sc[, !is.na(ct_all) & ct_all != ct]
    sub[[CELLTYPE_COL]] <- factor(as.character(sub[[CELLTYPE_COL]][, 1]))

    log_msg("  reduced reference: %d genes x %d cells, %d cell types",
            nrow(sub), ncol(sub), nlevels(sub[[CELLTYPE_COL]][, 1]))

    saveRDS(sub, sc_file)

    pb <- quasar_sim_bulk(
      sub,
      n_bulk_samples          = NULL,
      cells_per_bulk          = CELLS_PER_BULK,
      cell_type_column        = CELLTYPE_COL,
      patient_id_column       = PATIENT_COL,
      seet                    = SEED,
      return_used_samples     = TRUE,
      return_patient_metadata = TRUE,
      verbose                 = TRUE
    )
    pb$missing_celltype <- ct

    stopifnot(!ct %in% colnames(pb$ground_truth_proportions))

    saveRDS(pb, pb_rds)
    export_bulk_h5ad(pb, pb_h5ad, with_fractions = TRUE)

    rm(sub, pb); gc(verbose = FALSE)
  }

  for (k in seq_along(test_files)) {
    rows[[length(rows) + 1L]] <- list(
      scenario   = scenario,
      run        = k,
      dataset    = paste0(scenario, "_", test_names[k]),
      train_rds  = pb_rds,
      train_h5ad = pb_h5ad,
      sc_rds     = sc_file,
      test_rds   = test_files[k],
      test_h5ad  = test_h5ad[k]
    )
  }
}

write.table(data.frame(scenario = paste0("minus_", tags), missing_celltype = cts),
            file.path(BENCH_DATA, "missing", "missing_celltypes.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)

write_manifest(rows, "missing")
