rm(list = ls())

# Rarity: one randomly designated cell type per sample is fixed at a given
# proportion. One run per level. The baseline (same simulator, no forced
# rare type) is task "baseline_rare" in manifest_baseline.tsv.

suppressPackageStartupMessages({
  library(Matrix)
  library(SeuratObject)
})
source("bench_helpers.R")
source_quasar_io()
require_base_data()

RARE_LEVELS <- c(0.001, 0.002, 0.004, 0.006, 0.008, 0.01, 0.03, 0.05, 0.07, 0.1)

out_rds  <- file.path(BENCH_DATA, "rare", "rds")
out_h5ad <- file.path(BENCH_DATA, "rare", "h5ad")
for (d in c(out_rds, out_h5ad)) dir.create(d, recursive = TRUE, showWarnings = FALSE)

sc <- readRDS(BASE_SC_TEST)
counts     <- sc_counts(sc)
cell_types <- as.character(sc[[CELLTYPE_COL]][, 1])
donors     <- as.character(sc[[PATIENT_COL]][, 1])
type_map   <- sc_celltypes(sc)
rm(sc); gc(verbose = FALSE)

log_msg("test reference: %d genes x %d cells", nrow(counts), ncol(counts))

rows <- list()
for (l in seq_along(RARE_LEVELS)) {
  level <- RARE_LEVELS[l]
  ds    <- sprintf("rare%04.1fpct", 100 * level)
  seed  <- SEED + 10L * l
  rds_file  <- file.path(out_rds,  paste0(ds, ".rds"))
  h5ad_file <- file.path(out_h5ad, paste0(ds, ".h5ad"))

  if (!outputs_exist(rds_file, h5ad_file, label = ds)) {
    log_msg("%s: one cell type fixed at %.1f%% per sample, seed %d", ds, 100 * level, seed)
    bulk <- sim_rare_bulk(counts, cell_types, donors, level,
                          n_samples = RARE_N_SAMPLES,
                          cells_per_bulk = RARE_CELLS_PER_BULK, seed = seed)
    gt <- bulk$ground_truth_proportions
    stopifnot(all(abs(gt[cbind(seq_len(nrow(gt)), match(bulk$rare_celltype, colnames(gt)))] - level) < 1e-12))
    check_pseudobulk(bulk, counts, type_map, ds)
    saveRDS(bulk, rds_file)
    export_bulk_h5ad(bulk, h5ad_file)
    rm(bulk); gc(verbose = FALSE)
  }

  rows[[length(rows) + 1L]] <- manifest_row("rare", ds, rds_file, h5ad_file)
}

write_manifest(rows, "rare")
