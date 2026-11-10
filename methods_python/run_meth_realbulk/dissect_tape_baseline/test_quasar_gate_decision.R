#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(torch)
})

quasar_files <- list.files("/home/sergej/Schreibtisch/program/quasar/R", pattern = "\\.R$", full.names = TRUE)
invisible(lapply(quasar_files, source))
source("/home/sergej/Schreibtisch/program/proportion_decon_benchmark/calculate_metrics/help_met.R")

DATA_ROOT <- "/home/sergej/Schreibtisch/program/10_compare_deconvolution_methods/analysis/data_derived/real_bulk_pbmc_8k"
PB_PATH <- file.path(DATA_ROOT, "pseudo_bulk_train", "pbmc_healthy_pb.RDS")
GT_DIR <- file.path(DATA_ROOT, "bulk", "rds_files")
OUT_DIR <- "/home/sergej/Schreibtisch/program/proportion_decon_benchmark/methods_python/run_meth_realbulk/dissect_tape_baseline/output/quasar_gate_test"
RESULT_FILE <- file.path(OUT_DIR, "quasar_gate_test_results.csv")
dir.create(file.path(OUT_DIR, "predictions"), recursive = TRUE, showWarnings = FALSE)

SEED <- as.integer(Sys.getenv("GATE_TEST_SEED", "1"))
DATASETS <- strsplit(Sys.getenv("GATE_TEST_DATASETS",
  "gse107572,sdy67_scaden,gse65133,gse193141,sdy67,gse120502,gse107011,gse107990"), ",")[[1]]
N_STEPS <- suppressWarnings(as.integer(Sys.getenv("GATE_TEST_STEPS", "")))
STEP_ARGS <- if (is.na(N_STEPS)) list() else list(n_steps = N_STEPS)
ARMS <- list(always_on = list(gate_threshold = NULL), always_off = list(gate_threshold = 1e-9))

norm_ct <- function(x) tolower(trimws(gsub("[._]", " ", x)))

score <- function(pred, truth) {
  colnames(pred) <- norm_ct(colnames(pred))
  colnames(truth) <- norm_ct(colnames(truth))
  ct <- intersect(colnames(truth), colnames(pred))
  s <- intersect(rownames(truth), rownames(pred))
  m <- split_quasar_metrics(quasar_prop_metrics(pred[s, ct, drop = FALSE], truth[s, ct, drop = FALSE], epsilon = 1e-12))
  list(
    overall = data.frame(rmse = m$mean[["cell_type_rmse"]], pearson = m$mean[["pearson_celltype_cor"]],
                         jsd = m$mean[["per_sample_jsd"]]),
    per_ct = data.frame(celltype = names(m$values$cell_type_rmse), rmse = as.numeric(m$values$cell_type_rmse),
                        pearson = as.numeric(m$values$pearson_celltype_cor[names(m$values$cell_type_rmse)]))
  )
}

ref <- readRDS(PB_PATH)
gt_files <- list.files(GT_DIR, pattern = "\\.rds$", full.names = TRUE, ignore.case = TRUE)
names(gt_files) <- tolower(tools::file_path_sans_ext(basename(gt_files)))

done <- if (file.exists(RESULT_FILE)) utils::read.csv(RESULT_FILE, stringsAsFactors = FALSE) else NULL

set.seed(SEED)
for (ds in DATASETS) {
  bulk <- readRDS(gt_files[[ds]])
  truth <- as.matrix(bulk$ground_truth_proportions)
  for (arm in names(ARMS)) {
    if (!is.null(done) && any(done$dataset == ds & done$arm == arm & done$seed == SEED)) next
    started <- Sys.time()
    fit <- suppressWarnings(do.call(quasar, c(list(
      bulk_e = bulk$bulk_expression_profiles, ref = ref, n_ensemble = 1L, seed_num = SEED,
      retrain_fraction = 0, shap = FALSE, verbose = 0
    ), ARMS[[arm]], STEP_ARGS)))
    member <- fit$model$members[[1]]
    pred <- as.matrix(fit$cell_proportions)
    sc <- score(pred, truth)
    row <- data.frame(dataset = ds, arm = arm, seed = SEED, gate_open = isTRUE(member$gate_open),
                      gate_distance = if (is.null(member$gate_distance)) NA_real_ else member$gate_distance,
                      sc$overall, n_real = ncol(bulk$bulk_expression_profiles),
                      minutes = round(as.numeric(difftime(Sys.time(), started, units = "mins")), 1),
                      stringsAsFactors = FALSE)
    done <- rbind(done, row)
    utils::write.csv(done, RESULT_FILE, row.names = FALSE)
    utils::write.csv(data.frame(dataset = ds, arm = arm, seed = SEED, sc$per_ct),
                     file.path(OUT_DIR, "predictions", sprintf("%s_%s_seed%d_per_celltype.csv", ds, arm, SEED)), row.names = FALSE)
    utils::write.csv(data.frame(sample = rownames(pred), pred, check.names = FALSE),
                     file.path(OUT_DIR, "predictions", sprintf("%s_%s_seed%d_predictions.csv", ds, arm, SEED)), row.names = FALSE)
    message(sprintf("[RUN] %-13s %-10s | alignment %s | RMSE %.4f | Pearson %.3f | JSD %.4f | %.1f min",
                    ds, arm, if (row$gate_open) "ON " else "OFF", row$rmse, row$pearson, row$jsd, row$minutes))
    rm(fit, member, pred)
    gc(verbose = FALSE)
  }
  pair <- done[done$dataset == ds & done$seed == SEED, ]
  if (nrow(pair) == 2) {
    on <- pair[pair$arm == "always_on", ]
    off <- pair[pair$arm == "always_off", ]
    message(sprintf("[PAIR] %-13s RMSE on %.4f vs off %.4f -> alignment %s by %.4f", ds, on$rmse, off$rmse,
                    if (on$rmse < off$rmse) "HELPS" else "HURTS", abs(on$rmse - off$rmse)))
  }
}
message("[DONE] ", RESULT_FILE)
