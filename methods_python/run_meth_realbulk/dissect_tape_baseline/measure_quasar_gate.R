#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(torch)
})

quasar_files <- list.files("/home/sergej/Schreibtisch/program/quasar/R", pattern = "\\.R$", full.names = TRUE)
invisible(lapply(quasar_files, source))

DATA_ROOT <- "/home/sergej/Schreibtisch/program/10_compare_deconvolution_methods/analysis/data_derived/real_bulk_pbmc_8k"
PB_PATH <- file.path(DATA_ROOT, "pseudo_bulk_train", "pbmc_healthy_pb.RDS")
GT_DIR <- file.path(DATA_ROOT, "bulk", "rds_files")
OUT_DIR <- "/home/sergej/Schreibtisch/program/proportion_decon_benchmark/methods_python/run_meth_realbulk/dissect_tape_baseline/output"
OUT_FILE <- file.path(OUT_DIR, "realbulk_quasar_gate_distance.csv")

SEEDS <- as.integer(strsplit(Sys.getenv("GATE_SEEDS", "1,2,3"), ",")[[1]])
N_STEPS <- 500L
DATASET_ORDER <- c("gse107011", "gse107572", "gse107990", "gse120502", "gse193141", "gse65133", "sdy67_scaden", "sdy67")

train_defaults <- formals(quasar_train)
batch_size <- as.integer(eval(train_defaults$batch_size))
probe_epochs <- eval(train_defaults$gate_probe_epochs)
threshold <- eval(train_defaults$gate_threshold)
warmup <- eval(train_defaults$mixup_warmup)

ref <- readRDS(PB_PATH)
probe_end <- ceiling(probe_epochs * ncol(ref$bulk_expression_profiles) / batch_size) + 1
if (floor(N_STEPS * warmup) <= probe_end) stop("The MixUp warm-up would end before the gate decides; raise N_STEPS.")

gt_files <- list.files(GT_DIR, pattern = "\\.rds$", full.names = TRUE, ignore.case = TRUE)
names(gt_files) <- tolower(tools::file_path_sans_ext(basename(gt_files)))
gt_files <- gt_files[intersect(DATASET_ORDER, names(gt_files))]

done <- if (file.exists(OUT_FILE)) utils::read.csv(OUT_FILE, stringsAsFactors = FALSE) else NULL

for (ds in names(gt_files)) {
  bulk <- readRDS(gt_files[[ds]])
  for (seed in SEEDS) {
    if (!is.null(done) && any(done$dataset == ds & done$seed == seed)) next
    started <- Sys.time()
    fit <- suppressWarnings(quasar(
      bulk_e = bulk$bulk_expression_profiles, ref = ref, n_ensemble = 1L, seed_num = seed,
      n_steps = N_STEPS, retrain_fraction = 0, shap = FALSE, verbose = 0
    ))
    member <- fit$model$members[[1]]
    row <- data.frame(
      dataset = ds, seed = seed, gate_distance = member$gate_distance, gate_open = isTRUE(member$gate_open),
      threshold = threshold, batch_size = batch_size, probe_end_step = probe_end, n_real = ncol(bulk$bulk_expression_profiles),
      minutes = round(as.numeric(difftime(Sys.time(), started, units = "mins")), 2), stringsAsFactors = FALSE
    )
    done <- rbind(done, row)
    utils::write.csv(done, OUT_FILE, row.names = FALSE)
    message(sprintf("[GATE] %-13s seed %d | distance %.3f | alignment %s | %.1f min", ds, seed, row$gate_distance,
                    if (row$gate_open) "ON" else "OFF", row$minutes))
    rm(fit, member)
    gc(verbose = FALSE)
  }
}
message("[DONE] ", OUT_FILE)
