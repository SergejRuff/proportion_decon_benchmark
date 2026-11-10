source("hp_quasar_common.R")

FINAL_DIR <- file.path(OUT_ROOT, "final_test")
RESULT_DIR <- file.path(FINAL_DIR, "results")
CELLTYPE_DIR <- file.path(FINAL_DIR, "per_celltype")
PRED_DIR <- file.path(FINAL_DIR, "predictions")
METRIC_DIR <- file.path(FINAL_DIR, "metrics")
QUASAR_DIR <- file.path(FINAL_DIR, "quasar_objects")
make_dirs(FINAL_DIR, RESULT_DIR, CELLTYPE_DIR, PRED_DIR, METRIC_DIR, QUASAR_DIR)

FINAL_N_ENSEMBLE <- as.integer(Sys.getenv("FINAL_N_ENSEMBLE", "5"))

tuning_files <- list.files(file.path(OUT_ROOT, "results"), pattern = "^config_[0-9]+\\.tsv$", full.names = TRUE)
if (!length(tuning_files)) stop("No tuning results in ", file.path(OUT_ROOT, "results"), "; run the tuning first.")
tuning <- do.call(rbind, lapply(tuning_files, read.delim, check.names = FALSE))
grid <- build_grid()
search <- search_configs(grid, OUT_ROOT)
tuning <- tuning[tuning$config_id %in% search$config_id, ]
if (!nrow(tuning)) stop("No finished random-search configurations in ", file.path(OUT_ROOT, "results"))
tuning <- tuning[order(tuning$rmse, -tuning$pearson, tuning$jsd), ]
best <- tuning[1, ]
best_cfg <- grid[grid$config_id == best$config_id, ]

if (nrow(best_cfg) != 1L || best_cfg$dropout != best$dropout) {
  stop("Best tuning result (config ", best$config_id, ") does not match the current grid; was the grid changed?")
}

setups <- list(
  tuned = config_hyperparameters(best_cfg),
  default = list()
)

conditions <- expand.grid(test_set = names(TEST_PATHS), setup = names(setups), stringsAsFactors = FALSE)
conditions$name <- paste(conditions$setup, conditions$test_set, sep = "_")

task_id <- task_id_from_args()
if (task_id < 0L || task_id >= nrow(conditions)) {
  log_msg("Task %d is outside 0-%d; nothing to do.", task_id, nrow(conditions) - 1L)
  quit(save = "no", status = 0)
}
cond <- conditions[task_id + 1L, ]
result_file <- file.path(RESULT_DIR, paste0(cond$name, ".tsv"))

log_msg("Final test %s | best tuning config %d (validation RMSE %.4f) | n_ensemble %d",
        cond$name, best$config_id, best$rmse, FINAL_N_ENSEMBLE)
if (file.exists(result_file) && !OVERWRITE) {
  log_msg("Result exists, skipping: %s", result_file)
  quit(save = "no", status = 0)
}

stopifnot(file.exists(TRAIN_PATH), file.exists(TEST_PATHS[[cond$test_set]]), file.exists(TEST_TRUTH_PATH))
train <- read_training()
target <- read_target(TEST_PATHS[[cond$test_set]], TEST_TRUTH_PATH)
log_msg("Test set %s: %d genes x %d samples", cond$test_set, nrow(target$expr), ncol(target$expr))

hyper <- setups[[cond$setup]]
started <- Sys.time()
fit <- run_quasar(target$expr, train, FINAL_N_ENSEMBLE, hyper)
estimate <- extract_mean(fit, colnames(target$expr))
scores <- score(estimate, target$truth)
runtime_min <- as.numeric(difftime(Sys.time(), started, units = "mins"))

saveRDS(slim_quasar(fit), file.path(QUASAR_DIR, paste0(cond$name, "_quasar.rds")))
rm(fit)

describe <- function(h, name) {
  if (!length(h)) return("quasar default")
  if (name == "mixup_lambdas") return(weight_label(h[[name]]))
  if (name == "architectures") return(weight_label(h[[name]][[1]]$dropout))
  format(h[[name]])
}

overall <- data.frame(
  condition = cond$name,
  setup = cond$setup,
  test_set = cond$test_set,
  tuning_config_id = if (cond$setup == "tuned") best$config_id else NA_integer_,
  consistency_weight = describe(hyper, "mixup_lambdas"),
  alignment_weight = describe(hyper, "ot_weight"),
  lr = describe(hyper, "lr"),
  batch_size = describe(hyper, "batch_size"),
  dropout = describe(hyper, "architectures"),
  scores$overall,
  n_ensemble = FINAL_N_ENSEMBLE,
  seed = SEED,
  runtime_min = round(runtime_min, 2)
)

saveRDS(c(list(condition = overall), scores$metrics), file.path(METRIC_DIR, paste0(cond$name, "_metrics.rds")))
write_tsv(cbind(condition = cond$name, scores$per_celltype), file.path(CELLTYPE_DIR, paste0(cond$name, ".tsv")))
write_tsv(data.frame(sample = rownames(estimate), estimate, check.names = FALSE),
          file.path(PRED_DIR, paste0(cond$name, "_quasar_mean.tsv")))
write_tsv(overall, result_file)

log_msg("%s done in %.1f min | RMSE %.4f | Pearson %.4f | JSD %.4f", cond$name, runtime_min,
        overall$rmse, overall$pearson, overall$jsd)

done <- list.files(RESULT_DIR, pattern = "\\.tsv$", full.names = TRUE)
summary_table <- do.call(rbind, lapply(done, read.delim, check.names = FALSE))
write_tsv(summary_table[order(summary_table$test_set, summary_table$setup), ],
          file.path(FINAL_DIR, "final_test_results.tsv"))
saveRDS(list(results = summary_table, best_tuning_config = best, created = format(Sys.time())),
        file.path(FINAL_DIR, "final_test_results.rds"))
