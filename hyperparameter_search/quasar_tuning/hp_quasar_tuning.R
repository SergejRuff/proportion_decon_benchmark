source("hp_quasar_common.R")

RESULT_DIR <- file.path(OUT_ROOT, "results")
CELLTYPE_DIR <- file.path(OUT_ROOT, "per_celltype")
PRED_DIR <- file.path(OUT_ROOT, "predictions")
METRIC_DIR <- file.path(OUT_ROOT, "metrics")
QUASAR_DIR <- file.path(OUT_ROOT, "quasar_objects")
FAILED_DIR <- file.path(OUT_ROOT, "failed")
make_dirs(OUT_ROOT, RESULT_DIR, CELLTYPE_DIR, PRED_DIR, METRIC_DIR, QUASAR_DIR, FAILED_DIR)

N_ENSEMBLE <- 1L
CONFIGS_PER_TASK <- as.integer(Sys.getenv("CONFIGS_PER_TASK", "4"))

grid <- build_grid()
grid_file <- file.path(OUT_ROOT, "hyperparameter_grid.tsv")
if (!file.exists(grid_file)) write_tsv(grid, grid_file)

run_info_file <- file.path(OUT_ROOT, "run_info.rds")
if (!file.exists(run_info_file)) {
  saveRDS(list(
    grid = grid,
    consistency_weights = CONSISTENCY_WEIGHTS,
    train_path = TRAIN_PATH,
    target_path = TARGET_PATH,
    truth_path = TRUTH_PATH,
    n_ensemble = N_ENSEMBLE,
    seed = SEED,
    n_steps = if (is.na(N_STEPS)) "quasar default" else N_STEPS,
    quasar_object_content = if (SAVE_FULL_QUASAR) "complete" else
      "without copies of the input data (bulks, pb, model$background, large train_args); inputs are train_path / target_path",
    created = format(Sys.time())
  ), run_info_file)
}

n_tasks <- ceiling(nrow(grid) / CONFIGS_PER_TASK)
task_id <- task_id_from_args()
if (task_id < 0L || task_id >= n_tasks) {
  log_msg("Task %d is outside 0-%d (%d configurations, %d per task); nothing to do.",
          task_id, n_tasks - 1L, nrow(grid), CONFIGS_PER_TASK)
  quit(save = "no", status = 0)
}

config_ids <- seq.int(task_id * CONFIGS_PER_TASK + 1L,
                      min(nrow(grid), (task_id + 1L) * CONFIGS_PER_TASK))

config_tag <- function(id) sprintf("config_%04d", id)
result_file <- function(id) file.path(RESULT_DIR, paste0(config_tag(id), ".tsv"))

todo <- config_ids[OVERWRITE | !file.exists(result_file(config_ids))]
log_msg("Task %d of %d: configurations %s; %d still to run",
        task_id, n_tasks, paste(config_ids, collapse = ", "), length(todo))
if (!length(todo)) quit(save = "no", status = 0)

stopifnot(file.exists(TRAIN_PATH), file.exists(TARGET_PATH), file.exists(TRUTH_PATH))

train <- read_training()
target <- read_target(TARGET_PATH, TRUTH_PATH)

log_msg("Training pseudobulks: %d genes x %d samples", nrow(train$bulk_expression_profiles),
        ncol(train$bulk_expression_profiles))
log_msg("Target (augmented validation): %d genes x %d samples", nrow(target$expr), ncol(target$expr))
log_msg("Cell types: %s", paste(colnames(target$truth), collapse = ", "))

for (id in todo) {
  cfg <- grid[grid$config_id == id, ]
  consistency <- CONSISTENCY_WEIGHTS[[cfg$consistency_index]]
  log_msg("==== %s | consistency weight = c(%s) | alignment weight = %s | lr = %s | batch_size = %d ====",
          config_tag(id), paste(consistency, collapse = ", "), cfg$alignment_weight, format(cfg$lr), cfg$batch_size)
  started <- Sys.time()

  outcome <- tryCatch({
    fit <- run_quasar(target$expr, train, N_ENSEMBLE, list(
      mixup_lambdas = consistency,
      ot_weight = cfg$alignment_weight,
      lr = cfg$lr,
      batch_size = as.integer(cfg$batch_size)
    ))
    estimate <- extract_mean(fit, colnames(target$expr))
    scores <- score(estimate, target$truth)
    saveRDS(slim_quasar(fit), file.path(QUASAR_DIR, paste0(config_tag(id), "_quasar.rds")))
    rm(fit)
    list(estimate = estimate, scores = scores)
  }, error = function(e) e)

  runtime_min <- as.numeric(difftime(Sys.time(), started, units = "mins"))

  if (inherits(outcome, "error")) {
    log_msg("%s failed after %.1f min: %s", config_tag(id), runtime_min, conditionMessage(outcome))
    writeLines(c(config_tag(id), conditionMessage(outcome)),
               file.path(FAILED_DIR, paste0(config_tag(id), ".txt")))
    next
  }

  overall <- cbind(cfg[, c("config_id", "consistency_weight", "alignment_weight", "lr", "batch_size")],
                   outcome$scores$overall,
                   n_ensemble = N_ENSEMBLE, seed = SEED, runtime_min = round(runtime_min, 2))
  per_ct <- cbind(config_id = id, outcome$scores$per_celltype)
  pred <- data.frame(sample = rownames(outcome$estimate), outcome$estimate, check.names = FALSE)

  saveRDS(c(list(config = cfg, consistency_weight = consistency), outcome$scores$metrics),
          file.path(METRIC_DIR, paste0(config_tag(id), "_metrics.rds")))
  write_tsv(per_ct, file.path(CELLTYPE_DIR, paste0(config_tag(id), ".tsv")))
  write_tsv(pred, file.path(PRED_DIR, paste0(config_tag(id), "_quasar_mean.tsv")))
  write_tsv(overall, result_file(id))
  unlink(file.path(FAILED_DIR, paste0(config_tag(id), ".txt")))

  log_msg("%s done in %.1f min | RMSE %.4f | Pearson %.4f | JSD %.4f", config_tag(id), runtime_min,
          overall$rmse, overall$pearson, overall$jsd)

  rm(outcome)
  gc(verbose = FALSE)
}

log_msg("Task %d finished", task_id)
