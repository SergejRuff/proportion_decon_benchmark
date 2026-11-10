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
IMPORT_PREVIOUS <- !identical(toupper(trimws(Sys.getenv("IMPORT_PREVIOUS", "TRUE"))), "FALSE")
NO_DROPOUT <- weight_label(DROPOUTS[[1]])

grid <- build_grid()
grid_file <- file.path(OUT_ROOT, "hyperparameter_grid.tsv")
if (!file.exists(grid_file)) write_tsv(grid, grid_file)
search <- search_configs(grid, OUT_ROOT)

search_info_file <- file.path(OUT_ROOT, "random_search_info.rds")
if (!file.exists(search_info_file)) {
  saveRDS(list(
    method = "random search over the full hyperparameter grid; the QUASAR default is always included",
    n_configs = nrow(search),
    grid_size = nrow(grid),
    search_seed = SEARCH_SEED,
    quasar_default = quasar_default_setting(),
    default_config_id = search$config_id[search$is_default],
    config_ids = search$config_id,
    created = format(Sys.time())
  ), search_info_file)
}

run_info_file <- file.path(OUT_ROOT, "run_info.rds")
if (!file.exists(run_info_file)) {
  saveRDS(list(
    grid = grid,
    consistency_weights = CONSISTENCY_WEIGHTS,
    dropouts = DROPOUTS,
    encoder_dims = ENCODER_DIMS,
    predictor_dims = PREDICTOR_DIMS,
    train_path = TRAIN_PATH,
    target_path = TARGET_PATH,
    truth_path = TRUTH_PATH,
    previous_root = if (IMPORT_PREVIOUS) PREVIOUS_ROOT else NA_character_,
    n_ensemble = N_ENSEMBLE,
    seed = SEED,
    n_steps = if (is.na(N_STEPS)) "quasar default" else N_STEPS,
    quasar_object_content = if (SAVE_FULL_QUASAR) "complete" else
      "without copies of the input data (bulks, pb, model$background, large train_args); inputs are train_path / target_path",
    created = format(Sys.time())
  ), run_info_file)
}

n_tasks <- ceiling(nrow(search) / CONFIGS_PER_TASK)
task_id <- task_id_from_args()
if (task_id < 0L || task_id >= n_tasks) {
  log_msg("Task %d is outside 0-%d (%d random-search configurations, %d per task); nothing to do.",
          task_id, n_tasks - 1L, nrow(search), CONFIGS_PER_TASK)
  quit(save = "no", status = 0)
}

config_ids <- search$config_id[seq.int(task_id * CONFIGS_PER_TASK + 1L,
                                       min(nrow(search), (task_id + 1L) * CONFIGS_PER_TASK))]

config_tag <- function(id) sprintf("config_%04d", id)
result_file <- function(id) file.path(RESULT_DIR, paste0(config_tag(id), ".tsv"))

previous_grid <- NULL
if (IMPORT_PREVIOUS && file.exists(file.path(PREVIOUS_ROOT, "hyperparameter_grid.tsv"))) {
  previous_grid <- read.delim(file.path(PREVIOUS_ROOT, "hyperparameter_grid.tsv"), check.names = FALSE)
}

previous_match <- function(cfg) {
  if (is.null(previous_grid) || cfg$dropout != NO_DROPOUT) return(NULL)
  hit <- previous_grid[previous_grid$consistency_weight == cfg$consistency_weight &
                         abs(previous_grid$alignment_weight - cfg$alignment_weight) < 1e-9 &
                         abs(previous_grid$lr / cfg$lr - 1) < 1e-6 &
                         previous_grid$batch_size == cfg$batch_size, ]
  if (nrow(hit) != 1L) return(NULL)
  old_tag <- config_tag(hit$config_id)
  files <- list(
    result = file.path(PREVIOUS_ROOT, "results", paste0(old_tag, ".tsv")),
    per_celltype = file.path(PREVIOUS_ROOT, "per_celltype", paste0(old_tag, ".tsv")),
    prediction = file.path(PREVIOUS_ROOT, "predictions", paste0(old_tag, "_quasar_mean.tsv")),
    metrics = file.path(PREVIOUS_ROOT, "metrics", paste0(old_tag, "_metrics.rds")),
    quasar = file.path(PREVIOUS_ROOT, "quasar_objects", paste0(old_tag, "_quasar.rds"))
  )
  if (!all(file.exists(unlist(files[c("result", "per_celltype", "prediction", "metrics")])))) return(NULL)
  c(list(old_id = hit$config_id), files)
}

import_previous <- function(id, cfg, prev) {
  old <- read.delim(prev$result, check.names = FALSE)
  overall <- cbind(cfg[, c("config_id", "consistency_weight", "alignment_weight", "lr", "batch_size", "dropout")],
                   old[, c("rmse", "pearson", "jsd")],
                   n_ensemble = old$n_ensemble, seed = old$seed, runtime_min = old$runtime_min,
                   source = paste0("previous run ", config_tag(prev$old_id)))
  per_ct <- read.delim(prev$per_celltype, check.names = FALSE)
  per_ct$config_id <- id
  metrics <- readRDS(prev$metrics)
  metrics$config <- cfg
  metrics$consistency_weight <- CONSISTENCY_WEIGHTS[[cfg$consistency_index]]
  metrics$dropout <- DROPOUTS[[cfg$dropout_index]]
  metrics$imported_from <- prev$metrics
  saveRDS(metrics, file.path(METRIC_DIR, paste0(config_tag(id), "_metrics.rds")))
  write_tsv(per_ct, file.path(CELLTYPE_DIR, paste0(config_tag(id), ".tsv")))
  file.copy(prev$prediction, file.path(PRED_DIR, paste0(config_tag(id), "_quasar_mean.tsv")), overwrite = TRUE)
  if (file.exists(prev$quasar)) {
    file.copy(prev$quasar, file.path(QUASAR_DIR, paste0(config_tag(id), "_quasar.rds")), overwrite = TRUE)
  }
  write_tsv(overall, result_file(id))
  unlink(file.path(FAILED_DIR, paste0(config_tag(id), ".txt")))
  log_msg("%s imported from %s | RMSE %.4f | Pearson %.4f | JSD %.4f", config_tag(id), prev$result,
          overall$rmse, overall$pearson, overall$jsd)
}

todo <- config_ids[OVERWRITE | !file.exists(result_file(config_ids))]
log_msg("Task %d of %d: configurations %s; %d still to run",
        task_id, n_tasks, paste(config_ids, collapse = ", "), length(todo))

if (!OVERWRITE) {
  for (id in todo) {
    prev <- previous_match(grid[grid$config_id == id, ])
    if (!is.null(prev)) import_previous(id, grid[grid$config_id == id, ], prev)
  }
  todo <- todo[!file.exists(result_file(todo))]
}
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
  hyper <- config_hyperparameters(cfg)
  log_msg("==== %s | consistency weight = c(%s) | alignment weight = %s | lr = %s | batch_size = %d | dropout = c(%s) ====",
          config_tag(id), paste(hyper$mixup_lambdas, collapse = ", "), cfg$alignment_weight, format(cfg$lr),
          cfg$batch_size, paste(DROPOUTS[[cfg$dropout_index]], collapse = ", "))
  started <- Sys.time()

  outcome <- tryCatch({
    fit <- run_quasar(target$expr, train, N_ENSEMBLE, hyper)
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

  overall <- cbind(cfg[, c("config_id", "consistency_weight", "alignment_weight", "lr", "batch_size", "dropout")],
                   outcome$scores$overall,
                   n_ensemble = N_ENSEMBLE, seed = SEED, runtime_min = round(runtime_min, 2),
                   source = "trained")
  per_ct <- cbind(config_id = id, outcome$scores$per_celltype)
  pred <- data.frame(sample = rownames(outcome$estimate), outcome$estimate, check.names = FALSE)

  saveRDS(c(list(config = cfg, consistency_weight = hyper$mixup_lambdas, dropout = DROPOUTS[[cfg$dropout_index]]),
            outcome$scores$metrics),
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
