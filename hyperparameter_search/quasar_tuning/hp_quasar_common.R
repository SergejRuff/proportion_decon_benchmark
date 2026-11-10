options(stringsAsFactors = FALSE, warn = 1)

suppressPackageStartupMessages({
  library(Matrix)
})

PROJ <- "/mnt/ceph-hdd/cold/nhr_ni_starter_26854/bulk_deconvolution"

quasar_files <- list.files(
  file.path(PROJ, "code/quasar_method/quasar_workflow/R"),
  pattern = "\\.R$",
  full.names = TRUE
)
invisible(lapply(quasar_files, source))

for (fn in c("quasar", "quasar_prop_metrics")) {
  if (!exists(fn, mode = "function")) stop(fn, "() was not found in the QUASAR workflow.")
}
if (!"architectures" %in% names(formals(quasar))) {
  stop("quasar() in the QUASAR workflow has no 'architectures' argument; dropout cannot be set. Update the workflow copy.")
}

DATA_ROOT <- file.path(PROJ, "data/data_derived/hyperparameter_tuning")
TRAIN_PATH <- file.path(DATA_ROOT, "train", "train_bulk.rds")
TARGET_PATH <- file.path(DATA_ROOT, "augmented", "validation_bulk_augmented.rds")
TRUTH_PATH <- file.path(DATA_ROOT, "validation", "validation_proportions.rds")
TEST_PATHS <- c(
  test = file.path(DATA_ROOT, "test", "test_bulk.rds"),
  test_shifted = file.path(DATA_ROOT, "augmented", "test_bulk_augmented.rds")
)
TEST_TRUTH_PATH <- file.path(DATA_ROOT, "test", "test_proportions.rds")

OUT_ROOT <- Sys.getenv("HP_OUT_ROOT", file.path(PROJ, "output", "quasar_hyperparameter_tuning_dropout"))
PREVIOUS_ROOT <- Sys.getenv("HP_PREVIOUS_ROOT", file.path(PROJ, "output", "quasar_hyperparameter_tuning"))

SEED <- as.integer(Sys.getenv("HP_SEED", "1"))
N_STEPS <- suppressWarnings(as.integer(Sys.getenv("HP_N_STEPS", "")))
OVERWRITE <- identical(toupper(trimws(Sys.getenv("OVERWRITE", "FALSE"))), "TRUE")
SAVE_FULL_QUASAR <- identical(toupper(trimws(Sys.getenv("SAVE_FULL_QUASAR", "FALSE"))), "TRUE")

CONSISTENCY_WEIGHTS <- list(
  c(0, 0, 0),
  c(0, 1, 1),
  c(0, 3, 2),
  c(0, 7.5, 5),
  c(0, 15, 10),
  c(0, 30, 20),
  c(0, 60, 40)
)
ALIGNMENT_WEIGHTS <- c(0, 1, 2.5, 5, 10, 15, 30)
LEARNING_RATES <- c(1e-3, 1e-4, 5e-5, 1e-5)
BATCH_SIZES <- c(32L, 64L, 128L, 256L)
DROPOUTS <- list(
  c(0, 0, 0, 0),
  c(0, 0.1, 0.1, 0.05),
  c(0, 0.3, 0.2, 0.1)
)
DROPOUT_RUN_ORDER <- c(2L, 3L, 1L)
ENCODER_DIMS <- c(512, 256)
PREDICTOR_DIMS <- c(128, 64)

N_RANDOM <- as.integer(Sys.getenv("HP_N_RANDOM", "200"))
SEARCH_SEED <- as.integer(Sys.getenv("HP_SEARCH_SEED", "2026"))
SEARCH_FILE <- "random_search_configs.tsv"

log_msg <- function(fmt, ...) {
  message("[", format(Sys.time(), "%Y-%m-%d %H:%M:%S"), "] ", sprintf(fmt, ...))
}

make_dirs <- function(...) {
  for (d in c(...)) dir.create(d, recursive = TRUE, showWarnings = FALSE)
}

weight_label <- function(x) paste(vapply(x, function(v) format(v, trim = TRUE), character(1)), collapse = "/")

build_grid <- function() {
  grid <- expand.grid(
    batch_index = seq_along(BATCH_SIZES),
    lr_index = seq_along(LEARNING_RATES),
    alignment_index = seq_along(ALIGNMENT_WEIGHTS),
    consistency_index = seq_along(CONSISTENCY_WEIGHTS),
    dropout_index = DROPOUT_RUN_ORDER,
    KEEP.OUT.ATTRS = FALSE
  )
  data.frame(
    config_id = seq_len(nrow(grid)),
    consistency_index = grid$consistency_index,
    dropout_index = grid$dropout_index,
    consistency_weight = vapply(grid$consistency_index, function(i) weight_label(CONSISTENCY_WEIGHTS[[i]]), character(1)),
    alignment_weight = ALIGNMENT_WEIGHTS[grid$alignment_index],
    lr = LEARNING_RATES[grid$lr_index],
    batch_size = BATCH_SIZES[grid$batch_index],
    dropout = vapply(grid$dropout_index, function(i) weight_label(DROPOUTS[[i]]), character(1))
  )
}

quasar_default_setting <- function() {
  train_defaults <- formals(quasar_train)
  if (!exists("quasar_resolve_mixup_lambdas", mode = "function")) {
    stop("quasar_resolve_mixup_lambdas() not found; cannot determine the QUASAR default consistency weight.")
  }
  architecture <- eval(formals(quasar)$architectures)[[1]]
  list(
    consistency_weight = weight_label(quasar_resolve_mixup_lambdas(NULL)),
    alignment_weight = eval(train_defaults$ot_weight),
    lr = eval(train_defaults$lr),
    batch_size = as.integer(eval(train_defaults$batch_size)),
    dropout = weight_label(architecture$dropout)
  )
}

default_config_id <- function(grid) {
  d <- quasar_default_setting()
  hit <- grid$config_id[grid$consistency_weight == d$consistency_weight &
                          abs(grid$alignment_weight - d$alignment_weight) < 1e-9 &
                          abs(grid$lr / d$lr - 1) < 1e-6 &
                          grid$batch_size == d$batch_size &
                          grid$dropout == d$dropout]
  if (length(hit) != 1L) {
    stop(sprintf("The QUASAR default (consistency weight %s, alignment weight %s, lr %s, batch size %d, dropout %s) is not in the grid.",
                 d$consistency_weight, format(d$alignment_weight), format(d$lr), d$batch_size, d$dropout))
  }
  hit
}

draw_search_configs <- function(grid) {
  default_id <- default_config_id(grid)
  if (N_RANDOM < 1L || N_RANDOM > nrow(grid)) stop("HP_N_RANDOM must be between 1 and ", nrow(grid))
  old_seed <- if (exists(".Random.seed", envir = .GlobalEnv)) get(".Random.seed", envir = .GlobalEnv) else NULL
  set.seed(SEARCH_SEED)
  drawn <- sample(setdiff(grid$config_id, default_id), N_RANDOM - 1L)
  if (is.null(old_seed)) rm(".Random.seed", envir = .GlobalEnv) else assign(".Random.seed", old_seed, envir = .GlobalEnv)
  ids <- c(default_id, sort(drawn))
  data.frame(search_index = seq_along(ids), grid[match(ids, grid$config_id), ], is_default = ids == default_id,
             row.names = NULL)
}

search_configs <- function(grid, out_root) {
  file <- file.path(out_root, SEARCH_FILE)
  drawn <- draw_search_configs(grid)
  if (file.exists(file)) {
    saved <- read.delim(file, check.names = FALSE)
    if (!identical(as.integer(saved$config_id), as.integer(drawn$config_id))) {
      stop(file, " differs from the current draw (HP_N_RANDOM, HP_SEARCH_SEED or the QUASAR default changed?). ",
           "Use a new HP_OUT_ROOT or remove the file.")
    }
  } else {
    write_tsv(drawn, file)
  }
  drawn
}

quasar_architecture <- function(dropout) {
  list(m512 = list(encoder = ENCODER_DIMS, predictor = PREDICTOR_DIMS, dropout = dropout))
}

config_hyperparameters <- function(cfg) {
  list(
    mixup_lambdas = CONSISTENCY_WEIGHTS[[cfg$consistency_index]],
    ot_weight = cfg$alignment_weight,
    lr = cfg$lr,
    batch_size = as.integer(cfg$batch_size),
    architectures = quasar_architecture(DROPOUTS[[cfg$dropout_index]])
  )
}

task_id_from_args <- function() {
  args <- commandArgs(trailingOnly = TRUE)
  id <- if (length(args) >= 1L) {
    suppressWarnings(as.integer(args[1]))
  } else {
    suppressWarnings(as.integer(Sys.getenv("SLURM_ARRAY_TASK_ID", "")))
  }
  if (is.na(id)) stop("No array task id given (argument or SLURM_ARRAY_TASK_ID).")
  id
}

read_training <- function() {
  train <- readRDS(TRAIN_PATH)
  if (!is.list(train) || is.null(train$bulk_expression_profiles) || is.null(train$ground_truth_proportions)) {
    stop("The training RDS must contain $bulk_expression_profiles and $ground_truth_proportions.")
  }
  train
}

read_target <- function(bulk_path, truth_path) {
  bulk <- readRDS(bulk_path)
  expr <- as.matrix(bulk$bulk_expression_profiles)
  truth <- as.matrix(readRDS(truth_path))
  if (nrow(truth) != ncol(expr) && ncol(truth) == ncol(expr)) truth <- t(truth)
  if (!all(colnames(expr) %in% rownames(truth))) stop("Samples of ", bulk_path, " are missing in ", truth_path)
  list(expr = expr, truth = truth[colnames(expr), , drop = FALSE])
}

run_quasar <- function(expr, train, n_ensemble, hyperparameters = list()) {
  step_args <- if (is.na(N_STEPS)) list() else list(n_steps = N_STEPS)
  do.call(quasar, c(list(
    expr,
    ref = train,
    n_ensemble = n_ensemble,
    seed_num = SEED,
    shap = FALSE,
    verbose = 1
  ), hyperparameters, step_args))
}

unwrap <- function(x) {
  if (isS4(x)) {
    slots <- methods::slotNames(x)
    return(setNames(lapply(slots, function(s) methods::slot(x, s)), slots))
  }
  as.list(x)
}

extract_mean <- function(fit, samples) {
  parts <- unwrap(fit)
  for (field in c("mean", "proportions", "cell_proportions", "p_hat", "estimates", "prediction", "predictions")) {
    if (!is.null(parts[[field]])) {
      m <- as.matrix(parts[[field]])
      if (nrow(m) != length(samples) && ncol(m) == length(samples)) m <- t(m)
      if (nrow(m) == length(samples) && is.null(rownames(m))) rownames(m) <- samples
      return(m)
    }
  }
  stop("No proportion estimate found in the QUASAR result; fields: ", paste(names(parts), collapse = ", "))
}

metric_mean <- function(values) {
  if ("mean" %in% names(values)) unname(values[["mean"]]) else mean(values, na.rm = TRUE)
}

drop_mean <- function(values) values[names(values) != "mean"]

slim_quasar <- function(fit) {
  if (SAVE_FULL_QUASAR || isS4(fit) || !is.list(fit)) return(fit)
  removed <- intersect(c("bulks", "pb"), names(fit))
  fit[removed] <- NULL
  strip_member <- function(member) {
    if (is.list(member) && is.list(member$train_args)) {
      big <- vapply(member$train_args, function(x) as.numeric(utils::object.size(x)) > 1e6, logical(1))
      member$train_args[big] <- NULL
    }
    member
  }
  if (is.list(fit$model)) {
    fit$model$background <- NULL
    for (slot_name in c("members", "members_retrained")) {
      if (is.list(fit$model[[slot_name]])) fit$model[[slot_name]] <- lapply(fit$model[[slot_name]], strip_member)
    }
  }
  attr(fit, "slim") <- paste("Input data copies removed:", paste(c(removed, "model$background", "large train_args"), collapse = ", "))
  fit
}

score <- function(estimate, truth) {
  shared_ct <- intersect(colnames(truth), colnames(estimate))
  if (length(shared_ct) != ncol(truth)) {
    stop("Cell types differ between estimate and truth: ",
         paste(setdiff(colnames(truth), colnames(estimate)), collapse = ", "))
  }
  estimate <- estimate[rownames(truth), shared_ct, drop = FALSE]
  metrics <- suppressMessages(quasar_prop_metrics(estimate, truth[, shared_ct, drop = FALSE]))
  rmse <- drop_mean(metrics$cell_type_rmse)
  pearson <- drop_mean(metrics$pearson_celltype_cor)
  jsd_ct <- drop_mean(metrics$per_celltype_jsd)
  list(
    metrics = metrics,
    overall = data.frame(
      rmse = metric_mean(metrics$cell_type_rmse),
      pearson = metric_mean(metrics$pearson_celltype_cor),
      jsd = metric_mean(metrics$per_sample_jsd)
    ),
    per_celltype = data.frame(
      cell_type = names(rmse),
      rmse = unname(rmse),
      pearson = unname(pearson[names(rmse)]),
      jsd = unname(jsd_ct[names(rmse)])
    )
  )
}

write_tsv <- function(df, file) {
  tmp <- paste0(file, ".tmp", Sys.getpid())
  write.table(df, tmp, sep = "\t", quote = FALSE, row.names = FALSE)
  file.rename(tmp, file)
}
