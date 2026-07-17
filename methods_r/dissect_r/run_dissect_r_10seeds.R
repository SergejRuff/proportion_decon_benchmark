#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(torch)
  library(coro)
})

quasar <- list.files(
  "/mnt/ceph-hdd/cold/nhr_ni_starter_26854/bulk_deconvolution/code/quasar_method/quasar_workflow/R",
  full.names = TRUE
)
lapply(quasar, source)


# =============================================================================
# 0) Paths
# =============================================================================

PROJ <- "/mnt/ceph-hdd/cold/nhr_ni_starter_26854"

DATA_ROOT <- file.path(
  PROJ,
  "bulk_deconvolution/data/data_derived/covid_immune_atlas/rdsfiles"
)

TRAIN_PATH <- file.path(DATA_ROOT, "train_bulk.rds")
TEST_DIR   <- file.path(DATA_ROOT, "test")

OUTPUT_ROOT <- file.path(
  PROJ,
  "bulk_deconvolution/output/r_implementations/dissect_10seeds"
)

OUT_PRED <- file.path(OUTPUT_ROOT, "predictions")
OUT_SCORE <- file.path(OUTPUT_ROOT, "scores")
OUT_INTERMEDIATE <- file.path(OUTPUT_ROOT, "intermediate")
OUT_RESULT <- file.path(OUTPUT_ROOT, "results")
OUT_LOG <- file.path(OUTPUT_ROOT, "logs")

for (directory in c(
  OUTPUT_ROOT,
  OUT_PRED,
  OUT_SCORE,
  OUT_INTERMEDIATE,
  OUT_RESULT,
  OUT_LOG
)) {
  dir.create(directory, recursive = TRUE, showWarnings = FALSE)
}


# =============================================================================
# 1) DISSECT settings matching the Python 10-seed workflow
# =============================================================================

TEST_DATASET_TYPE <- "bulk"
DUPLICATED <- "first"
NORMALIZE_SIMULATED <- "cpm"
NORMALIZE_TEST <- "cpm"
VAR_CUTOFF <- 0.1
TEST_IN_MIX <- 1L

N_HIDDEN_LAYERS <- 4L
HIDDEN_UNITS <- c(512L, 256L, 128L, 64L)
HIDDEN_ACTIVATION <- "relu6"
OUTPUT_ACTIVATION <- "softmax"
LOSS <- "kldivergence"

N_STEPS <- 5000L
LEARNING_RATE <- 1e-5
BATCH_SIZE <- 64L
DROPOUT <- NULL

ALPHA_RANGE <- c(0.1, 0.9)
NORMALIZATION_PER_BATCH <- "log1p-MinMax"
MIX <- "srm"

# dissect_prop() uses only the number of entries and internally assigns
# model seeds m - 1. Ten entries therefore run seeds 0, 1, ..., 9.
MODELS <- seq_len(10L)
MODEL_SEEDS <- 0:9

DEVICE <- "auto"
CUDA_INDEX <- NULL

# FALSE allows interrupted jobs to resume by skipping complete datasets.
OVERWRITE <- FALSE

SUMMARY_FILE <- file.path(OUT_LOG, "run_summary.tsv")


# =============================================================================
# 2) General helpers
# =============================================================================

timestamp <- function() {
  format(Sys.time(), "%Y-%m-%d %H:%M:%S")
}


elapsed_seconds <- function(start_time) {
  as.numeric(difftime(Sys.time(), start_time, units = "secs"))
}


extract_run_number <- function(path) {
  value <- sub(
    ".*pseudobulk_run_([0-9]+).*",
    "\\1",
    basename(path)
  )
  suppressWarnings(as.integer(value))
}


get_required_component <- function(object, component, path) {
  if (is.null(object[[component]])) {
    stop(
      "The object in ", path,
      " does not contain required component `$", component, "`."
    )
  }

  object[[component]]
}


write_matrix_table <- function(x, path) {
  dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)

  write.table(
    x,
    file = path,
    sep = "\t",
    quote = FALSE,
    row.names = TRUE,
    col.names = NA
  )
}


write_vector <- function(x, path) {
  dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)

  write.table(
    x,
    file = path,
    sep = "\t",
    quote = FALSE,
    row.names = FALSE,
    col.names = FALSE
  )
}


empty_summary <- function() {
  data.frame(
    dataset = character(),
    seed = character(),
    prediction_file = character(),
    score_file = character(),
    n_train_samples = integer(),
    n_test_samples = integer(),
    n_genes = integer(),
    n_celltypes = integer(),
    runtime_seconds = numeric(),
    ensemble_reconstruction_max_error = numeric(),
    status = character(),
    message = character(),
    completed_at = character(),
    stringsAsFactors = FALSE
  )
}


if (file.exists(SUMMARY_FILE)) {
  run_summary <- tryCatch(
    read.delim(
      SUMMARY_FILE,
      stringsAsFactors = FALSE,
      check.names = FALSE
    ),
    error = function(e) empty_summary()
  )
} else {
  run_summary <- empty_summary()
}


update_summary <- function(row) {
  key <- (
    run_summary$dataset == row$dataset &
      as.character(run_summary$seed) == as.character(row$seed)
  )

  if (any(key)) {
    run_summary <<- run_summary[!key, , drop = FALSE]
  }

  run_summary <<- rbind(run_summary, row)

  dataset_order <- suppressWarnings(
    as.integer(sub(".*?([0-9]+)$", "\\1", run_summary$dataset))
  )

  seed_order <- ifelse(
    run_summary$seed == "ensemble",
    10L,
    suppressWarnings(as.integer(run_summary$seed))
  )

  run_summary <<- run_summary[
    order(dataset_order, seed_order),
    ,
    drop = FALSE
  ]

  write.table(
    run_summary,
    file = SUMMARY_FILE,
    sep = "\t",
    quote = FALSE,
    row.names = FALSE
  )
}


# =============================================================================
# 3) Import and align the fixed simulated training data
# =============================================================================

prepare_training_sim_data <- function(train_object, train_path) {
  expression <- as.matrix(
    get_required_component(
      train_object,
      "bulk_expression_profiles",
      train_path
    )
  )

  proportions <- as.data.frame(
    get_required_component(
      train_object,
      "ground_truth_proportions",
      train_path
    ),
    check.names = FALSE,
    stringsAsFactors = FALSE
  )

  # Keep fully numeric columns, as the Python staging script does.
  numeric_values <- vector("list", ncol(proportions))
  keep_numeric <- logical(ncol(proportions))

  for (j in seq_along(proportions)) {
    column <- proportions[[j]]

    if (is.numeric(column)) {
      converted <- as.numeric(column)
    } else {
      converted <- suppressWarnings(as.numeric(as.character(column)))
    }

    keep_numeric[j] <- (
      length(converted) == nrow(proportions) &&
        all(is.finite(converted))
    )
    numeric_values[[j]] <- converted
  }

  proportions <- proportions[, keep_numeric, drop = FALSE]

  if (ncol(proportions) == 0L) {
    stop(
      "No fully numeric cell-type proportion columns were found in ",
      train_path
    )
  }

  for (j in seq_len(ncol(proportions))) {
    proportions[[j]] <- numeric_values[[which(keep_numeric)[j]]]
  }

  drop_metadata <- tolower(colnames(proportions)) %in% c(
    "sample",
    "ds",
    "batch",
    "n_counts",
    "n_genes"
  )

  if (any(drop_metadata)) {
    proportions <- proportions[, !drop_metadata, drop = FALSE]
  }

  if (ncol(proportions) == 0L) {
    stop("No proportion columns remain after metadata removal.")
  }

  proportion_samples <- rownames(proportions)

  # Convert expression to samples x genes and align it to proportions.
  if (
    !is.null(proportion_samples) &&
      !is.null(colnames(expression)) &&
      all(proportion_samples %in% colnames(expression))
  ) {
    expression <- t(
      expression[, proportion_samples, drop = FALSE]
    )

  } else if (
    !is.null(proportion_samples) &&
      !is.null(rownames(expression)) &&
      all(proportion_samples %in% rownames(expression))
  ) {
    expression <- expression[
      proportion_samples,
      ,
      drop = FALSE
    ]

  } else if (ncol(expression) == nrow(proportions)) {
    expression <- t(expression)

  } else if (nrow(expression) == nrow(proportions)) {
    expression <- expression

  } else {
    stop(
      "Could not align training expression and proportions.\n",
      "Expression dimensions: ",
      paste(dim(expression), collapse = " x "),
      "\nProportion dimensions: ",
      paste(dim(proportions), collapse = " x ")
    )
  }

  if (is.null(rownames(expression))) {
    rownames(expression) <- paste0(
      "sample_",
      seq_len(nrow(expression))
    )
  }

  if (is.null(colnames(expression))) {
    stop("Training expression matrix has no gene names.")
  }

  if (!identical(rownames(expression), rownames(proportions))) {
    if (
      !is.null(rownames(proportions)) &&
        all(rownames(expression) %in% rownames(proportions))
    ) {
      proportions <- proportions[
        rownames(expression),
        ,
        drop = FALSE
      ]

    } else if (
      !is.null(rownames(proportions)) &&
        all(rownames(proportions) %in% rownames(expression))
    ) {
      expression <- expression[
        rownames(proportions),
        ,
        drop = FALSE
      ]

    } else {
      stop(
        "Training expression and proportion sample names cannot be aligned."
      )
    }
  }

  if (anyNA(expression) || any(!is.finite(expression))) {
    stop("Training expression contains missing or non-finite values.")
  }

  if (anyNA(proportions) || any(!is.finite(as.matrix(proportions)))) {
    stop("Training proportions contain missing or non-finite values.")
  }

  expression <- as.matrix(expression)
  storage.mode(expression) <- "double"

  proportions <- as.matrix(proportions)
  storage.mode(proportions) <- "double"

  if (any(proportions < 0)) {
    stop("Training proportions contain negative values.")
  }

  # Match the Python staging step: normalize every row to sum to one.
  row_totals <- rowSums(proportions)

  if (any(row_totals <= 0)) {
    stop("At least one training-proportion row has a non-positive sum.")
  }

  proportions <- proportions / row_totals

  list(
    X = expression,
    props = proportions
  )
}


# =============================================================================
# 4) Import and orient a test RDS matrix as genes x samples
# =============================================================================

prepare_test_bulk <- function(test_object, test_path, training_genes) {
  expression <- as.matrix(
    get_required_component(
      test_object,
      "bulk_expression_profiles",
      test_path
    )
  )

  row_overlap <- if (is.null(rownames(expression))) {
    0L
  } else {
    sum(rownames(expression) %in% training_genes)
  }

  column_overlap <- if (is.null(colnames(expression))) {
    0L
  } else {
    sum(colnames(expression) %in% training_genes)
  }

  # dissect_process() expects genes in rows and samples in columns.
  if (row_overlap > column_overlap) {
    bulk <- expression
  } else if (column_overlap > row_overlap) {
    bulk <- t(expression)
  } else if (nrow(expression) >= ncol(expression)) {
    bulk <- expression
  } else {
    bulk <- t(expression)
  }

  if (is.null(rownames(bulk))) {
    stop("The test expression matrix has no gene names: ", test_path)
  }

  if (is.null(colnames(bulk))) {
    colnames(bulk) <- paste0("sample_", seq_len(ncol(bulk)))
  }

  if (anyNA(bulk) || any(!is.finite(bulk))) {
    stop(
      "The test expression matrix contains missing or non-finite values: ",
      test_path
    )
  }

  storage.mode(bulk) <- "double"
  bulk
}


# =============================================================================
# 5) Capture the individual ensemble-member outputs
#
# The sourced dissect_prop() trains all ten seeds internally and returns only
# their mean. This wrapper temporarily traces the function's exit so that the
# unchanged internal per-seed predictions and scores can also be exported.
# =============================================================================

run_dissect_with_seed_capture <- function(processed) {
  capture_name <- ".dissect_seed_capture"
  capture_env <- new.env(parent = emptyenv())

  assign(
    capture_name,
    capture_env,
    envir = .GlobalEnv
  )

  # Remove a stale trace left by an interrupted interactive run.
  try(
    suppressMessages(untrace("dissect_prop")),
    silent = TRUE
  )

  trace_expression <- substitute(
    {
      capture <- get(
        CAPTURE_NAME,
        envir = .GlobalEnv,
        inherits = FALSE
      )

      capture$predictions <- ensemble_preds
      capture$scores <- ensemble_scores
    },
    list(CAPTURE_NAME = capture_name)
  )

  suppressMessages(
    trace(
      "dissect_prop",
      exit = trace_expression,
      print = FALSE
    )
  )

  on.exit(
    {
      try(
        suppressMessages(untrace("dissect_prop")),
        silent = TRUE
      )

      if (exists(capture_name, envir = .GlobalEnv, inherits = FALSE)) {
        rm(list = capture_name, envir = .GlobalEnv)
      }
    },
    add = TRUE
  )

  result <- dissect_prop(
    processed = processed,
    test_dataset_type = TEST_DATASET_TYPE,
    duplicated = DUPLICATED,
    normalize_simulated = NORMALIZE_SIMULATED,
    normalize_test = NORMALIZE_TEST,
    var_cutoff = VAR_CUTOFF,
    test_in_mix = TEST_IN_MIX,
    n_hidden_layers = N_HIDDEN_LAYERS,
    hidden_units = HIDDEN_UNITS,
    hidden_activation = HIDDEN_ACTIVATION,
    output_activation = OUTPUT_ACTIVATION,
    loss = LOSS,
    n_steps = N_STEPS,
    lr = LEARNING_RATE,
    batch_size = BATCH_SIZE,
    dropout = DROPOUT,
    alpha_range = ALPHA_RANGE,
    normalization_per_batch = NORMALIZATION_PER_BATCH,
    models = MODELS,
    mix = MIX,
    device = DEVICE,
    cuda_index = CUDA_INDEX
  )

  if (
    is.null(capture_env$predictions) ||
      is.null(capture_env$scores)
  ) {
    stop(
      "The individual DISSECT model outputs could not be captured."
    )
  }

  if (length(capture_env$predictions) != length(MODELS)) {
    stop(
      "Expected ", length(MODELS),
      " per-seed predictions but captured ",
      length(capture_env$predictions), "."
    )
  }

  list(
    result = result,
    seed_predictions = capture_env$predictions,
    seed_scores = capture_env$scores
  )
}


# =============================================================================
# 6) Output helpers
# =============================================================================

as_named_prediction <- function(x, processed) {
  output <- as.data.frame(
    x,
    check.names = FALSE
  )

  colnames(output) <- processed$celltypes
  rownames(output) <- processed$sample_names
  output
}


dataset_complete <- function(dataset_id) {
  ensemble_file <- file.path(
    OUT_PRED,
    "ensemble",
    paste0(dataset_id, "_dissect_fractions.tsv")
  )

  seed_files <- vapply(
    MODEL_SEEDS,
    function(seed) {
      file.path(
        OUT_PRED,
        paste0("seed_", seed),
        paste0(dataset_id, "_dissect_fractions.tsv")
      )
    },
    character(1)
  )

  file.exists(ensemble_file) && all(file.exists(seed_files))
}


save_resolved_settings <- function(path) {
  settings <- list(
    test_dataset_type = TEST_DATASET_TYPE,
    duplicated = DUPLICATED,
    normalize_simulated = NORMALIZE_SIMULATED,
    normalize_test = NORMALIZE_TEST,
    var_cutoff = VAR_CUTOFF,
    test_in_mix = TEST_IN_MIX,
    n_hidden_layers = N_HIDDEN_LAYERS,
    hidden_units = HIDDEN_UNITS,
    hidden_activation = HIDDEN_ACTIVATION,
    output_activation = OUTPUT_ACTIVATION,
    loss = LOSS,
    n_steps = N_STEPS,
    learning_rate = LEARNING_RATE,
    batch_size = BATCH_SIZE,
    dropout = DROPOUT,
    alpha_range = ALPHA_RANGE,
    normalization_per_batch = NORMALIZATION_PER_BATCH,
    models = MODELS,
    model_seeds = MODEL_SEEDS,
    mix = MIX,
    device = DEVICE,
    cuda_index = CUDA_INDEX
  )

  saveRDS(settings, path)
}


# =============================================================================
# 7) Main workflow
# =============================================================================

message("R DISSECT 10-seed workflow")
message("Started: ", timestamp())
message("CUDA available: ", torch::cuda_is_available())
message("Output root: ", OUTPUT_ROOT)

if (!file.exists(TRAIN_PATH)) {
  stop("Training RDS file not found: ", TRAIN_PATH)
}

if (!dir.exists(TEST_DIR)) {
  stop("Test RDS directory not found: ", TEST_DIR)
}

test_files <- list.files(
  TEST_DIR,
  pattern = "^pseudobulk_run_[0-9]+\\.rds$",
  full.names = TRUE
)

if (length(test_files) == 0L) {
  stop("No pseudobulk_run_*.rds files found in: ", TEST_DIR)
}

run_numbers <- vapply(
  test_files,
  extract_run_number,
  integer(1)
)

test_files <- test_files[order(run_numbers)]

message("Training file: ", TRAIN_PATH)
message("Number of test datasets: ", length(test_files))
message("DISSECT seeds: ", paste(MODEL_SEEDS, collapse = ", "))

train_object <- readRDS(TRAIN_PATH)
sim_data <- prepare_training_sim_data(
  train_object = train_object,
  train_path = TRAIN_PATH
)
rm(train_object)
gc(verbose = FALSE)

message(
  "Training dimensions: ",
  nrow(sim_data$X), " samples x ",
  ncol(sim_data$X), " genes"
)
message(
  "Cell types: ",
  paste(colnames(sim_data$props), collapse = ", ")
)

for (test_path in test_files) {
  dataset_start <- Sys.time()
  dataset_id <- tools::file_path_sans_ext(
    basename(test_path)
  )

  message("\n", paste(rep("=", 80), collapse = ""))
  message("Dataset: ", dataset_id)
  message("Test file: ", test_path)
  message(paste(rep("=", 80), collapse = ""))

  if (!OVERWRITE && dataset_complete(dataset_id)) {
    message("All ten seed predictions already exist; skipping dataset.")
    next
  }

  intermediate_dir <- file.path(
    OUT_INTERMEDIATE,
    dataset_id
  )
  dir.create(
    intermediate_dir,
    recursive = TRUE,
    showWarnings = FALSE
  )

  test_object <- readRDS(test_path)

  bulk <- prepare_test_bulk(
    test_object = test_object,
    test_path = test_path,
    training_genes = colnames(sim_data$X)
  )

  rm(test_object)
  gc(verbose = FALSE)

  message(
    "Test dimensions before DISSECT preprocessing: ",
    nrow(bulk), " genes x ",
    ncol(bulk), " samples"
  )

  processed <- dissect_process(
    bulk = bulk,
    sim_data = sim_data,
    test_dataset_type = TEST_DATASET_TYPE,
    duplicated = DUPLICATED,
    normalize_simulated = NORMALIZE_SIMULATED,
    normalize_test = NORMALIZE_TEST,
    var_cutoff = VAR_CUTOFF,
    test_in_mix = TEST_IN_MIX
  )

  message(
    "Processed dimensions: simulated ",
    nrow(processed$X_sim), " x ",
    ncol(processed$X_sim),
    "; real test ",
    nrow(processed$X_real_test), " x ",
    ncol(processed$X_real_test)
  )

  write_vector(
    processed$genes,
    file.path(intermediate_dir, "genes.tsv")
  )

  write_vector(
    processed$celltypes,
    file.path(intermediate_dir, "celltypes.tsv")
  )

  write_vector(
    processed$sample_names,
    file.path(intermediate_dir, "samplenames.tsv")
  )

  save_resolved_settings(
    file.path(intermediate_dir, "resolved_settings.rds")
  )

  saveRDS(
    list(
      dataset = dataset_id,
      test_file = test_path,
      train_file = TRAIN_PATH,
      simulated_dimensions = dim(processed$X_sim),
      real_training_dimensions = dim(processed$X_real_train),
      real_test_dimensions = dim(processed$X_real_test),
      n_genes = length(processed$genes),
      n_celltypes = length(processed$celltypes)
    ),
    file.path(intermediate_dir, "processed_metadata.rds")
  )

  run_result <- tryCatch(
    run_dissect_with_seed_capture(processed),
    error = function(e) e
  )

  dataset_runtime <- elapsed_seconds(dataset_start)

  if (inherits(run_result, "error")) {
    error_message <- conditionMessage(run_result)

    message(
      "DISSECT failed for ",
      dataset_id,
      ": ",
      error_message
    )

    for (seed_label in c(as.character(MODEL_SEEDS), "ensemble")) {
      update_summary(data.frame(
        dataset = dataset_id,
        seed = seed_label,
        prediction_file = "",
        score_file = "",
        n_train_samples = nrow(processed$X_sim),
        n_test_samples = nrow(processed$X_real_test),
        n_genes = ncol(processed$X_sim),
        n_celltypes = ncol(processed$y_sim),
        runtime_seconds = dataset_runtime,
        ensemble_reconstruction_max_error = NA_real_,
        status = "error",
        message = error_message,
        completed_at = timestamp(),
        stringsAsFactors = FALSE
      ))
    }

    rm(run_result, processed, bulk)
    gc(verbose = FALSE)

    if (torch::cuda_is_available()) {
      try(torch::cuda_empty_cache(), silent = TRUE)
    }

    next
  }

  seed_predictions <- lapply(
    run_result$seed_predictions,
    as_named_prediction,
    processed = processed
  )

  seed_scores <- lapply(
    run_result$seed_scores,
    as_named_prediction,
    processed = processed
  )

  ensemble_prediction <- run_result$result$fractions
  ensemble_score <- run_result$result$scores

  reconstructed_ensemble <- Reduce(
    "+",
    lapply(seed_predictions, as.matrix)
  ) / length(seed_predictions)

  ensemble_reconstruction_max_error <- max(
    abs(
      reconstructed_ensemble -
        as.matrix(ensemble_prediction)
    ),
    na.rm = TRUE
  )

  for (i in seq_along(MODEL_SEEDS)) {
    seed <- MODEL_SEEDS[i]

    prediction_file <- file.path(
      OUT_PRED,
      paste0("seed_", seed),
      paste0(dataset_id, "_dissect_fractions.tsv")
    )

    score_file <- file.path(
      OUT_SCORE,
      paste0("seed_", seed),
      paste0(dataset_id, "_dissect_scores.tsv")
    )

    write_matrix_table(
      seed_predictions[[i]],
      prediction_file
    )

    write_matrix_table(
      seed_scores[[i]],
      score_file
    )

    update_summary(data.frame(
      dataset = dataset_id,
      seed = as.character(seed),
      prediction_file = prediction_file,
      score_file = score_file,
      n_train_samples = nrow(processed$X_sim),
      n_test_samples = nrow(processed$X_real_test),
      n_genes = ncol(processed$X_sim),
      n_celltypes = ncol(processed$y_sim),
      runtime_seconds = dataset_runtime,
      ensemble_reconstruction_max_error =
        ensemble_reconstruction_max_error,
      status = "complete",
      message = "",
      completed_at = timestamp(),
      stringsAsFactors = FALSE
    ))
  }

  ensemble_prediction_file <- file.path(
    OUT_PRED,
    "ensemble",
    paste0(dataset_id, "_dissect_fractions.tsv")
  )

  ensemble_score_file <- file.path(
    OUT_SCORE,
    "ensemble",
    paste0(dataset_id, "_dissect_scores.tsv")
  )

  write_matrix_table(
    ensemble_prediction,
    ensemble_prediction_file
  )

  write_matrix_table(
    ensemble_score,
    ensemble_score_file
  )

  saveRDS(
    list(
      dataset = dataset_id,
      seeds = MODEL_SEEDS,
      seed_predictions = seed_predictions,
      seed_scores = seed_scores,
      ensemble_fractions = ensemble_prediction,
      ensemble_scores = ensemble_score,
      ensemble_reconstruction_max_error =
        ensemble_reconstruction_max_error
    ),
    file.path(
      OUT_RESULT,
      paste0(dataset_id, "_dissect_10seeds.rds")
    ),
    compress = TRUE
  )

  update_summary(data.frame(
    dataset = dataset_id,
    seed = "ensemble",
    prediction_file = ensemble_prediction_file,
    score_file = ensemble_score_file,
    n_train_samples = nrow(processed$X_sim),
    n_test_samples = nrow(processed$X_real_test),
    n_genes = ncol(processed$X_sim),
    n_celltypes = ncol(processed$y_sim),
    runtime_seconds = dataset_runtime,
    ensemble_reconstruction_max_error =
      ensemble_reconstruction_max_error,
    status = "complete",
    message = "",
    completed_at = timestamp(),
    stringsAsFactors = FALSE
  ))

  message(
    "Saved ten seed predictions and ensemble for ",
    dataset_id
  )
  message(
    "Maximum difference between returned ensemble and mean of captured seeds: ",
    format(
      ensemble_reconstruction_max_error,
      scientific = TRUE
    )
  )
  message(
    "Dataset runtime: ",
    round(dataset_runtime, 1),
    " seconds"
  )

  rm(
    run_result,
    seed_predictions,
    seed_scores,
    ensemble_prediction,
    ensemble_score,
    reconstructed_ensemble,
    processed,
    bulk
  )

  gc(verbose = FALSE)

  if (torch::cuda_is_available()) {
    try(torch::cuda_empty_cache(), silent = TRUE)
  }
}

message("\nFinished all DISSECT datasets.")
message("Predictions: ", OUT_PRED)
message("Scores: ", OUT_SCORE)
message("Result RDS files: ", OUT_RESULT)
message("Intermediate metadata: ", OUT_INTERMEDIATE)
message("Summary: ", SUMMARY_FILE)
message("Finished: ", timestamp())
