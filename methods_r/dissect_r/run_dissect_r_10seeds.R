#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(torch)
  library(coro)
})

# =============================================================================
# 0) Load the R implementation
# =============================================================================

PROJ <- "/mnt/ceph-hdd/cold/nhr_ni_starter_26854"

QUASAR_R_DIR <- file.path(
  PROJ,
  "bulk_deconvolution",
  "code",
  "quasar_method",
  "quasar_workflow",
  "R"
)

quasar_files <- list.files(
  QUASAR_R_DIR,
  full.names = TRUE,
  pattern = "\\.[Rr]$"
)

if (length(quasar_files) == 0L) {
  stop("No R source files were found in the QUASAR workflow directory.")
}

invisible(lapply(quasar_files, source))

if (!exists("dissect_process", mode = "function")) {
  stop("Could not find `dissect_process()` after sourcing the R files.")
}

if (!exists("dissect_prop", mode = "function")) {
  stop("Could not find `dissect_prop()` after sourcing the R files.")
}


# =============================================================================
# 1) Paths
# =============================================================================

DATA_ROOT <- file.path(
  PROJ,
  "bulk_deconvolution/data/data_derived/covid_immune_atlas/rdsfiles"
)

TRAIN_PATH <- file.path(DATA_ROOT, "train_bulk.rds")
TEST_DIR <- file.path(DATA_ROOT, "test")

# Use a new directory so the earlier incorrect 10-internal-model outputs
# cannot be mixed with these 10 repeated default-ensemble runs.
OUTPUT_ROOT <- file.path(
  PROJ,
  "bulk_deconvolution/output/r_implementations/dissect_10seeds_default5"
)

OUT_PRED <- file.path(OUTPUT_ROOT, "predictions")
OUT_SCORE <- file.path(OUTPUT_ROOT, "scores")
OUT_RESULT <- file.path(OUTPUT_ROOT, "results")
OUT_INTERMEDIATE <- file.path(OUTPUT_ROOT, "intermediate")
OUT_LOG <- file.path(OUTPUT_ROOT, "logs")

for (directory in c(
  OUTPUT_ROOT,
  OUT_PRED,
  OUT_SCORE,
  OUT_RESULT,
  OUT_INTERMEDIATE,
  OUT_LOG
)) {
  dir.create(directory, recursive = TRUE, showWarnings = FALSE)
}

ARRAY_TASK_ID <- Sys.getenv("SLURM_ARRAY_TASK_ID", unset = "")
SHARD_SUFFIX <- if (nzchar(ARRAY_TASK_ID)) paste0("_task", ARRAY_TASK_ID) else ""
SUMMARY_FILE <- file.path(OUT_LOG, paste0("run_summary", SHARD_SUFFIX, ".tsv"))
SETTINGS_FILE <- file.path(OUT_LOG, paste0("resolved_settings", SHARD_SUFFIX, ".rds"))

select_test_files <- function(test_files) {
  if (length(test_files) != 10L) stop("Expected 10 pseudobulk files; found ", length(test_files))
  if (!nzchar(ARRAY_TASK_ID)) return(test_files)
  task_index <- suppressWarnings(as.integer(ARRAY_TASK_ID))
  if (!grepl("^[0-9]+$", ARRAY_TASK_ID) || is.na(task_index) ||
      task_index < 0L || task_index >= length(test_files)) {
    stop("Array index ", ARRAY_TASK_ID, " is out of range for ",
         length(test_files), " test files.")
  }
  selected <- test_files[task_index + 1L]
  message("Array task ", task_index, ": ", basename(selected),
          " (", length(test_files), " files total)")
  selected
}


# =============================================================================
# 2) Experiment settings
# =============================================================================

# Ten independent outer runs for every test dataset.
RUN_SEEDS <- 0:9

# Keep every original dissect_process() and dissect_prop() argument at its
# default. In particular, dissect_prop() keeps its original five-model default.
# Default: preserve existing results. Override with OVERWRITE=TRUE.
OVERWRITE <- identical(toupper(trimws(Sys.getenv("OVERWRITE", "FALSE"))), "TRUE")

write_output <- function(writer, object, file, ...) {
  if (is.character(file) && length(file) == 1L && file.exists(file) && !OVERWRITE) {
    # Progress logs retain old records and append newly completed seeds.
    if (grepl("^run_(summary|timings).*\\.tsv$", basename(file)) && is.data.frame(object)) {
      previous <- tryCatch(read.delim(file, check.names = FALSE, stringsAsFactors = FALSE),
                           error = function(e) NULL)
      if (is.null(previous) || !setequal(names(previous), names(object))) {
        message("Keeping existing progress log with unreadable/different columns: ", file)
        return(invisible(NULL))
      }
      keys <- intersect(c("dataset", "run_id", "test_file", "seed", "run_seed",
                          "mode", "adaptation_mode", "status", "completed_at"), names(object))
      if (!length(keys)) return(invisible(NULL))
      row_key <- function(x) do.call(paste, c(x[, keys, drop = FALSE], sep = "\r"))
      pending <- object[!row_key(object) %in% row_key(previous), names(previous), drop = FALSE]
      if (nrow(pending)) {
        args <- list(...)
        args$append <- TRUE
        args$col.names <- FALSE
        do.call(writer, c(list(pending, file), args))
      }
    }
    return(invisible(NULL))
  }
  writer(object, file, ...)
}
CONTINUE_ON_ERROR <- TRUE


# =============================================================================
# 3) Verify and preserve the original five-model default
# =============================================================================

dissect_formals <- formals(dissect_prop)

if (!"models" %in% names(dissect_formals)) {
  stop("`dissect_prop()` has no `models` argument.")
}

DEFAULT_MODELS <- eval(
  dissect_formals$models,
  envir = environment(dissect_prop)
)

if (length(DEFAULT_MODELS) != 5L) {
  stop(
    "Expected the original DISSECT default to contain five models, but found ",
    length(DEFAULT_MODELS),
    ". Default value: ",
    paste(DEFAULT_MODELS, collapse = ", ")
  )
}

N_INTERNAL_MODELS <- length(DEFAULT_MODELS)

message(
  "Using the original dissect_prop() default of ",
  N_INTERNAL_MODELS,
  " internal models per outer run."
)


# =============================================================================
# 4) Add outer-run seed control without changing any original defaults
# =============================================================================
#
# The sourced R implementation assigns:
#
#   model_seed <- m - 1L
#
# internally. Calling it repeatedly would therefore rerun the same five seeds
# every time. We create a copy of dissect_prop() and change only that one seed
# assignment so the five values supplied through `models` become the actual
# five member seeds. The ensemble size stays at the original default of five,
# and all model/training arguments stay unchanged.
#
# For outer run s, the five member seeds are:
#
#   s * 5 + 0, s * 5 + 1, ..., s * 5 + 4
#
# Thus the ten outer runs use non-overlapping internal seeds 0 through 49.

make_seeded_dissect_prop <- function(original_function) {
  # Work on a copy of the function. Replace only the single line that assigns
  # the internal model seed. This avoids modifying the sourced implementation.
  function_text <- paste(
    deparse(original_function, width.cutoff = 500L),
    collapse = "\n"
  )

  seed_assignment_pattern <- paste0(
    "model_seed",
    "[[:space:]]*<-[[:space:]]*",
    "m[[:space:]]*-[[:space:]]*1L"
  )

  matches <- gregexpr(
    seed_assignment_pattern,
    function_text,
    perl = TRUE
  )[[1L]]

  replacement_count <- if (
    length(matches) == 1L &&
      identical(as.integer(matches[[1L]]), -1L)
  ) {
    0L
  } else {
    length(matches)
  }

  if (replacement_count != 1L) {
    stop(
      "Expected exactly one `model_seed <- m - 1L` assignment in ",
      "`dissect_prop()`, but found ",
      replacement_count,
      ". The sourced implementation may have changed."
    )
  }

  # In the original function, only length(models) is used and the seed is
  # hard-coded as m - 1. In this copied function, the values supplied in
  # `models` are used as the five actual member seeds.
  function_text <- sub(
    seed_assignment_pattern,
    "model_seed <- as.integer(models[[m]])",
    function_text,
    perl = TRUE
  )

  seeded_function <- eval(
    parse(text = function_text),
    envir = environment(original_function)
  )

  environment(seeded_function) <- environment(original_function)
  seeded_function
}

dissect_prop_seeded <- make_seeded_dissect_prop(dissect_prop)


# =============================================================================
# 5) General helpers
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
      "The object in ",
      path,
      " does not contain required component `$",
      component,
      "`."
    )
  }

  object[[component]]
}


write_matrix_table <- function(x, path) {
  dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)

  write_output(write.table,
    x,
    file = path,
    sep = "\t",
    quote = FALSE,
    row.names = TRUE,
    col.names = NA
  )
}


as_named_prediction <- function(x, processed) {
  output <- as.data.frame(
    x,
    check.names = FALSE,
    stringsAsFactors = FALSE
  )

  colnames(output) <- processed$celltypes
  rownames(output) <- processed$sample_names
  output
}


member_seeds_for_run <- function(run_seed) {
  as.integer(run_seed) * N_INTERNAL_MODELS +
    seq.int(0L, N_INTERNAL_MODELS - 1L)
}


seed_output_paths <- function(dataset_id, run_seed) {
  seed_directory <- paste0("seed_", run_seed)

  list(
    prediction = file.path(
      OUT_PRED,
      seed_directory,
      paste0(dataset_id, "_dissect_fractions.tsv")
    ),
    score = file.path(
      OUT_SCORE,
      seed_directory,
      paste0(dataset_id, "_dissect_scores.tsv")
    ),
    result = file.path(
      OUT_RESULT,
      seed_directory,
      paste0(dataset_id, "_dissect_result.rds")
    )
  )
}


seed_complete <- function(dataset_id, run_seed) {
  paths <- seed_output_paths(dataset_id, run_seed)

  all(file.exists(unlist(paths, use.names = FALSE)))
}


empty_summary <- function() {
  data.frame(
    dataset = character(),
    run_seed = integer(),
    internal_model_count = integer(),
    internal_model_seeds = character(),
    prediction_file = character(),
    score_file = character(),
    result_file = character(),
    n_train_samples = integer(),
    n_test_samples = integer(),
    n_genes = integer(),
    n_celltypes = integer(),
    runtime_seconds = numeric(),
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
    error = function(error) empty_summary()
  )
} else {
  run_summary <- empty_summary()
}


update_summary <- function(row) {
  key <- (
    run_summary$dataset == row$dataset &
      run_summary$run_seed == row$run_seed
  )

  if (any(key)) {
    run_summary <<- run_summary[!key, , drop = FALSE]
  }

  run_summary <<- rbind(run_summary, row)

  dataset_order <- suppressWarnings(
    as.integer(
      sub(
        "^.*_([0-9]+)$",
        "\\1",
        run_summary$dataset
      )
    )
  )

  run_summary <<- run_summary[
    order(dataset_order, run_summary$run_seed),
    ,
    drop = FALSE
  ]

  write_output(write.table,
    run_summary,
    file = SUMMARY_FILE,
    sep = "\t",
    quote = FALSE,
    row.names = FALSE
  )
}


# =============================================================================
# 6) Import and align the fixed simulated training data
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

  numeric_values <- vector("list", ncol(proportions))
  keep_numeric <- logical(ncol(proportions))

  for (j in seq_along(proportions)) {
    column <- proportions[[j]]

    if (is.numeric(column)) {
      converted <- as.numeric(column)
    } else {
      converted <- suppressWarnings(
        as.numeric(as.character(column))
      )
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

  kept_indices <- which(keep_numeric)

  for (j in seq_len(ncol(proportions))) {
    proportions[[j]] <- numeric_values[[kept_indices[j]]]
  }

  metadata_columns <- tolower(colnames(proportions)) %in% c(
    "sample",
    "ds",
    "batch",
    "n_counts",
    "n_genes"
  )

  if (any(metadata_columns)) {
    proportions <- proportions[
      ,
      !metadata_columns,
      drop = FALSE
    ]
  }

  if (ncol(proportions) == 0L) {
    stop("No proportion columns remain after metadata removal.")
  }

  proportion_samples <- rownames(proportions)

  if (
    !is.null(proportion_samples) &&
      !is.null(colnames(expression)) &&
      all(proportion_samples %in% colnames(expression))
  ) {
    expression <- t(
      expression[
        ,
        proportion_samples,
        drop = FALSE
      ]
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

  } else if (nrow(expression) != nrow(proportions)) {
    stop(
      "Could not align training expression and proportions. ",
      "Expression dimensions: ",
      paste(dim(expression), collapse = " x "),
      "; proportion dimensions: ",
      paste(dim(proportions), collapse = " x ")
    )
  }

  if (is.null(colnames(expression))) {
    stop("Training expression matrix has no gene names.")
  }

  if (is.null(rownames(expression))) {
    rownames(expression) <- paste0(
      "sample_",
      seq_len(nrow(expression))
    )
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

  storage.mode(expression) <- "double"

  proportions <- as.matrix(proportions)
  storage.mode(proportions) <- "double"

  if (
    anyNA(expression) ||
      any(!is.finite(expression))
  ) {
    stop("Training expression contains missing or non-finite values.")
  }

  if (
    anyNA(proportions) ||
      any(!is.finite(proportions))
  ) {
    stop("Training proportions contain missing or non-finite values.")
  }

  if (any(proportions < 0)) {
    stop("Training proportions contain negative values.")
  }

  row_totals <- rowSums(proportions)

  if (any(row_totals <= 0)) {
    stop(
      "At least one training-proportion row has a non-positive sum."
    )
  }

  proportions <- proportions / row_totals

  list(
    X = expression,
    props = proportions
  )
}


# =============================================================================
# 7) Import and orient a test matrix as genes x samples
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
    colnames(bulk) <- paste0(
      "sample_",
      seq_len(ncol(bulk))
    )
  }

  storage.mode(bulk) <- "double"

  if (
    anyNA(bulk) ||
      any(!is.finite(bulk))
  ) {
    stop(
      "The test expression matrix contains missing or non-finite values: ",
      test_path
    )
  }

  bulk
}


# =============================================================================
# 8) Save resolved settings
# =============================================================================

write_output(saveRDS,
  list(
    run_seeds = RUN_SEEDS,
    original_default_models = DEFAULT_MODELS,
    internal_model_count = N_INTERNAL_MODELS,
    internal_seed_rule =
      "models[m] = run_seed * internal_model_count + (member_index - 1)",
    original_dissect_process_defaults = formals(dissect_process),
    original_dissect_prop_defaults = formals(dissect_prop),
    overwrite = OVERWRITE,
    continue_on_error = CONTINUE_ON_ERROR
  ),
  SETTINGS_FILE
)


# =============================================================================
# 9) Main workflow
# =============================================================================

message("R DISSECT: ten outer seeds with the original five-model default")
message("Started: ", timestamp())
message("CUDA available: ", torch::cuda_is_available())
message("Output root: ", OUTPUT_ROOT)
message("Outer run seeds: ", paste(RUN_SEEDS, collapse = ", "))
message(
  "Internal models per outer run: ",
  N_INTERNAL_MODELS
)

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
test_files <- select_test_files(test_files)

message("Training file: ", TRAIN_PATH)
message("Number of test datasets: ", length(test_files))

train_object <- readRDS(TRAIN_PATH)

sim_data <- prepare_training_sim_data(
  train_object = train_object,
  train_path = TRAIN_PATH
)

rm(train_object)
gc(verbose = FALSE)

message(
  "Training dimensions: ",
  nrow(sim_data$X),
  " samples x ",
  ncol(sim_data$X),
  " genes"
)

message(
  "Cell types: ",
  paste(colnames(sim_data$props), collapse = ", ")
)

for (test_path in test_files) {
  dataset_id <- tools::file_path_sans_ext(
    basename(test_path)
  )

  message("\n", paste(rep("=", 80), collapse = ""))
  message("Dataset: ", dataset_id)
  message("Test file: ", test_path)
  message(paste(rep("=", 80), collapse = ""))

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
    nrow(bulk),
    " genes x ",
    ncol(bulk),
    " samples"
  )

  # Use only required arguments. Every preprocessing option therefore comes
  # from the original dissect_process() defaults.
  processed <- dissect_process(
    bulk = bulk,
    sim_data = sim_data
  )

  message(
    "Processed dimensions: simulated ",
    nrow(processed$X_sim),
    " x ",
    ncol(processed$X_sim),
    "; real test ",
    nrow(processed$X_real_test),
    " x ",
    ncol(processed$X_real_test)
  )

  intermediate_dir <- file.path(
    OUT_INTERMEDIATE,
    dataset_id
  )

  dir.create(
    intermediate_dir,
    recursive = TRUE,
    showWarnings = FALSE
  )

  write_output(saveRDS,
    list(
      dataset = dataset_id,
      test_file = test_path,
      train_file = TRAIN_PATH,
      genes = processed$genes,
      celltypes = processed$celltypes,
      sample_names = processed$sample_names,
      simulated_dimensions = dim(processed$X_sim),
      real_training_dimensions = dim(processed$X_real_train),
      real_test_dimensions = dim(processed$X_real_test)
    ),
    file.path(
      intermediate_dir,
      "processed_metadata.rds"
    )
  )

  for (run_seed in RUN_SEEDS) {
    paths <- seed_output_paths(dataset_id, run_seed)

    if (
      !OVERWRITE &&
        seed_complete(dataset_id, run_seed)
    ) {
      message(
        "Seed ",
        run_seed,
        " is already complete for ",
        dataset_id,
        "; skipping."
      )
      next
    }

    run_start <- Sys.time()
    internal_seeds <- member_seeds_for_run(run_seed)

    message("\n", paste(rep("-", 72), collapse = ""))
    message(
      "Dataset ",
      dataset_id,
      " | outer seed ",
      run_seed
    )
    message(
      "Running the original ",
      N_INTERNAL_MODELS,
      "-model DISSECT ensemble with member seeds: ",
      paste(internal_seeds, collapse = ", ")
    )
    message(paste(rep("-", 72), collapse = ""))

    # Seed any R-level randomness outside the internal model loop.
    set.seed(as.integer(run_seed))
    torch::torch_manual_seed(as.integer(run_seed))

    run_result <- tryCatch(
      {
        # Only `processed` and the five member seeds are supplied.
        # All DISSECT preprocessing, architecture, loss, optimizer and
        # training arguments remain at their original defaults.
        dissect_prop_seeded(
          processed = processed,
          models = internal_seeds
        )
      },
      error = function(error) error
    )

    runtime_seconds <- elapsed_seconds(run_start)

    if (inherits(run_result, "error")) {
      error_message <- conditionMessage(run_result)

      message(
        "FAILED | dataset=",
        dataset_id,
        " | seed=",
        run_seed,
        " | ",
        error_message
      )

      update_summary(
        data.frame(
          dataset = dataset_id,
          run_seed = as.integer(run_seed),
          internal_model_count = N_INTERNAL_MODELS,
          internal_model_seeds = paste(
            internal_seeds,
            collapse = ","
          ),
          prediction_file = "",
          score_file = "",
          result_file = "",
          n_train_samples = nrow(processed$X_sim),
          n_test_samples = nrow(processed$X_real_test),
          n_genes = ncol(processed$X_sim),
          n_celltypes = ncol(processed$y_sim),
          runtime_seconds = runtime_seconds,
          status = "error",
          message = error_message,
          completed_at = timestamp(),
          stringsAsFactors = FALSE
        )
      )

      if (!CONTINUE_ON_ERROR) {
        stop(run_result)
      }

      if (torch::cuda_is_available()) {
        try(torch::cuda_empty_cache(), silent = TRUE)
      }

      next
    }

    fractions <- as_named_prediction(
      run_result$fractions,
      processed
    )

    scores <- as_named_prediction(
      run_result$scores,
      processed
    )

    write_matrix_table(
      fractions,
      paths$prediction
    )

    write_matrix_table(
      scores,
      paths$score
    )

    dir.create(
      dirname(paths$result),
      recursive = TRUE,
      showWarnings = FALSE
    )

    write_output(saveRDS,
      list(
        dataset = dataset_id,
        run_seed = as.integer(run_seed),
        internal_model_count = N_INTERNAL_MODELS,
        internal_model_seeds = internal_seeds,
        fractions = fractions,
        scores = scores,
        runtime_seconds = runtime_seconds
      ),
      paths$result,
      compress = TRUE
    )

    update_summary(
      data.frame(
        dataset = dataset_id,
        run_seed = as.integer(run_seed),
        internal_model_count = N_INTERNAL_MODELS,
        internal_model_seeds = paste(
          internal_seeds,
          collapse = ","
        ),
        prediction_file = paths$prediction,
        score_file = paths$score,
        result_file = paths$result,
        n_train_samples = nrow(processed$X_sim),
        n_test_samples = nrow(processed$X_real_test),
        n_genes = ncol(processed$X_sim),
        n_celltypes = ncol(processed$y_sim),
        runtime_seconds = runtime_seconds,
        status = "complete",
        message = "",
        completed_at = timestamp(),
        stringsAsFactors = FALSE
      )
    )

    message(
      "Completed ",
      dataset_id,
      " | outer seed ",
      run_seed,
      " | ",
      N_INTERNAL_MODELS,
      " default internal models | ",
      round(runtime_seconds, 1),
      " seconds"
    )

    rm(
      run_result,
      fractions,
      scores
    )

    gc(verbose = FALSE)

    if (torch::cuda_is_available()) {
      try(torch::cuda_empty_cache(), silent = TRUE)
    }
  }

  rm(processed, bulk)
  gc(verbose = FALSE)

  if (torch::cuda_is_available()) {
    try(torch::cuda_empty_cache(), silent = TRUE)
  }
}

message("\nFinished all DISSECT datasets and outer seeds.")
message("Predictions: ", OUT_PRED)
message("Scores: ", OUT_SCORE)
message("Result RDS files: ", OUT_RESULT)
message("Intermediate metadata: ", OUT_INTERMEDIATE)
message("Summary: ", SUMMARY_FILE)
message("Finished: ", timestamp())
