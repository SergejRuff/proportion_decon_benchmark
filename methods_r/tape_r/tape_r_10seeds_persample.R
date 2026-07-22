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

PROJ <- "/mnt/ceph-hdd/cold/nhr_ni_starter_26854"

DATA_ROOT <- file.path(
  PROJ,
  "bulk_deconvolution/data/data_derived/covid_immune_atlas/rdsfiles"
)

TRAIN_PATH <- file.path(DATA_ROOT, "train_bulk.rds")
TEST_DIR   <- file.path(DATA_ROOT, "test")

OUTPUT_ROOT <- file.path(
  PROJ,
  "bulk_deconvolution/output/r_implementations/tape_10seeds"
)

RUN_MODE <- "per_sample"

OUT_PRED <- file.path(
  OUTPUT_ROOT,
  "predictions"
)

OUT_MODEL <- file.path(
  OUTPUT_ROOT,
  "models",
  RUN_MODE
)

OUT_INTERMEDIATE <- file.path(
  OUTPUT_ROOT,
  "intermediate",
  RUN_MODE
)

OUT_LOG <- file.path(
  OUTPUT_ROOT,
  "logs",
  RUN_MODE
)

dir.create(OUTPUT_ROOT, recursive = TRUE, showWarnings = FALSE)
dir.create(OUT_PRED, recursive = TRUE, showWarnings = FALSE)
dir.create(OUT_MODEL, recursive = TRUE, showWarnings = FALSE)
dir.create(OUT_INTERMEDIATE, recursive = TRUE, showWarnings = FALSE)
dir.create(OUT_LOG, recursive = TRUE, showWarnings = FALSE)

VARIANCE_THRESHOLD <- 0.98
SCALER              <- "mms"
BATCH_SIZE          <- 128L
EPOCHS              <- 128L
SEEDS               <- 0:9
ADAPT_STEP          <- 300L
ADAPT_MAX_ITER      <- 3L
MODES               <- RUN_MODE

OVERWRITE <- FALSE

SUMMARY_FILE <- file.path(OUT_LOG, "run_summary.tsv")

TIMINGS_FILE <- file.path(OUT_LOG, "run_timings.tsv")

timestamp <- function() {
  format(Sys.time(), "%Y-%m-%d %H:%M:%S")
}

elapsed_seconds <- function(start_time) {
  as.numeric(difftime(Sys.time(), start_time, units = "secs"))
}

extract_run_number <- function(path) {
  x <- sub(
    ".*pseudobulk_run_([0-9]+).*",
    "\\1",
    basename(path)
  )
  suppressWarnings(as.integer(x))
}

write_prediction <- function(pred, path) {
  dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)

  write.table(
    pred,
    file = path,
    sep = "\t",
    quote = FALSE,
    row.names = TRUE,
    col.names = NA
  )
}

empty_summary <- function() {
  data.frame(
    dataset = character(),
    test_file = character(),
    seed = integer(),
    mode = character(),
    prediction_file = character(),
    model_file = character(),
    n_train_samples = integer(),
    n_test_samples = integer(),
    n_genes = integer(),
    n_celltypes = integer(),
    training_seconds = numeric(),
    prediction_seconds = numeric(),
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
      run_summary$seed == row$seed &
      run_summary$mode == row$mode
  )

  if (any(key)) {
    run_summary <<- run_summary[!key, , drop = FALSE]
  }

  run_summary <<- rbind(run_summary, row)

  run_summary <<- run_summary[
    order(
      suppressWarnings(as.integer(sub(".*?([0-9]+)$", "\\1", run_summary$dataset))),
      run_summary$seed,
      match(run_summary$mode, MODES)
    ),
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

empty_timings <- function() {
  data.frame(
    dataset = character(),
    seed = integer(),
    mode = character(),
    training_seconds = numeric(),
    inference_seconds = numeric(),
    completed_at = character(),
    stringsAsFactors = FALSE
  )
}

if (file.exists(TIMINGS_FILE)) {
  run_timings <- tryCatch(
    read.delim(
      TIMINGS_FILE,
      stringsAsFactors = FALSE,
      check.names = FALSE
    ),
    error = function(e) empty_timings()
  )
} else {
  run_timings <- empty_timings()
}

update_timings <- function(row) {
  key <- (
    run_timings$dataset == row$dataset &
      run_timings$seed == row$seed &
      run_timings$mode == row$mode
  )

  if (any(key)) {
    run_timings <<- run_timings[!key, , drop = FALSE]
  }

  run_timings <<- rbind(run_timings, row)

  run_timings <<- run_timings[
    order(
      suppressWarnings(as.integer(sub(".*?([0-9]+)$", "\\1", run_timings$dataset))),
      run_timings$seed,
      match(run_timings$mode, MODES)
    ),
    ,
    drop = FALSE
  ]

  write.table(
    run_timings,
    file = TIMINGS_FILE,
    sep = "\t",
    quote = FALSE,
    row.names = FALSE
  )
}

get_required_component <- function(x, name, path) {
  if (is.null(x[[name]])) {
    stop(
      "Object in ", path,
      " does not contain required component `$", name, "`."
    )
  }

  x[[name]]
}

prepare_training_data <- function(train_object, train_path) {
  expr <- as.matrix(
    get_required_component(
      train_object,
      "bulk_expression_profiles",
      train_path
    )
  )

  prop <- as.data.frame(
    get_required_component(
      train_object,
      "ground_truth_proportions",
      train_path
    ),
    check.names = FALSE
  )

  numeric_columns <- vapply(prop, is.numeric, logical(1))
  prop <- prop[, numeric_columns, drop = FALSE]

  if (ncol(prop) == 0L) {
    stop("No numeric cell-type proportion columns found in ", train_path)
  }

  prop_samples <- rownames(prop)

  if (
    !is.null(prop_samples) &&
      !is.null(colnames(expr)) &&
      all(prop_samples %in% colnames(expr))
  ) {
    expr <- t(expr[, prop_samples, drop = FALSE])

  } else if (
    !is.null(prop_samples) &&
      !is.null(rownames(expr)) &&
      all(prop_samples %in% rownames(expr))
  ) {
    expr <- expr[prop_samples, , drop = FALSE]

  } else if (ncol(expr) == nrow(prop)) {
    expr <- t(expr)

  } else if (nrow(expr) == nrow(prop)) {
    expr <- expr

  } else {
    stop(
      "Could not align training expression and proportions.\n",
      "Expression dimensions: ", paste(dim(expr), collapse = " x "), "\n",
      "Proportion dimensions: ", paste(dim(prop), collapse = " x ")
    )
  }

  if (is.null(rownames(expr))) {
    rownames(expr) <- paste0("sample_", seq_len(nrow(expr)))
  }

  if (is.null(colnames(expr))) {
    stop("Training expression matrix has no gene names.")
  }

  if (!identical(rownames(expr), rownames(prop))) {
    if (all(rownames(expr) %in% rownames(prop))) {
      prop <- prop[rownames(expr), , drop = FALSE]
    } else if (all(rownames(prop) %in% rownames(expr))) {
      expr <- expr[rownames(prop), , drop = FALSE]
    } else {
      stop("Training expression and proportion sample names cannot be aligned.")
    }
  }

  if (anyNA(expr)) {
    stop("Training expression contains missing values.")
  }

  if (anyNA(prop)) {
    stop("Training proportions contain missing values.")
  }

  storage.mode(expr) <- "double"
  prop <- as.matrix(prop)
  storage.mode(prop) <- "double"

  list(
    X = expr,
    obs = prop,
    var = data.frame(row.names = colnames(expr))
  )
}

prepare_test_bulk <- function(test_object, test_path, training_genes) {
  expr <- as.matrix(
    get_required_component(
      test_object,
      "bulk_expression_profiles",
      test_path
    )
  )

  row_overlap <- if (is.null(rownames(expr))) {
    0L
  } else {
    sum(rownames(expr) %in% training_genes)
  }

  col_overlap <- if (is.null(colnames(expr))) {
    0L
  } else {
    sum(colnames(expr) %in% training_genes)
  }

  if (row_overlap > col_overlap) {
    real_bulk <- expr
  } else if (col_overlap > row_overlap) {
    real_bulk <- t(expr)
  } else if (nrow(expr) >= ncol(expr)) {
    real_bulk <- expr
  } else {
    real_bulk <- t(expr)
  }

  if (is.null(rownames(real_bulk))) {
    stop("Test expression matrix has no gene names: ", test_path)
  }

  if (is.null(colnames(real_bulk))) {
    colnames(real_bulk) <- paste0("sample_", seq_len(ncol(real_bulk)))
  }

  if (anyNA(real_bulk)) {
    stop("Test expression contains missing values: ", test_path)
  }

  storage.mode(real_bulk) <- "double"
  real_bulk
}

predict_overall_proportions <- function(model, processed) {
  adapted_model <- tape_clone_model(model)

  result <- tape_adaptive_stage(
    model = adapted_model,
    data_np = processed$test_x,
    step = ADAPT_STEP,
    max_iter = ADAPT_MAX_ITER,
    verbose = FALSE
  )

  pred <- as.data.frame(
    result$pred,
    check.names = FALSE
  )

  colnames(pred) <- processed$celltypes
  rownames(pred) <- processed$samplename
  pred
}

predict_per_sample_proportions <- function(model, processed) {
  n_samples <- nrow(processed$test_x)
  n_celltypes <- length(processed$celltypes)

  pred <- matrix(
    NA_real_,
    nrow = n_samples,
    ncol = n_celltypes,
    dimnames = list(
      processed$samplename,
      processed$celltypes
    )
  )

  message(
    "Per-sample adaptation: ",
    n_samples,
    " samples"
  )

  base_encoder_state <- lapply(model$encoder$state_dict(), function(x) x$clone())
  base_decoder_state <- lapply(model$decoder$state_dict(), function(x) x$clone())

  work_model <- tape_clone_model(model)

  progress <- utils::txtProgressBar(
    min = 0,
    max = n_samples,
    style = 3
  )
  on.exit(close(progress), add = TRUE)

  for (i in seq_len(n_samples)) {
    work_model$encoder$load_state_dict(base_encoder_state)
    work_model$decoder$load_state_dict(base_decoder_state)

    result <- tape_adaptive_stage(
      model = work_model,
      data_np = processed$test_x[i, , drop = FALSE],
      step = ADAPT_STEP,
      max_iter = ADAPT_MAX_ITER,
      verbose = FALSE
    )

    pred[i, ] <- result$pred[1, ]
    utils::setTxtProgressBar(progress, i)

    rm(result)

    gc(verbose = FALSE)
    if (cuda_is_available()) {
      try(cuda_empty_cache(), silent = TRUE)
    }
  }

  as.data.frame(pred, check.names = FALSE)
}

save_tape_model <- function(model, processed, seed, path) {
  dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)

  torch_save(
    list(
      encoder_state_dict = model$encoder$state_dict(),
      decoder_state_dict = model$decoder$state_dict(),
      input_dim = ncol(processed$train_x),
      output_dim = ncol(processed$train_y),
      genes = processed$genename,
      celltypes = processed$celltypes,
      seed = seed,
      batch_size = BATCH_SIZE,
      epochs = EPOCHS,
      variance_threshold = VARIANCE_THRESHOLD,
      scaler = SCALER
    ),
    path
  )
}

message("TAPE R 10-seed workflow")
message("Started: ", timestamp())
message("CUDA available: ", cuda_is_available())

if (!file.exists(TRAIN_PATH)) {
  stop("Training RDS not found: ", TRAIN_PATH)
}

if (!dir.exists(TEST_DIR)) {
  stop("Test directory not found: ", TEST_DIR)
}

test_files <- list.files(
  TEST_DIR,
  pattern = "^pseudobulk_run_[0-9]+\\.rds$",
  full.names = TRUE
)

if (length(test_files) == 0L) {
  stop("No pseudobulk test RDS files found in: ", TEST_DIR)
}

run_numbers <- vapply(test_files, extract_run_number, integer(1))
test_files <- test_files[order(run_numbers)]

message("Training file: ", TRAIN_PATH)
message("Number of test files: ", length(test_files))
message("Seeds: ", paste(SEEDS, collapse = ", "))
message("Modes: ", paste(MODES, collapse = ", "))

train_object <- readRDS(TRAIN_PATH)
simudata <- prepare_training_data(train_object, TRAIN_PATH)
rm(train_object)
gc(verbose = FALSE)

for (test_path in test_files) {
  dataset_start <- Sys.time()
  dataset_id <- tools::file_path_sans_ext(basename(test_path))

  message("\n", paste(rep("=", 80), collapse = ""))
  message("Dataset: ", dataset_id)
  message("Test file: ", test_path)
  message(paste(rep("=", 80), collapse = ""))

  intermediate_dir <- file.path(OUT_INTERMEDIATE, dataset_id)
  dir.create(intermediate_dir, recursive = TRUE, showWarnings = FALSE)

  test_object <- readRDS(test_path)
  real_bulk <- prepare_test_bulk(
    test_object = test_object,
    test_path = test_path,
    training_genes = colnames(simudata$X)
  )
  rm(test_object)

  processed <- tape_process(
    simudata = simudata,
    real_bulk = real_bulk,
    variance_threshold = VARIANCE_THRESHOLD,
    scaler = SCALER
  )

  saveRDS(
    processed,
    file.path(intermediate_dir, "processed_data.rds"),
    compress = TRUE
  )

  write.table(
    processed$genename,
    file.path(intermediate_dir, "genes.tsv"),
    sep = "\t",
    quote = FALSE,
    row.names = FALSE,
    col.names = FALSE
  )

  write.table(
    processed$celltypes,
    file.path(intermediate_dir, "celltypes.tsv"),
    sep = "\t",
    quote = FALSE,
    row.names = FALSE,
    col.names = FALSE
  )

  write.table(
    processed$samplename,
    file.path(intermediate_dir, "samplenames.tsv"),
    sep = "\t",
    quote = FALSE,
    row.names = FALSE,
    col.names = FALSE
  )

  message(
    "Processed dimensions: training ",
    nrow(processed$train_x), " x ", ncol(processed$train_x),
    "; test ",
    nrow(processed$test_x), " x ", ncol(processed$test_x)
  )

  for (seed in SEEDS) {
    message("\n--- ", dataset_id, " | seed ", seed, " ---")

    overall_file <- file.path(
      OUT_PRED,
      "overall",
      paste0("seed_", seed),
      paste0(dataset_id, "_adapted_proportions.tsv")
    )

    per_sample_file <- file.path(
      OUT_PRED,
      "per_sample",
      paste0("seed_", seed),
      paste0(dataset_id, "_adapted_proportions.tsv")
    )

    model_file <- file.path(
      OUT_MODEL,
      paste0("seed_", seed),
      paste0(dataset_id, "_model_state_dict.pt")
    )

    requested_files <- c(
      overall = overall_file,
      per_sample = per_sample_file
    )

    modes_to_run <- MODES[
      OVERWRITE |
        !file.exists(requested_files[MODES])
    ]

    if (length(modes_to_run) == 0L) {
      message("Both prediction files already exist; skipping training.")
      next
    }

    training_start <- Sys.time()

    model <- tryCatch(
      tape_train(
        train_x = processed$train_x,
        train_y = processed$train_y,
        batch_size = BATCH_SIZE,
        epochs = EPOCHS,
        seed = seed
      ),
      error = function(e) {
        for (mode in modes_to_run) {
          update_summary(data.frame(
            dataset = dataset_id,
            test_file = test_path,
            seed = seed,
            mode = mode,
            prediction_file = requested_files[[mode]],
            model_file = model_file,
            n_train_samples = nrow(processed$train_x),
            n_test_samples = nrow(processed$test_x),
            n_genes = ncol(processed$train_x),
            n_celltypes = ncol(processed$train_y),
            training_seconds = elapsed_seconds(training_start),
            prediction_seconds = NA_real_,
            status = "training_error",
            message = conditionMessage(e),
            completed_at = timestamp(),
            stringsAsFactors = FALSE
          ))

          update_timings(data.frame(
            dataset = dataset_id,
            seed = seed,
            mode = mode,
            training_seconds = elapsed_seconds(training_start),
            inference_seconds = NA_real_,
            completed_at = timestamp(),
            stringsAsFactors = FALSE
          ))
        }

        message("Training failed: ", conditionMessage(e))
        NULL
      }
    )

    if (is.null(model)) {
      next
    }

    training_time <- elapsed_seconds(training_start)
    save_tape_model(
      model = model,
      processed = processed,
      seed = seed,
      path = model_file
    )

    for (mode in modes_to_run) {
      message(
        "Prediction mode: ",
        mode,
        " | dataset: ",
        dataset_id,
        " | seed: ",
        seed
      )

      prediction_start <- Sys.time()

      result <- tryCatch(
        {
          if (mode == "overall") {
            predict_overall_proportions(
              model = model,
              processed = processed
            )
          } else {
            predict_per_sample_proportions(
              model = model,
              processed = processed
            )
          }
        },
        error = function(e) e
      )

      prediction_time <- elapsed_seconds(prediction_start)

      if (inherits(result, "error")) {
        status <- "prediction_error"
        error_message <- conditionMessage(result)

        message(
          "Prediction failed for ",
          dataset_id,
          ", seed ",
          seed,
          ", mode ",
          mode,
          ": ",
          error_message
        )
      } else {
        prediction_file <- requested_files[[mode]]
        write_prediction(result, prediction_file)

        status <- "complete"
        error_message <- ""

        message("Saved: ", prediction_file)
      }

      update_summary(data.frame(
        dataset = dataset_id,
        test_file = test_path,
        seed = seed,
        mode = mode,
        prediction_file = requested_files[[mode]],
        model_file = model_file,
        n_train_samples = nrow(processed$train_x),
        n_test_samples = nrow(processed$test_x),
        n_genes = ncol(processed$train_x),
        n_celltypes = ncol(processed$train_y),
        training_seconds = training_time,
        prediction_seconds = prediction_time,
        status = status,
        message = error_message,
        completed_at = timestamp(),
        stringsAsFactors = FALSE
      ))

      update_timings(data.frame(
        dataset = dataset_id,
        seed = seed,
        mode = mode,
        training_seconds = training_time,
        inference_seconds = prediction_time,
        completed_at = timestamp(),
        stringsAsFactors = FALSE
      ))

      rm(result)
      gc(verbose = FALSE)

      if (cuda_is_available()) {
        try(cuda_empty_cache(), silent = TRUE)
      }
    }

    rm(model)
    gc(verbose = FALSE)

    if (cuda_is_available()) {
      try(cuda_empty_cache(), silent = TRUE)
    }
  }

  rm(real_bulk, processed)
  gc(verbose = FALSE)

  if (cuda_is_available()) {
    try(cuda_empty_cache(), silent = TRUE)
  }

  message(
    "Finished dataset ",
    dataset_id,
    " in ",
    round(elapsed_seconds(dataset_start), 1),
    " seconds."
  )
}

message("\nFinished all datasets.")
message("Predictions: ", OUT_PRED)
message("Models: ", OUT_MODEL)
message("Intermediate files: ", OUT_INTERMEDIATE)
message("Summary: ", SUMMARY_FILE)
message("Timings: ", TIMINGS_FILE)
message("Finished: ", timestamp())