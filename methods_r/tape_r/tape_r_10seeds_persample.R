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
  "bulk_deconvolution/output/r_implementations/tape_10seeds_expr_prop"
)

RUN_MODE <- "per_sample"

OUT_PRED <- file.path(
  OUTPUT_ROOT,
  "predictions"
)

OUT_SIGM <- file.path(
  OUTPUT_ROOT,
  "expression",
  RUN_MODE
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
dir.create(OUT_SIGM, recursive = TRUE, showWarnings = FALSE)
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
CHUNK_SIZE          <- 16L
MODES               <- RUN_MODE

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

ARRAY_TASK_ID <- Sys.getenv("SLURM_ARRAY_TASK_ID", unset = "")
SHARD_SUFFIX <- if (nzchar(ARRAY_TASK_ID)) paste0("_task", ARRAY_TASK_ID) else ""

SUMMARY_FILE <- file.path(OUT_LOG, paste0("run_summary", SHARD_SUFFIX, ".tsv"))

TIMINGS_FILE <- file.path(OUT_LOG, paste0("run_timings", SHARD_SUFFIX, ".tsv"))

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

write_signatures <- function(sigm, dataset_id, seed, mode, celltypes) {
  target <- file.path(OUT_SIGM, paste0("seed_", seed), dataset_id)
  dir.create(target, recursive = TRUE, showWarnings = FALSE)

  written <- character(0)

  for (nm in names(sigm)) {
    safe <- gsub("[/ ]", "_", nm)
    path <- file.path(
      target,
      paste0(dataset_id, "_", mode, "_expression_", safe, ".tsv")
    )

    write_output(write.table,
      sigm[[nm]],
      file = path,
      sep = "\t",
      quote = FALSE,
      row.names = TRUE,
      col.names = NA
    )

    written <- c(written, path)
  }

  written
}


write_prediction <- function(pred, path) {
  dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)

  write_output(write.table,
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

  write_output(write.table,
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

  write_output(write.table,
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

  sigm <- as.data.frame(result$sigm, check.names = FALSE)
  colnames(sigm) <- processed$genename
  rownames(sigm) <- processed$celltypes

  list(pred = pred, sigm = list(overall = sigm))
}

predict_per_sample_proportions <- function(model, processed,
                                           chunk_size = CHUNK_SIZE) {
  n_samples <- nrow(processed$test_x)

  pred <- matrix(
    NA_real_,
    nrow = n_samples,
    ncol = length(processed$celltypes),
    dimnames = list(processed$samplename, processed$celltypes)
  )

  n_celltypes <- length(processed$celltypes)
  n_genes <- length(processed$genename)

  sigm_stack <- array(
    NA_real_,
    dim = c(n_samples, n_celltypes, n_genes)
  )

  chunk_size <- max(1L, as.integer(chunk_size))
  starts <- seq(1L, n_samples, by = chunk_size)

  message("Per-sample adaptation: ", n_samples,
          " samples | chunk size ", chunk_size)

  progress <- utils::txtProgressBar(min = 0, max = n_samples, style = 3)
  on.exit(close(progress), add = TRUE)

  for (s in starts) {
    e <- min(s + chunk_size - 1L, n_samples)

    result <- tape_adaptive_chunk(
      model = model,
      chunk_x = processed$test_x[s:e, , drop = FALSE],
      step = ADAPT_STEP,
      max_iter = ADAPT_MAX_ITER
    )

    pred[s:e, ] <- result$pred
    sigm_stack[s:e, , ] <- result$sigm

    utils::setTxtProgressBar(progress, e)

    rm(result)
    gc(verbose = FALSE)

  }

  sigm <- lapply(seq_len(n_celltypes), function(j) {
    frame <- as.data.frame(sigm_stack[, j, ], check.names = FALSE)
    colnames(frame) <- processed$genename
    rownames(frame) <- processed$samplename
    frame
  })
  names(sigm) <- processed$celltypes

  list(
    pred = as.data.frame(pred, check.names = FALSE),
    sigm = sigm
  )
}

save_tape_model <- function(model, processed, seed, path) {
  dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)

  write_output(torch_save,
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

if (length(test_files) != 10L) {
  stop("Expected 10 pseudobulk files in ", TEST_DIR, "; found ", length(test_files))
}

run_numbers <- vapply(test_files, extract_run_number, integer(1))
test_files <- test_files[order(run_numbers)]

if (nzchar(ARRAY_TASK_ID)) {
  task_index <- suppressWarnings(as.integer(ARRAY_TASK_ID))

  if (!grepl("^[0-9]+$", ARRAY_TASK_ID) || is.na(task_index) ||
      task_index < 0L || task_index >= length(test_files)) {
    stop(
      "Array index ", ARRAY_TASK_ID, " is out of range for ",
      length(test_files), " test files."
    )
  }

  test_files <- test_files[task_index + 1L]
  message("Array task ", task_index, ": ", basename(test_files))
} else {
  message("No array index set, processing all test files sequentially")
}

message("Training file: ", TRAIN_PATH)
message("Number of test files to process: ", length(test_files))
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

  write_output(saveRDS,
    processed,
    file.path(intermediate_dir, "processed_data.rds"),
    compress = TRUE
  )

  write_output(write.table,
    processed$genename,
    file.path(intermediate_dir, "genes.tsv"),
    sep = "\t",
    quote = FALSE,
    row.names = FALSE,
    col.names = FALSE
  )

  write_output(write.table,
    processed$celltypes,
    file.path(intermediate_dir, "celltypes.tsv"),
    sep = "\t",
    quote = FALSE,
    row.names = FALSE,
    col.names = FALSE
  )

  write_output(write.table,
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
        write_prediction(result$pred, prediction_file)

        sigm_files <- write_signatures(
          sigm = result$sigm,
          dataset_id = dataset_id,
          seed = seed,
          mode = mode,
          celltypes = processed$celltypes
        )

        status <- "complete"
        error_message <- ""

        message("Saved: ", prediction_file)
        message("Saved cell-type expression: ", length(sigm_files),
                " file(s) in ",
                file.path(OUT_SIGM, paste0("seed_", seed), dataset_id))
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
message("Expression: ", OUT_SIGM)
message("Models: ", OUT_MODEL)
message("Intermediate files: ", OUT_INTERMEDIATE)
message("Summary: ", SUMMARY_FILE)
message("Timings: ", TIMINGS_FILE)
message("Finished: ", timestamp())
