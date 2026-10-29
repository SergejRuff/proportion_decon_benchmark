options(stringsAsFactors = FALSE)

suppressPackageStartupMessages({
  library(torch)
  library(coro)
})

QUASAR_R_DIR <- paste0(
  "/mnt/ceph-hdd/cold/nhr_ni_starter_26854/",
  "bulk_deconvolution/code/quasar_method/quasar_workflow/R"
)

quasar_files <- list.files(
  QUASAR_R_DIR,
  pattern = "\\.[Rr]$",
  full.names = TRUE
)

if (length(quasar_files) == 0L) {
  stop("No R files found in: ", QUASAR_R_DIR)
}

invisible(lapply(quasar_files, source))

required_functions <- c("scaden_process", "scaden_predict")
missing_functions <- required_functions[
  !vapply(required_functions, exists, logical(1), mode = "function")
]

if (length(missing_functions) > 0L) {
  stop(
    "The sourced QUASAR files do not define: ",
    paste(missing_functions, collapse = ", ")
  )
}


# =============================================================================
# 0) Paths
# =============================================================================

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

DATA_ROOT <- paste0(
  "/mnt/ceph-hdd/cold/nhr_ni_starter_26854/",
  "bulk_deconvolution/data/data_derived/covid_immune_atlas/rdsfiles"
)

TRAIN_PATH <- file.path(DATA_ROOT, "train_bulk.rds")
TEST_DIR   <- file.path(DATA_ROOT, "test")

OUTPUT_ROOT <- paste0(
  "/mnt/ceph-hdd/cold/nhr_ni_starter_26854/",
  "bulk_deconvolution/output/r_implementations/scaden_r_10seed"
)

OUT_INTERMEDIATE <- file.path(OUTPUT_ROOT, "intermediate")
OUT_MODEL        <- file.path(OUTPUT_ROOT, "models")
OUT_PRED         <- file.path(OUTPUT_ROOT, "predictions")
OUT_LOG          <- file.path(OUTPUT_ROOT, "logs")

ARRAY_TASK_ID <- Sys.getenv("SLURM_ARRAY_TASK_ID", unset = "")
SHARD_SUFFIX <- if (nzchar(ARRAY_TASK_ID)) paste0("_task", ARRAY_TASK_ID) else ""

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

for (directory in c(
  OUTPUT_ROOT,
  OUT_INTERMEDIATE,
  OUT_MODEL,
  OUT_PRED,
  OUT_LOG
)) {
  dir.create(directory, recursive = TRUE, showWarnings = FALSE)
}


# =============================================================================
# 1) Settings copied from the Python run
# =============================================================================

VAR_CUTOFF   <- 0.1
BATCH_SIZE   <- 128L
LEARNING_RATE <- 1e-4
NUM_STEPS    <- 5000L
SEEDS        <- 0:9

SHUFFLE_BUFFER <- 1000L

DEVICE <- if (torch::cuda_is_available()) {
  torch::torch_device("cuda")
} else {
  torch::torch_device("cpu")
}

ARCHITECTURES <- list(
  m256 = list(
    hidden_units = c(256L, 128L, 64L, 32L),
    dropout_rates = c(0, 0, 0, 0)
  ),
  m512 = list(
    hidden_units = c(512L, 256L, 128L, 64L),
    dropout_rates = c(0, 0.3, 0.2, 0.1)
  ),
  m1024 = list(
    hidden_units = c(1024L, 512L, 256L, 128L),
    dropout_rates = c(0, 0.6, 0.3, 0.1)
  )
)


# =============================================================================
# 2) Input helpers
# =============================================================================

as_numeric_matrix <- function(x, object_name) {
  if (inherits(x, "Matrix")) {
    x <- as.matrix(x)
  }

  x <- as.matrix(x)
  storage.mode(x) <- "double"

  if (length(dim(x)) != 2L) {
    stop(object_name, " must be a two-dimensional matrix or data.frame.")
  }

  if (anyNA(x)) {
    stop(object_name, " contains missing values.")
  }

  if (any(!is.finite(x))) {
    stop(object_name, " contains non-finite values.")
  }

  x
}


load_training_rds <- function(path) {
  object <- readRDS(path)

  if (!is.list(object) || is.null(object$bulk_expression_profiles)) {
    stop("Training RDS must contain $bulk_expression_profiles.")
  }

  if (is.null(object$ground_truth_proportions)) {
    stop("Training RDS must contain $ground_truth_proportions.")
  }

  expression <- as_numeric_matrix(
    object$bulk_expression_profiles,
    "training bulk_expression_profiles"
  )

  proportions <- as_numeric_matrix(
    object$ground_truth_proportions,
    "training ground_truth_proportions"
  )

  if (is.null(rownames(expression)) || is.null(colnames(expression))) {
    stop("Training expression must have gene and sample names.")
  }

  if (is.null(colnames(proportions))) {
    stop("Training proportions must have cell-type column names.")
  }

  # Expected RDS layout: genes x samples for expression and
  # samples x cell types for proportions. Handle the transposed alternatives.
  sample_names <- NULL

  if (!is.null(rownames(proportions)) &&
      all(colnames(expression) %in% rownames(proportions))) {
    sample_names <- colnames(expression)
    proportions <- proportions[sample_names, , drop = FALSE]

  } else if (!is.null(colnames(proportions)) &&
             all(colnames(expression) %in% colnames(proportions))) {
    sample_names <- colnames(expression)
    proportions <- t(proportions[, sample_names, drop = FALSE])

  } else if (!is.null(rownames(proportions)) &&
             all(rownames(expression) %in% rownames(proportions))) {
    expression <- t(expression)
    sample_names <- colnames(expression)
    proportions <- proportions[sample_names, , drop = FALSE]

  } else if (ncol(expression) == nrow(proportions)) {
    sample_names <- colnames(expression)
    rownames(proportions) <- sample_names

  } else if (nrow(expression) == nrow(proportions)) {
    expression <- t(expression)
    sample_names <- colnames(expression)
    rownames(proportions) <- sample_names

  } else {
    stop(
      "Could not align training expression with ground_truth_proportions."
    )
  }

  rownames(expression) <- make.unique(as.character(rownames(expression)))
  colnames(expression) <- make.unique(as.character(colnames(expression)))

  if (is.null(rownames(proportions))) {
    rownames(proportions) <- colnames(expression)
  }

  proportions <- proportions[
    colnames(expression),
    ,
    drop = FALSE
  ]

  row_sums <- rowSums(proportions)
  if (any(abs(row_sums - 1) > 0.05)) {
    warning(
      sprintf(
        paste0(
          "Training proportions do not all sum to approximately 1 ",
          "(minimum %.3f; maximum %.3f)."
        ),
        min(row_sums),
        max(row_sums)
      )
    )
  }

  list(
    expression = expression,
    proportions = proportions,
    sim_data = list(
      train_x = t(expression),
      train_y = proportions
    )
  )
}


load_test_rds <- function(path, training_genes) {
  object <- readRDS(path)

  if (!is.list(object) || is.null(object$bulk_expression_profiles)) {
    stop("Test RDS must contain $bulk_expression_profiles: ", path)
  }

  expression <- as_numeric_matrix(
    object$bulk_expression_profiles,
    paste0("test bulk_expression_profiles in ", basename(path))
  )

  if (is.null(rownames(expression)) || is.null(colnames(expression))) {
    stop("Test expression must have gene and sample names: ", path)
  }

  row_hits <- sum(rownames(expression) %in% training_genes)
  col_hits <- sum(colnames(expression) %in% training_genes)

  if (col_hits > row_hits) {
    expression <- t(expression)
  }

  rownames(expression) <- make.unique(as.character(rownames(expression)))
  colnames(expression) <- make.unique(as.character(colnames(expression)))

  # Return genes x samples, matching the bulk_data convention used elsewhere.
  expression
}


extract_run_number <- function(path) {
  value <- sub(
    "^pseudobulk_run_([0-9]+)\\.rds$",
    "\\1",
    basename(path)
  )

  suppressWarnings(as.integer(value))
}


write_prediction <- function(x, path) {
  write_output(write.table,
    x,
    file = path,
    sep = "\t",
    quote = FALSE,
    row.names = TRUE,
    col.names = NA
  )
}


# =============================================================================
# 3) Exact-step Scaden trainer matching the official Python training call
# =============================================================================

set_scaden_seed <- function(seed) {
  set.seed(as.integer(seed))
  torch::torch_manual_seed(as.integer(seed))
  invisible(seed)
}


initialize_scaden_weight <- function(module) {
  if (inherits(module, "nn_linear")) {
    torch::with_no_grad({
      torch::nn_init_xavier_uniform_(module$weight)

      if (!is.null(module$bias)) {
        module$bias$fill_(0)
      }
    })
  }
}


make_scaden_model <- function(
  input_dim,
  output_dim,
  hidden_units,
  dropout_rates,
  device
) {
  model <- torch::nn_sequential(
    torch::nn_linear(input_dim, hidden_units[[1L]]),
    torch::nn_relu(),
    torch::nn_dropout(dropout_rates[[1L]]),

    torch::nn_linear(hidden_units[[1L]], hidden_units[[2L]]),
    torch::nn_relu(),
    torch::nn_dropout(dropout_rates[[2L]]),

    torch::nn_linear(hidden_units[[2L]], hidden_units[[3L]]),
    torch::nn_relu(),
    torch::nn_dropout(dropout_rates[[3L]]),

    torch::nn_linear(hidden_units[[3L]], hidden_units[[4L]]),
    torch::nn_relu(),
    torch::nn_dropout(dropout_rates[[4L]]),

    torch::nn_linear(hidden_units[[4L]], output_dim),
    torch::nn_softmax(dim = 2)
  )$to(device = device)

  model$apply(initialize_scaden_weight)
  model
}


# Reproduce Dataset.shuffle(buffer_size = 1000). One epoch is emitted as a
# buffer-shuffled index order. A new order is generated for each repetition.
buffer_shuffle_order <- function(n, buffer_size = 1000L) {
  n <- as.integer(n)
  buffer_size <- min(as.integer(buffer_size), n)

  if (n <= 1L) {
    return(seq_len(n))
  }

  buffer <- seq_len(buffer_size)
  next_input <- buffer_size + 1L
  output <- integer(n)

  for (position in seq_len(n)) {
    selected <- sample.int(length(buffer), size = 1L)
    output[[position]] <- buffer[[selected]]

    if (next_input <= n) {
      buffer[[selected]] <- next_input
      next_input <- next_input + 1L
    } else if (length(buffer) == 1L) {
      buffer <- integer(0)
    } else {
      buffer <- buffer[-selected]
    }
  }

  output
}


make_infinite_batch_stream <- function(
  n_samples,
  batch_size,
  shuffle_buffer
) {
  remaining <- integer(0)

  function() {
    while (length(remaining) < batch_size) {
      remaining <<- c(
        remaining,
        buffer_shuffle_order(
          n = n_samples,
          buffer_size = shuffle_buffer
        )
      )
    }

    indices <- remaining[seq_len(batch_size)]

    if (length(remaining) == batch_size) {
      remaining <<- integer(0)
    } else {
      remaining <<- remaining[-seq_len(batch_size)]
    }

    indices
  }
}


train_one_scaden_model <- function(
  train_x,
  train_y,
  architecture,
  model_name,
  seed,
  num_steps,
  batch_size,
  learning_rate,
  shuffle_buffer,
  device
) {
  # The Python implementation constructs each ensemble member with the same
  # supplied seed, so reset both random streams for every architecture.
  set_scaden_seed(seed)

  model <- make_scaden_model(
    input_dim = ncol(train_x),
    output_dim = ncol(train_y),
    hidden_units = architecture$hidden_units,
    dropout_rates = architecture$dropout_rates,
    device = device
  )

  optimizer <- torch::optim_adam(
    model$parameters,
    lr = learning_rate,
    betas = c(0.9, 0.999),
    eps = 1e-7
  )

  x_tensor <- torch::torch_tensor(
    train_x,
    dtype = torch::torch_float()
  )

  y_tensor <- torch::torch_tensor(
    train_y,
    dtype = torch::torch_float()
  )

  next_batch <- make_infinite_batch_stream(
    n_samples = nrow(train_x),
    batch_size = batch_size,
    shuffle_buffer = shuffle_buffer
  )

  losses <- numeric(num_steps)
  start_time <- Sys.time()
  model$train()

  cat(
    sprintf(
      "\nTraining %s | seed %d | %d steps\n",
      model_name,
      seed,
      num_steps
    )
  )

  for (step in seq_len(num_steps)) {
    indices <- next_batch()

    x_batch <- x_tensor[indices, ]$to(device = device)
    y_batch <- y_tensor[indices, ]$to(device = device)

    optimizer$zero_grad()

    output <- model(x_batch)

    # Official Scaden uses mean squared error.
    loss <- torch::nnf_mse_loss(
      input = output,
      target = y_batch,
      reduction = "mean"
    )

    loss$backward()
    optimizer$step()

    losses[[step]] <- as.numeric(loss$item())

    if (step == 1L || step %% 100L == 0L || step == num_steps) {
      elapsed <- as.numeric(
        difftime(Sys.time(), start_time, units = "secs")
      )

      cat(
        sprintf(
          "\r%-6s step %4d/%4d | loss %.6f | elapsed %.1f min",
          model_name,
          step,
          num_steps,
          losses[[step]],
          elapsed / 60
        )
      )

      flush.console()
    }
  }

  cat("\n")

  list(
    model = model,
    losses = losses,
    final_loss = losses[[num_steps]],
    mean_last_100_loss = mean(tail(losses, min(100L, length(losses))))
  )
}


train_scaden_exact_steps <- function(
  train_x,
  train_y,
  seed,
  num_steps = 5000L,
  batch_size = 128L,
  learning_rate = 1e-4,
  shuffle_buffer = 1000L,
  device = DEVICE
) {
  train_x <- as_numeric_matrix(train_x, "processed training matrix")
  train_y <- as_numeric_matrix(train_y, "processed training proportions")

  if (nrow(train_x) != nrow(train_y)) {
    stop("train_x and train_y must contain the same number of samples.")
  }

  fitted <- list()

  for (model_name in names(ARCHITECTURES)) {
    fitted[[model_name]] <- train_one_scaden_model(
      train_x = train_x,
      train_y = train_y,
      architecture = ARCHITECTURES[[model_name]],
      model_name = model_name,
      seed = seed,
      num_steps = num_steps,
      batch_size = batch_size,
      learning_rate = learning_rate,
      shuffle_buffer = shuffle_buffer,
      device = device
    )
  }

  list(
    model256 = fitted$m256$model,
    model512 = fitted$m512$model,
    model1024 = fitted$m1024$model,
    loss256 = fitted$m256$losses,
    loss512 = fitted$m512$losses,
    loss1024 = fitted$m1024$losses,
    final_loss256 = fitted$m256$final_loss,
    final_loss512 = fitted$m512$final_loss,
    final_loss1024 = fitted$m1024$final_loss,
    mean_last_100_loss256 = fitted$m256$mean_last_100_loss,
    mean_last_100_loss512 = fitted$m512$mean_last_100_loss,
    mean_last_100_loss1024 = fitted$m1024$mean_last_100_loss,
    celltypes = colnames(train_y),
    train_samples = rownames(train_x),
    inputdim = ncol(train_x),
    outputdim = ncol(train_y),
    batch_size = batch_size,
    learning_rate = learning_rate,
    num_steps = num_steps,
    seed = seed,
    device = device
  )
}


save_model_outputs <- function(fit, model_dir) {
  if (dir.exists(model_dir) && OVERWRITE) {
    unlink(model_dir, recursive = TRUE, force = TRUE)
  }

  dir.create(model_dir, recursive = TRUE, showWarnings = FALSE)

  write_output(torch::torch_save,
    fit$model256$state_dict(),
    file.path(model_dir, "m256_state_dict.pt")
  )

  write_output(torch::torch_save,
    fit$model512$state_dict(),
    file.path(model_dir, "m512_state_dict.pt")
  )

  write_output(torch::torch_save,
    fit$model1024$state_dict(),
    file.path(model_dir, "m1024_state_dict.pt")
  )

  loss_table <- data.frame(
    step = seq_len(fit$num_steps),
    m256 = fit$loss256,
    m512 = fit$loss512,
    m1024 = fit$loss1024
  )

  write_output(write.table,
    loss_table,
    file = file.path(model_dir, "training_losses.tsv"),
    sep = "\t",
    quote = FALSE,
    row.names = FALSE
  )

  metadata <- fit[
    c(
      "celltypes",
      "train_samples",
      "inputdim",
      "outputdim",
      "batch_size",
      "learning_rate",
      "num_steps",
      "seed",
      "final_loss256",
      "final_loss512",
      "final_loss1024",
      "mean_last_100_loss256",
      "mean_last_100_loss512",
      "mean_last_100_loss1024"
    )
  ]

  write_output(saveRDS, metadata, file.path(model_dir, "metadata.rds"))
}


# =============================================================================
# 4) Per-dataset processing and per-seed training
# =============================================================================

process_one_test_file <- function(training, test_path) {
  run_id <- tools::file_path_sans_ext(basename(test_path))

  cat("\n", paste(rep("=", 80), collapse = ""), "\n", sep = "")
  cat("Preparing: ", test_path, "\n", sep = "")
  cat(paste(rep("=", 80), collapse = ""), "\n", sep = "")

  test_expression <- load_test_rds(
    test_path,
    training_genes = rownames(training$expression)
  )

  processed <- scaden_process(
    sim_data = training$sim_data,
    bulk_data = test_expression,
    mode = "scaden",
    var_cutoff = VAR_CUTOFF,
    top_var_genes = NULL,
    verbose = TRUE
  )

  intermediate_dir <- file.path(OUT_INTERMEDIATE, run_id)
  dir.create(
    intermediate_dir,
    recursive = TRUE,
    showWarnings = FALSE
  )

  processed_file <- file.path(intermediate_dir, "processed.rds")
  write_output(saveRDS, processed, processed_file)

  list(
    run_id = run_id,
    test_file = test_path,
    processed = processed,
    processed_file = processed_file,
    n_test_samples = nrow(processed$test_x),
    n_train_samples = nrow(processed$train_x),
    n_genes = ncol(processed$train_x),
    n_celltypes = ncol(processed$train_y)
  )
}


prediction_path <- function(test_path, seed = NULL) {
  directory <- if (is.null(seed)) OUT_PRED else file.path(OUT_PRED, paste0("seed_", seed))
  file.path(directory, paste0(tools::file_path_sans_ext(basename(test_path)), "_scaden_predictions.txt"))
}

outputs_exist <- function(test_path) {
  all(vapply(SEEDS, function(seed) file.exists(prediction_path(test_path, seed)), logical(1)))
}

run_one_seed <- function(processed_run, seed) {
  run_id <- processed_run$run_id
  if (!OVERWRITE && file.exists(prediction_path(run_id, seed))) {
    message("Skipping existing prediction: ", prediction_path(run_id, seed))
    return(NULL)
  }
  seed_name <- paste0("seed_", seed)
  start_time <- Sys.time()

  cat("\n", paste(rep("-", 80), collapse = ""), "\n", sep = "")
  cat("Dataset: ", run_id, " | seed: ", seed, "\n", sep = "")
  cat(paste(rep("-", 80), collapse = ""), "\n", sep = "")

  fit <- train_scaden_exact_steps(
    train_x = processed_run$processed$train_x,
    train_y = processed_run$processed$train_y,
    seed = seed,
    num_steps = NUM_STEPS,
    batch_size = BATCH_SIZE,
    learning_rate = LEARNING_RATE,
    shuffle_buffer = SHUFFLE_BUFFER,
    device = DEVICE
  )

  prediction_result <- scaden_predict(
    fit = fit,
    test_x = processed_run$processed$test_x,
    device = DEVICE
  )

  prediction_dir <- file.path(OUT_PRED, seed_name)
  dir.create(
    prediction_dir,
    recursive = TRUE,
    showWarnings = FALSE
  )

  prediction_file <- file.path(
    prediction_dir,
    paste0(run_id, "_scaden_predictions.txt")
  )

  write_prediction(
    prediction_result$average_output,
    prediction_file
  )

  model_dir <- file.path(
    OUT_MODEL,
    seed_name,
    run_id
  )

  save_model_outputs(fit, model_dir)

  elapsed_seconds <- as.numeric(
    difftime(Sys.time(), start_time, units = "secs")
  )

  cat("Saved prediction: ", prediction_file, "\n", sep = "")
  cat("Saved model states: ", model_dir, "\n", sep = "")

  summary <- data.frame(
    seed = as.integer(seed),
    test_file = processed_run$test_file,
    run_id = run_id,
    processed_file = processed_run$processed_file,
    model_dir = model_dir,
    prediction_file = prediction_file,
    n_train_samples = processed_run$n_train_samples,
    n_test_samples = processed_run$n_test_samples,
    n_genes = processed_run$n_genes,
    n_celltypes = processed_run$n_celltypes,
    var_cutoff = VAR_CUTOFF,
    batch_size = BATCH_SIZE,
    learning_rate = LEARNING_RATE,
    num_steps = NUM_STEPS,
    final_loss_m256 = fit$final_loss256,
    final_loss_m512 = fit$final_loss512,
    final_loss_m1024 = fit$final_loss1024,
    elapsed_seconds = elapsed_seconds,
    stringsAsFactors = FALSE
  )

  rm(prediction_result, fit)
  invisible(gc())

  if (torch::cuda_is_available()) {
    torch::cuda_empty_cache()
  }

  summary
}


# =============================================================================
# 5) Main loop
# =============================================================================

main <- function() {
  if (!file.exists(TRAIN_PATH)) {
    stop("Training file not found: ", TRAIN_PATH)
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
    stop("No pseudobulk_run_*.rds files found in: ", TEST_DIR)
  }

  # Match Python's sorted(Path.glob(...)) behavior.
  test_files <- sort(test_files)
  test_files <- select_test_files(test_files)
  if (!OVERWRITE) test_files <- test_files[!vapply(test_files, outputs_exist, logical(1))]
  if (!length(test_files)) {
    message("All selected predictions already exist; nothing to run.")
    return(invisible(NULL))
  }

  cat("Training file: ", TRAIN_PATH, "\n", sep = "")
  cat("Number of test files: ", length(test_files), "\n", sep = "")
  cat("Seeds: ", paste(SEEDS, collapse = ", "), "\n", sep = "")
  cat("Output root: ", OUTPUT_ROOT, "\n", sep = "")
  cat("Device: ", as.character(DEVICE), "\n", sep = "")
  cat("Variance cutoff: ", VAR_CUTOFF, "\n", sep = "")
  cat("Batch size: ", BATCH_SIZE, "\n", sep = "")
  cat("Learning rate: ", LEARNING_RATE, "\n", sep = "")
  cat("Training steps per model: ", NUM_STEPS, "\n", sep = "")

  training <- load_training_rds(TRAIN_PATH)

  cat(
    "Training expression: ",
    nrow(training$expression),
    " genes x ",
    ncol(training$expression),
    " samples\n",
    sep = ""
  )

  cat(
    "Training proportions: ",
    nrow(training$proportions),
    " samples x ",
    ncol(training$proportions),
    " cell types\n",
    sep = ""
  )

  summaries <- list()
  summary_file <- file.path(OUT_LOG, paste0("run_summary", SHARD_SUFFIX, ".tsv"))

  for (test_path in test_files) {
    processed_run <- process_one_test_file(
      training = training,
      test_path = test_path
    )

    for (seed in SEEDS) {
      key <- paste0(processed_run$run_id, "_seed_", seed)

      summaries[[key]] <- run_one_seed(
        processed_run = processed_run,
        seed = seed
      )
      if (is.null(summaries[[key]])) next

      summary_table <- do.call(rbind, summaries)
      rownames(summary_table) <- NULL

      write_output(write.table,
        summary_table,
        file = summary_file,
        sep = "\t",
        quote = FALSE,
        row.names = FALSE
      )
    }

    rm(processed_run)
    invisible(gc())

    if (torch::cuda_is_available()) {
      torch::cuda_empty_cache()
    }
  }

  cat("\nFinished all test files and seeds.\n")
  cat("Intermediate files: ", OUT_INTERMEDIATE, "\n", sep = "")
  cat("Model states: ", OUT_MODEL, "\n", sep = "")
  cat("Predictions: ", OUT_PRED, "\n", sep = "")
  cat("Summary: ", summary_file, "\n", sep = "")
}


main()
