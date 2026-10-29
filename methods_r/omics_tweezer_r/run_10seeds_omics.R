
options(stringsAsFactors = FALSE)

suppressPackageStartupMessages({
  library(torch)
  library(coro)
})

quasar <- list.files(
  "/mnt/ceph-hdd/cold/nhr_ni_starter_26854/bulk_deconvolution/code/quasar_method/quasar_workflow/R",
  full.names = TRUE
)
lapply(quasar, source)

required_functions <- c("omics_process", "omics_train", "omics_predict")
missing_functions <- required_functions[
  !vapply(required_functions, exists, logical(1), mode = "function")
]

if (length(missing_functions) > 0L) {
  stop(
    "The sourced QUASAR workflow does not define: ",
    paste(missing_functions, collapse = ", ")
  )
}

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
  "bulk_deconvolution/output/r_implementations/omicstweezer_10seeds"
)

OUT_PRED      <- file.path(OUTPUT_ROOT, "predictions")
OUT_PER_MODEL <- file.path(OUTPUT_ROOT, "per_model")
OUT_LOG       <- file.path(OUTPUT_ROOT, "logs")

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

for (d in c(OUTPUT_ROOT, OUT_PRED, OUT_PER_MODEL, OUT_LOG)) {
  dir.create(d, recursive = TRUE, showWarnings = FALSE)
}

SCALE_OUTER        <- TRUE
OT_WEIGHT          <- 1.0
BATCH_SIZE         <- 128L
EPOCHS             <- 30L
LEARNING_RATE      <- 1e-4
SEEDS              <- as.integer(2021:2030)
VARIANCE_THRESHOLD <- 0.98
PROCESS_SCALER     <- "ss"

DEVICE     <- "auto"
CUDA_INDEX <- NULL

CONTINUE_ON_ERROR <- TRUE

ARCHITECTURES <- list(
  m256 = list(
    dims  = c(256L, 128L, 64L, 32L),
    drops = c(0, 0, 0, 0)
  ),
  m512 = list(
    dims  = c(512L, 256L, 128L, 64L),
    drops = c(0, 0.3, 0.2, 0.1)
  ),
  m1024 = list(
    dims  = c(1024L, 512L, 256L, 128L),
    drops = c(0, 0.6, 0.3, 0.1)
  )
)

as_numeric_matrix <- function(x, object_name) {
  if (inherits(x, "Matrix")) x <- as.matrix(x)
  x <- as.matrix(x)
  storage.mode(x) <- "double"

  if (length(dim(x)) != 2L) {
    stop(object_name, " must be a two-dimensional matrix or data.frame.")
  }
  if (anyNA(x)) stop(object_name, " contains missing values.")
  if (any(!is.finite(x))) stop(object_name, " contains non-finite values.")

  x
}

orient_training_expression <- function(expr, proportions) {
  expr <- as_numeric_matrix(expr, "training bulk_expression_profiles")
  proportions <- as.matrix(proportions)

  prop_rows <- rownames(proportions)
  prop_cols <- colnames(proportions)

  column_match <- if (!is.null(colnames(expr))) {
    max(
      if (!is.null(prop_rows)) sum(colnames(expr) %in% prop_rows) else 0L,
      if (!is.null(prop_cols)) sum(colnames(expr) %in% prop_cols) else 0L
    )
  } else {
    0L
  }

  row_match <- if (!is.null(rownames(expr))) {
    max(
      if (!is.null(prop_rows)) sum(rownames(expr) %in% prop_rows) else 0L,
      if (!is.null(prop_cols)) sum(rownames(expr) %in% prop_cols) else 0L
    )
  } else {
    0L
  }

  if (row_match > column_match) {
    expr <- t(expr)
  } else if (row_match == 0L && column_match == 0L && nrow(expr) < ncol(expr)) {
    expr <- t(expr)
  }

  if (is.null(rownames(expr))) {
    stop("Training expression matrix must contain gene names.")
  }
  if (is.null(colnames(expr))) {
    stop("Training expression matrix must contain sample names.")
  }

  rownames(expr) <- make.unique(as.character(rownames(expr)))
  colnames(expr) <- make.unique(as.character(colnames(expr)))
  expr
}

orient_training_proportions <- function(proportions, sample_names) {
  proportions <- as_numeric_matrix(
    proportions,
    "training ground_truth_proportions"
  )

  if (!is.null(rownames(proportions)) &&
      all(sample_names %in% rownames(proportions))) {
    proportions <- proportions[sample_names, , drop = FALSE]
  } else if (!is.null(colnames(proportions)) &&
             all(sample_names %in% colnames(proportions))) {
    proportions <- t(proportions[, sample_names, drop = FALSE])
  } else if (nrow(proportions) == length(sample_names)) {
    rownames(proportions) <- sample_names
  } else if (ncol(proportions) == length(sample_names)) {
    proportions <- t(proportions)
    rownames(proportions) <- sample_names
  } else {
    stop(
      "Could not align ground_truth_proportions with the training samples. ",
      "One dimension must equal ", length(sample_names), "."
    )
  }

  if (is.null(colnames(proportions))) {
    stop("ground_truth_proportions must have cell-type names.")
  }

  colnames(proportions) <- make.unique(as.character(colnames(proportions)))
  proportions
}

orient_test_expression <- function(expr, training_genes) {
  expr <- as_numeric_matrix(expr, "test bulk_expression_profiles")

  row_overlap <- if (!is.null(rownames(expr))) {
    sum(rownames(expr) %in% training_genes)
  } else {
    0L
  }

  column_overlap <- if (!is.null(colnames(expr))) {
    sum(colnames(expr) %in% training_genes)
  } else {
    0L
  }

  if (column_overlap > row_overlap) {
    expr <- t(expr)
  } else if (row_overlap == 0L && column_overlap == 0L &&
             nrow(expr) < ncol(expr)) {
    expr <- t(expr)
  }

  if (is.null(rownames(expr))) {
    stop("Test expression matrix must contain gene names.")
  }
  if (is.null(colnames(expr))) {
    colnames(expr) <- paste0("sample_", seq_len(ncol(expr)))
  }

  rownames(expr) <- make.unique(as.character(rownames(expr)))
  colnames(expr) <- make.unique(as.character(colnames(expr)))
  expr
}

load_training_rds <- function(path) {
  object <- readRDS(path)

  if (!is.list(object) || is.null(object$bulk_expression_profiles)) {
    stop("Training RDS must contain $bulk_expression_profiles.")
  }
  if (is.null(object$ground_truth_proportions)) {
    stop("Training RDS must contain $ground_truth_proportions.")
  }

  expression <- orient_training_expression(
    object$bulk_expression_profiles,
    object$ground_truth_proportions
  )

  proportions <- orient_training_proportions(
    object$ground_truth_proportions,
    colnames(expression)
  )

  common_samples <- intersect(colnames(expression), rownames(proportions))
  if (length(common_samples) != ncol(expression)) {
    stop(
      "Not all training samples were found in ground_truth_proportions. ",
      "Matched ", length(common_samples), " of ", ncol(expression), "."
    )
  }

  expression  <- expression[, common_samples, drop = FALSE]
  proportions <- proportions[common_samples, , drop = FALSE]

  list(
    expression = expression,
    proportions = proportions
  )
}

load_test_rds <- function(path, training_genes) {
  object <- readRDS(path)

  if (!is.list(object) || is.null(object$bulk_expression_profiles)) {
    stop("Test RDS must contain $bulk_expression_profiles: ", path)
  }

  orient_test_expression(
    object$bulk_expression_profiles,
    training_genes
  )
}

intersect_genes_train_order <- function(train_expr, test_expr) {
  common <- rownames(train_expr)[rownames(train_expr) %in% rownames(test_expr)]

  if (length(common) == 0L) {
    stop("No intersecting genes between training and test data.")
  }

  list(
    train = train_expr[common, , drop = FALSE],
    test  = test_expr[common, , drop = FALSE],
    genes = common
  )
}

minmax_by_gene <- function(x) {
  minimum <- apply(x, 1L, min)
  maximum <- apply(x, 1L, max)
  range <- maximum - minimum
  safe_range <- ifelse(range == 0, 1, range)

  output <- sweep(sweep(x, 1L, minimum, "-"), 1L, safe_range, "/")
  output[range == 0, ] <- 0
  output
}

renormalize_prediction_rows <- function(x) {
  x <- as.matrix(x)
  row_total <- rowSums(x)
  valid <- is.finite(row_total) & row_total != 0

  x[valid, ] <- x[valid, , drop = FALSE] / row_total[valid]
  x[!valid, ] <- 0
  x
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

extract_run_number <- function(path) {
  value <- sub(".*_([0-9]+)\\.rds$", "\\1", basename(path))
  suppressWarnings(as.integer(value))
}

run_r_ensemble <- function(processed, seed) {
  per_model <- list()

  for (model_name in names(ARCHITECTURES)) {
    architecture <- ARCHITECTURES[[model_name]]

    cat("\nTraining ", model_name, "\n", sep = "")

    fitted_model <- omics_train(
      train_x       = processed$train_x,
      train_y       = processed$train_y,
      test_x        = processed$test_x,
      dims          = architecture$dims,
      drops         = architecture$drops,
      epochs        = EPOCHS,
      batch_size    = BATCH_SIZE,
      device        = DEVICE,
      cuda_index    = CUDA_INDEX,
      learning_rate = LEARNING_RATE,
      loss_weight   = OT_WEIGHT,
      seed          = seed,
      verbose       = TRUE
    )

    per_model[[model_name]] <- omics_predict(
      model       = fitted_model,
      test_x      = processed$test_x,
      celltypes   = processed$celltypes,
      samplename  = processed$samplename,
      batch_size  = BATCH_SIZE,
      device      = DEVICE,
      cuda_index  = CUDA_INDEX,
      verbose     = TRUE
    )

    rm(fitted_model)
    invisible(gc())
    if (torch::cuda_is_available()) torch::cuda_empty_cache()
  }

  averaged <- Reduce(`+`, lapply(per_model, as.matrix)) / length(per_model)
  averaged <- renormalize_prediction_rows(averaged)
  rownames(averaged) <- processed$samplename
  colnames(averaged) <- processed$celltypes

  list(
    averaged = as.data.frame(averaged, check.names = FALSE),
    per_model = per_model
  )
}

prediction_path <- function(test_path, seed = NULL) {
  directory <- if (is.null(seed)) OUT_PRED else file.path(OUT_PRED, paste0("seed_", seed))
  file.path(directory, paste0(tools::file_path_sans_ext(basename(test_path)), "_omicstweezer_proportions.tsv"))
}

outputs_exist <- function(test_path) {
  all(vapply(SEEDS, function(seed) file.exists(prediction_path(test_path, seed)), logical(1)))
}

run_one_test_file <- function(training, test_path, seed) {
  run_id <- tools::file_path_sans_ext(basename(test_path))
  if (!OVERWRITE && file.exists(prediction_path(test_path, seed))) {
    message("Skipping existing prediction: ", prediction_path(test_path, seed))
    return(NULL)
  }
  start_time <- Sys.time()

  cat("\n", paste(rep("=", 80), collapse = ""), "\n", sep = "")
  cat("Processing: ", test_path, "\n", sep = "")
  cat(paste(rep("=", 80), collapse = ""), "\n", sep = "")

  test_expression <- load_test_rds(
    test_path,
    training_genes = rownames(training$expression)
  )

  aligned <- intersect_genes_train_order(
    training$expression,
    test_expression
  )

  cat("Initial intersected gene number: ", length(aligned$genes), "\n", sep = "")

  train_expression <- aligned$train
  test_expression  <- aligned$test

  if (SCALE_OUTER) {
    cat("Applying separate gene-wise MinMax scaling to source and target\n")
    train_expression <- minmax_by_gene(train_expression)
    test_expression  <- minmax_by_gene(test_expression)
  }

  supplied_training <- list(
    X = train_expression,
    obs = as.data.frame(training$proportions, check.names = FALSE),
    var = data.frame(row.names = rownames(train_expression))
  )

  processed <- omics_process(
    simudata = supplied_training,
    real_bulk = test_expression,
    variance_threshold = VARIANCE_THRESHOLD,
    scaler = PROCESS_SCALER
  )

  if (ncol(processed$train_x) == 0L) {
    stop("No genes remained after OmicsTweezer preprocessing.")
  }

  predictions <- run_r_ensemble(processed, seed)

  seed_name <- paste0("seed_", seed)
  seed_pred_dir <- file.path(OUT_PRED, seed_name)
  seed_per_model_root <- file.path(OUT_PER_MODEL, seed_name)
  dir.create(seed_pred_dir, recursive = TRUE, showWarnings = FALSE)
  dir.create(seed_per_model_root, recursive = TRUE, showWarnings = FALSE)

  averaged_file <- file.path(
    seed_pred_dir,
    paste0(run_id, "_omicstweezer_proportions.tsv")
  )
  write_prediction(predictions$averaged, averaged_file)
  cat("Saved averaged prediction: ", averaged_file, "\n", sep = "")

  per_model_dir <- file.path(seed_per_model_root, run_id)
  dir.create(per_model_dir, recursive = TRUE, showWarnings = FALSE)

  model_names <- names(ARCHITECTURES)
  for (i in seq_along(model_names)) {
    model_name <- model_names[[i]]
    prediction <- as.data.frame(
      predictions$per_model[[model_name]],
      check.names = FALSE
    )

    write_prediction(
      prediction,
      file.path(per_model_dir, paste0("model_", i - 1L, ".tsv"))
    )
  }

  elapsed_seconds <- as.numeric(
    difftime(Sys.time(), start_time, units = "secs")
  )

  data.frame(
    test_file = test_path,
    run_id = run_id,
    seed = seed,
    averaged_prediction_file = averaged_file,
    per_model_directory = per_model_dir,
    n_train_samples = ncol(training$expression),
    n_test_samples = ncol(test_expression),
    n_genes_initial_intersection = length(aligned$genes),
    n_genes_after_processing = ncol(processed$train_x),
    n_celltypes = ncol(training$proportions),
    n_ensemble_models = length(ARCHITECTURES),
    scaled = SCALE_OUTER,
    ot_weight = OT_WEIGHT,
    elapsed_seconds = elapsed_seconds,
    status = "success",
    error = NA_character_,
    stringsAsFactors = FALSE
  )
}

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

  run_numbers <- vapply(test_files, extract_run_number, integer(1))
  test_files <- test_files[order(run_numbers)]
  test_files <- select_test_files(test_files)
  if (!OVERWRITE) test_files <- test_files[!vapply(test_files, outputs_exist, logical(1))]
  if (!length(test_files)) {
    message("All selected predictions already exist; nothing to run.")
    return(invisible(NULL))
  }

  cat("Training file: ", TRAIN_PATH, "\n", sep = "")
  cat("Number of test files: ", length(test_files), "\n", sep = "")
  cat("Output root: ", OUTPUT_ROOT, "\n", sep = "")
  cat("Device setting: ", DEVICE, "\n", sep = "")
  cat("Seeds: ", paste(SEEDS, collapse = ", "), "\n", sep = "")

  training <- load_training_rds(TRAIN_PATH)

  cat(
    "Training expression: ", nrow(training$expression), " genes x ",
    ncol(training$expression), " samples\n", sep = ""
  )
  cat(
    "Training proportions: ", nrow(training$proportions), " samples x ",
    ncol(training$proportions), " cell types\n", sep = ""
  )

  summaries <- list()

  for (seed in SEEDS) {
    cat("\n", paste(rep("#", 80), collapse = ""), "\n", sep = "")
    cat("Seed: ", seed, "\n", sep = "")
    cat(paste(rep("#", 80), collapse = ""), "\n", sep = "")

    for (test_path in test_files) {
      run_id <- tools::file_path_sans_ext(basename(test_path))
      summary_name <- paste0("seed_", seed, "__", run_id)

      summary <- tryCatch(
        run_one_test_file(training, test_path, seed),
        error = function(e) {
          message(
            "FAILED: seed ", seed, " | ", run_id, " | ",
            conditionMessage(e)
          )

          failed <- data.frame(
            test_file = test_path,
            run_id = run_id,
            seed = seed,
            averaged_prediction_file = NA_character_,
            per_model_directory = NA_character_,
            n_train_samples = ncol(training$expression),
            n_test_samples = NA_integer_,
            n_genes_initial_intersection = NA_integer_,
            n_genes_after_processing = NA_integer_,
            n_celltypes = ncol(training$proportions),
            n_ensemble_models = length(ARCHITECTURES),
            scaled = SCALE_OUTER,
            ot_weight = OT_WEIGHT,
            elapsed_seconds = NA_real_,
            status = "failed",
            error = conditionMessage(e),
            stringsAsFactors = FALSE
          )

          if (!CONTINUE_ON_ERROR) stop(e)
          failed
        }
      )

      summaries[[summary_name]] <- summary
    }
  }

  summary_table <- do.call(rbind, summaries)
  rownames(summary_table) <- NULL

  summary_file <- file.path(OUT_LOG, paste0("run_summary", SHARD_SUFFIX, ".tsv"))
  write_output(write.table,
    summary_table,
    file = summary_file,
    sep = "\t",
    quote = FALSE,
    row.names = FALSE
  )

  cat("\nFinished all test files.\n")
  cat("Averaged predictions: ", OUT_PRED, "\n", sep = "")
  cat("Per-model predictions: ", OUT_PER_MODEL, "\n", sep = "")
  cat("Run summary: ", summary_file, "\n", sep = "")
}

main()
