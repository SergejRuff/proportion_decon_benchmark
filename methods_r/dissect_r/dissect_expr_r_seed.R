#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(torch)
  library(Matrix)
})

PROJ <- "/mnt/ceph-hdd/cold/nhr_ni_starter_26854"

DISSECT_SRC_DIR <- file.path(
  PROJ,
  "bulk_deconvolution/code/quasar_method/quasar_workflow/R"
)

source_files <- list.files(DISSECT_SRC_DIR, pattern = "\\.R$", full.names = TRUE)

if (length(source_files) == 0L) {
  stop("No R source files found in: ", DISSECT_SRC_DIR)
}

invisible(lapply(source_files, source))

if (!exists("dissect_expr", mode = "function")) {
  stop("Could not find `dissect_expr()` after sourcing the R files.")
}

## ---------------------------------------------------------------------------
## Paths
## ---------------------------------------------------------------------------

INPUT_ROOT <- file.path(
  PROJ,
  "bulk_deconvolution/output/r_implementations/dissect_10seeds_default5/needed_for_expr"
)

SIM_DATA_PATH <- file.path(INPUT_ROOT, "train_sim_data_with_layers.rds")
TEST_DIR      <- file.path(INPUT_ROOT, "test")

OUTPUT_ROOT <- file.path(
  PROJ,
  "bulk_deconvolution/output/r_implementations/dissect_10seeds_default5"
)

OUT_EXPR <- file.path(OUTPUT_ROOT, "expression")
OUT_LOG  <- file.path(OUTPUT_ROOT, "logs", "expression")

dir.create(OUT_EXPR, recursive = TRUE, showWarnings = FALSE)
dir.create(OUT_LOG, recursive = TRUE, showWarnings = FALSE)

## ---------------------------------------------------------------------------
## Settings
##
## Every dissect_expr() argument is left at the package default so the run
## matches the shipped DISSECT configuration. Only the seed varies.
## ---------------------------------------------------------------------------

SEEDS <- 0:9

NORMALIZE_SIMULATED <- "cpm"
NORMALIZE_TEST      <- "cpm"
N_STEPS_EXPR        <- 5000
EXPR_SCALING        <- "p99"
LATENT_DIM          <- 128
BATCH_SIZE          <- 128
LR                  <- 1e-3
BETA_VAE            <- 0.01
LAMBDA_CONS         <- 0.1
DEVICE              <- "auto"

## FALSE makes reruns skip datasets and seeds that already completed.
OVERWRITE <- FALSE

## Write the scaled_counts matrix in addition to the raw estimates. This is
## roughly the same size again on disk.
SAVE_SCALED <- FALSE

ARRAY_TASK_ID <- Sys.getenv("SLURM_ARRAY_TASK_ID", unset = "")
SHARD_SUFFIX <- if (nzchar(ARRAY_TASK_ID)) paste0("_task", ARRAY_TASK_ID) else ""

SUMMARY_FILE <- file.path(
  OUT_LOG,
  paste0("expression_summary", SHARD_SUFFIX, ".tsv")
)

## ---------------------------------------------------------------------------
## Helpers
## ---------------------------------------------------------------------------

timestamp <- function() format(Sys.time(), "%Y-%m-%d %H:%M:%S")

log_msg <- function(fmt, ...) {
  message("[", timestamp(), "] ", sprintf(fmt, ...))
}

elapsed_seconds <- function(start_time) {
  as.numeric(difftime(Sys.time(), start_time, units = "secs"))
}

expression_dir <- function(dataset_id, seed) {
  file.path(OUT_EXPR, paste0("seed_", seed), dataset_id)
}

write_matrix <- function(matrix_object, path) {
  dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)

  temp <- file.path(
    dirname(path),
    paste0(".", basename(path), ".tmp.", Sys.getpid())
  )

  on.exit(if (file.exists(temp)) unlink(temp), add = TRUE)

  write.table(
    matrix_object,
    file = temp,
    sep = "\t",
    quote = FALSE,
    row.names = TRUE,
    col.names = NA
  )

  file.rename(temp, path)
}

result_is_complete <- function(dataset_id, seed, celltypes) {
  target <- expression_dir(dataset_id, seed)

  if (!dir.exists(target)) {
    return(FALSE)
  }

  expected <- file.path(
    target,
    paste0(dataset_id, "_expression_", gsub("[/ ]", "_", celltypes), ".tsv")
  )

  all(file.exists(expected)) && all(file.info(expected)$size > 0)
}

empty_summary <- function() {
  data.frame(
    dataset = character(),
    seed = integer(),
    n_genes = integer(),
    n_samples = integer(),
    n_celltypes = integer(),
    output_dir = character(),
    elapsed_seconds = numeric(),
    status = character(),
    message = character(),
    completed_at = character(),
    stringsAsFactors = FALSE
  )
}

if (file.exists(SUMMARY_FILE)) {
  run_summary <- tryCatch(
    read.delim(SUMMARY_FILE, stringsAsFactors = FALSE, check.names = FALSE),
    error = function(e) empty_summary()
  )
} else {
  run_summary <- empty_summary()
}

update_summary <- function(row) {
  key <- run_summary$dataset == row$dataset & run_summary$seed == row$seed

  if (any(key)) {
    run_summary <<- run_summary[!key, , drop = FALSE]
  }

  run_summary <<- rbind(run_summary, row)

  run_summary <<- run_summary[
    order(
      suppressWarnings(
        as.integer(sub(".*?([0-9]+)$", "\\1", run_summary$dataset))
      ),
      run_summary$seed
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

## ---------------------------------------------------------------------------
## Inputs
## ---------------------------------------------------------------------------

log_msg("DISSECT expression estimation")
log_msg("CUDA available: %s", cuda_is_available())

if (!file.exists(SIM_DATA_PATH)) {
  stop(
    "Simulated training data with layers not found: ", SIM_DATA_PATH,
    "\nRun build_dissect_expr_inputs.R first."
  )
}

if (!dir.exists(TEST_DIR)) {
  stop("Prepared test directory not found: ", TEST_DIR)
}

log_msg("Reading simulated training data: %s", SIM_DATA_PATH)
sim_data <- readRDS(SIM_DATA_PATH)

if (is.null(sim_data$layers)) {
  stop("`sim_data` has no `layers`; dissect_expr() cannot run.")
}

celltype_names <- sim_data$celltype_names

log_msg(
  "Training data: %d samples x %d genes | %d cell types",
  nrow(sim_data$X), ncol(sim_data$X), length(celltype_names)
)
log_msg("Cell types: %s", paste(celltype_names, collapse = ", "))

test_files <- list.files(
  TEST_DIR,
  pattern = "^pseudobulk_run_[0-9]+\\.rds$",
  full.names = TRUE
)

if (length(test_files) == 0L) {
  stop("No prepared test files found in: ", TEST_DIR)
}

run_numbers <- suppressWarnings(
  as.integer(sub(".*pseudobulk_run_([0-9]+)\\.rds$", "\\1", basename(test_files)))
)
test_files <- test_files[order(run_numbers)]

if (nzchar(ARRAY_TASK_ID)) {
  task_index <- as.integer(ARRAY_TASK_ID)

  if (is.na(task_index) || task_index < 0L || task_index >= length(test_files)) {
    stop(
      "Array index ", ARRAY_TASK_ID, " is out of range for ",
      length(test_files), " test files."
    )
  }

  test_files <- test_files[task_index + 1L]
  log_msg("Array task %d: %s", task_index, basename(test_files))
} else {
  log_msg("No array index set, processing all test files sequentially")
}

log_msg("Test files to process: %d", length(test_files))
log_msg("Seeds: %s", paste(SEEDS, collapse = ", "))
log_msg("Output: %s", OUT_EXPR)

## ---------------------------------------------------------------------------
## Main loop
## ---------------------------------------------------------------------------

for (test_path in test_files) {
  dataset_id <- tools::file_path_sans_ext(basename(test_path))

  message("\n", strrep("=", 80))
  log_msg("Dataset: %s", dataset_id)
  message(strrep("=", 80))

  test_object <- readRDS(test_path)

  bulk <- test_object$bulk
  fractions <- test_object$fractions

  if (is.null(bulk) || is.null(fractions)) {
    stop("Prepared test file is missing `bulk` or `fractions`: ", test_path)
  }

  log_msg(
    "Test bulk: %d genes x %d samples", nrow(bulk), ncol(bulk)
  )

  for (seed in SEEDS) {
    target <- expression_dir(dataset_id, seed)

    if (!OVERWRITE && result_is_complete(dataset_id, seed, celltype_names)) {
      log_msg("SKIP | %s | seed %d | results already exist", dataset_id, seed)

      update_summary(data.frame(
        dataset = dataset_id,
        seed = seed,
        n_genes = nrow(bulk),
        n_samples = ncol(bulk),
        n_celltypes = length(celltype_names),
        output_dir = target,
        elapsed_seconds = NA_real_,
        status = "skipped_existing",
        message = "",
        completed_at = timestamp(),
        stringsAsFactors = FALSE
      ))

      next
    }

    message("\n", strrep("-", 80))
    log_msg("Dataset: %s | seed: %d", dataset_id, seed)
    message(strrep("-", 80))

    seed_start <- Sys.time()

    result <- tryCatch(
      dissect_expr(
        bulk = bulk,
        fractions = fractions,
        sim_data = sim_data,
        normalize_simulated = NORMALIZE_SIMULATED,
        normalize_test = NORMALIZE_TEST,
        n_steps_expr = N_STEPS_EXPR,
        expr_scaling = EXPR_SCALING,
        latent_dim = LATENT_DIM,
        batch_size = BATCH_SIZE,
        lr = LR,
        beta_vae = BETA_VAE,
        lambda_cons = LAMBDA_CONS,
        seed = seed,
        device = DEVICE
      ),
      error = function(e) e
    )

    seed_elapsed <- elapsed_seconds(seed_start)

    if (inherits(result, "error")) {
      log_msg(
        "FAILED | %s | seed %d | %s",
        dataset_id, seed, conditionMessage(result)
      )

      update_summary(data.frame(
        dataset = dataset_id,
        seed = seed,
        n_genes = nrow(bulk),
        n_samples = ncol(bulk),
        n_celltypes = length(celltype_names),
        output_dir = target,
        elapsed_seconds = seed_elapsed,
        status = "failed",
        message = conditionMessage(result),
        completed_at = timestamp(),
        stringsAsFactors = FALSE
      ))

      gc(verbose = FALSE)
      if (cuda_is_available()) try(cuda_empty_cache(), silent = TRUE)

      next
    }

    dir.create(target, recursive = TRUE, showWarnings = FALSE)

    for (ct in names(result$expression_layered)) {
      safe <- gsub("[/ ]", "_", ct)

      write_matrix(
        result$expression_layered[[ct]],
        file.path(target, paste0(dataset_id, "_expression_", safe, ".tsv"))
      )
    }

    write.table(
      result$expression_combined,
      file = file.path(target, paste0(dataset_id, "_expression_combined.tsv")),
      sep = "\t",
      quote = FALSE,
      row.names = FALSE
    )

    if (SAVE_SCALED) {
      write_matrix(
        result$scaled_counts,
        file.path(target, paste0(dataset_id, "_scaled_counts.tsv"))
      )
    }

    writeLines(
      result$genes,
      file.path(target, paste0(dataset_id, "_genes.txt"))
    )

    writeLines(
      result$celltypes,
      file.path(target, paste0(dataset_id, "_celltypes.txt"))
    )

    log_msg(
      "Saved %d cell-type matrices in %s (%.1f s)",
      length(result$expression_layered), target, seed_elapsed
    )

    update_summary(data.frame(
      dataset = dataset_id,
      seed = seed,
      n_genes = length(result$genes),
      n_samples = ncol(bulk),
      n_celltypes = length(result$celltypes),
      output_dir = target,
      elapsed_seconds = seed_elapsed,
      status = "complete",
      message = "",
      completed_at = timestamp(),
      stringsAsFactors = FALSE
    ))

    rm(result)
    gc(verbose = FALSE)

    if (cuda_is_available()) {
      try(cuda_empty_cache(), silent = TRUE)
    }
  }

  rm(test_object, bulk, fractions)
  gc(verbose = FALSE)
}

log_msg("Finished.")
log_msg("Expression: %s", OUT_EXPR)
log_msg("Summary: %s", SUMMARY_FILE)