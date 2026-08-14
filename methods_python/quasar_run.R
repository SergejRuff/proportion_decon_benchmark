#!/usr/bin/env Rscript

rm(list = ls())

options(stringsAsFactors = FALSE)

suppressPackageStartupMessages({
  library(Matrix)
})

PROJ <- "/mnt/ceph-hdd/cold/nhr_ni_starter_26854/bulk_deconvolution"

quasar <- list.files(
  file.path(PROJ, "code/quasar_method/quasar_workflow/R"),
  full.names = TRUE
)
invisible(lapply(quasar, source))

if (!exists("quasar", mode = "function")) {
  stop("The sourced QUASAR workflow does not define a `quasar()` function.")
}

set.seed(0)

# ---------------------------------------------------------------------------
# Paths
#
# The reference here is a simulated training bulk rather than a single-cell
# object, so no cell-type or donor columns are involved: the cell types come
# from the columns of its ground-truth proportions.
# ---------------------------------------------------------------------------

DATA_ROOT <- file.path(PROJ,
                       "data/data_derived/covid_immune_atlas/rdsfiles")

TRAIN_PATH <- file.path(DATA_ROOT, "train_bulk.rds")
TEST_DIR   <- file.path(DATA_ROOT, "test")

out_base <- file.path(PROJ, "output/quasar_cov")

rds_dir <- file.path(out_base, "quasar_predictions")
log_dir <- file.path(out_base, "logs")

tsv_base <- file.path(out_base, "predictions")

tsv_mean <- file.path(tsv_base, "mean")
tsv_var  <- file.path(tsv_base, "variance")
tsv_ci   <- file.path(tsv_base, "confidence_intervals")
tsv_pi   <- file.path(tsv_base, "prediction_intervals")

for (d in c(out_base, rds_dir, log_dir, tsv_base,
            tsv_mean, tsv_var, tsv_ci, tsv_pi)) {
  dir.create(d, recursive = TRUE, showWarnings = FALSE)
}

OVERWRITE <- FALSE

# ---------------------------------------------------------------------------
# Helpers
# ---------------------------------------------------------------------------

log_msg <- function(fmt, ...) {
  message("[", format(Sys.time(), "%H:%M:%S"), "] ", sprintf(fmt, ...))
}

write_props <- function(mat, file) {
  mat <- as.matrix(mat)
  df <- data.frame(sample = rownames(mat), mat, check.names = FALSE,
                   stringsAsFactors = FALSE)
  write.table(df, file = file, sep = "\t", quote = FALSE,
              row.names = FALSE, col.names = TRUE)
  invisible(dim(mat))
}

#' Flatten an S4 object or list into a named list, so the return value of
#' quasar() can be inspected without knowing which of the two it is.
unwrap <- function(x) {
  if (isS4(x)) {
    sn <- methods::slotNames(x)
    return(setNames(lapply(sn, function(s) methods::slot(x, s)), sn))
  }
  as.list(x)
}

#' Locate a component of the QUASAR result by trying the plausible names in
#' turn. The exact naming varies between workflow versions, so the alternatives
#' are searched rather than assumed, and what was found is reported.
pick_field <- function(res, candidates, label, required = TRUE) {
  for (nm in candidates) {
    if (!is.null(res[[nm]])) {
      log_msg("  %s <- $%s", label, nm)
      return(res[[nm]])
    }
  }

  if (required) {
    stop(label, " not found in the QUASAR result. Tried: ",
         paste(candidates, collapse = ", "),
         "\n  available: ", paste(names(res), collapse = ", "))
  }

  log_msg("  %s: not present", label)
  NULL
}

#' Coerce a component to samples x cell types, transposing when the workflow
#' returned the other orientation.
orient <- function(m, samples, celltypes) {
  if (is.null(m)) return(NULL)

  m <- as.matrix(m)

  if (nrow(m) != length(samples) && ncol(m) == length(samples)) {
    m <- t(m)
  }

  if (nrow(m) == length(samples)) rownames(m) <- samples
  if (ncol(m) == length(celltypes)) colnames(m) <- celltypes

  m
}

#' Interval components may be returned as a pair of matrices, as a list keyed by
#' level, or as a single matrix of bounds. All three are normalised to a list of
#' level -> list(lower, upper).
collect_intervals <- function(obj, samples, celltypes, label) {
  if (is.null(obj)) return(list())

  lower_names <- c("lower", "lwr", "ci_l", "l", "min")
  upper_names <- c("upper", "upr", "ci_r", "u", "max")

  as_pair <- function(x) {
    x <- unwrap(x)

    lo <- NULL
    hi <- NULL

    for (nm in lower_names) if (!is.null(x[[nm]])) { lo <- x[[nm]]; break }
    for (nm in upper_names) if (!is.null(x[[nm]])) { hi <- x[[nm]]; break }

    if (is.null(lo) || is.null(hi)) return(NULL)

    list(lower = orient(lo, samples, celltypes),
         upper = orient(hi, samples, celltypes))
  }

  direct <- as_pair(obj)

  if (!is.null(direct)) {
    log_msg("  %s: single level", label)
    return(list(default = direct))
  }

  parts <- unwrap(obj)

  out <- list()

  for (nm in names(parts)) {
    pair <- as_pair(parts[[nm]])
    if (!is.null(pair)) out[[nm]] <- pair
  }

  if (length(out)) {
    log_msg("  %s: %d level(s) -> %s", label, length(out),
            paste(names(out), collapse = ", "))
  } else {
    log_msg("  %s: could not be interpreted, skipping", label)
  }

  out
}

expected_tsv <- function(ds) {
  c(mean = file.path(tsv_mean, paste0(ds, "_quasar_mean.tsv")),
    variance = file.path(tsv_var, paste0(ds, "_quasar_variance.tsv")))
}

tsv_status <- function(ds) {
  f <- expected_tsv(ds)
  sz <- file.size(f)
  ok <- file.exists(f) & !is.na(sz) & sz > 0
  names(ok) <- names(f)
  ok
}

# ---------------------------------------------------------------------------
# Training bulk
#
# QUASAR is given a simulated bulk with known proportions rather than a
# single-cell object. The cell types therefore come from the columns of
# ground_truth_proportions, and no cell-type or donor metadata is needed.
# ---------------------------------------------------------------------------

stopifnot(file.exists(TRAIN_PATH), dir.exists(TEST_DIR))

log_msg("Reading training bulk: %s", TRAIN_PATH)

train <- readRDS(TRAIN_PATH)

if (!is.list(train) || is.null(train$bulk_expression_profiles)) {
  stop("The training RDS must contain $bulk_expression_profiles.")
}

if (is.null(train$ground_truth_proportions)) {
  stop("The training RDS must contain $ground_truth_proportions.")
}

train_expr <- as.matrix(train$bulk_expression_profiles)
train_prop <- as.matrix(train$ground_truth_proportions)

# The proportions are samples x cell types; the expression is genes x samples.
# A transposed export would otherwise fail deep inside quasar().
if (nrow(train_prop) != ncol(train_expr)) {
  if (ncol(train_prop) == ncol(train_expr)) {
    log_msg("  transposing training proportions")
    train_prop <- t(train_prop)
  } else {
    stop("Training proportions are ", nrow(train_prop), " x ", ncol(train_prop),
         " but the expression has ", ncol(train_expr), " samples.")
  }
}

if (!is.null(rownames(train_prop)) && !is.null(colnames(train_expr))) {
  shared <- intersect(colnames(train_expr), rownames(train_prop))

  if (length(shared) != ncol(train_expr)) {
    stop("Only ", length(shared), " of ", ncol(train_expr),
         " training samples appear in ground_truth_proportions.")
  }

  train_expr <- train_expr[, shared, drop = FALSE]
  train_prop <- train_prop[shared, , drop = FALSE]
}

ref_celltypes <- colnames(train_prop)

log_msg("Training expression: %d genes x %d samples",
        nrow(train_expr), ncol(train_expr))
log_msg("Training proportions: %d samples x %d cell types",
        nrow(train_prop), ncol(train_prop))
log_msg("Cell types (%d): %s",
        length(ref_celltypes), paste(ref_celltypes, collapse = ", "))

cat("\nMean training proportion per cell type:\n")
print(round(colMeans(train_prop), 4))

# quasar() is handed the training object itself, so whatever internal
# representation it expects is built from the same fields the file carries.
train_ref <- train

# ---------------------------------------------------------------------------
# Test datasets
# ---------------------------------------------------------------------------

bulk_files <- list.files(TEST_DIR, pattern = "\\.rds$", full.names = TRUE,
                         ignore.case = TRUE)

if (length(bulk_files) == 0L) stop("No .rds test files found in: ", TEST_DIR)

# Sorting on the trailing run number keeps pseudobulk_run_10 last rather than
# second, so the array index matches the run it names.
run_no <- suppressWarnings(as.integer(gsub("\\D", "",
                                          basename(bulk_files))))
bulk_files <- bulk_files[order(run_no, basename(bulk_files))]

dataset_names <- tools::file_path_sans_ext(basename(bulk_files))

log_msg("Test datasets found (%d):", length(dataset_names))
for (k in seq_along(dataset_names)) {
  log_msg("  [%d] %s", k - 1L, dataset_names[k])
}

# A Slurm array index selects one dataset, so the runs go in parallel. The
# index is zero-based to match --array=0-9. Without one, every dataset is
# processed in sequence, which keeps the script usable interactively.
args <- commandArgs(trailingOnly = TRUE)

task_id <- if (length(args) >= 1L) {
  suppressWarnings(as.integer(args[1]))
} else {
  env <- Sys.getenv("SLURM_ARRAY_TASK_ID", unset = NA_character_)
  if (is.na(env) || !nzchar(env)) NA_integer_ else suppressWarnings(as.integer(env))
}

if (!is.na(task_id)) {
  if (task_id < 0L || task_id >= length(bulk_files)) {
    stop("Array index ", task_id, " is out of range: ",
         length(bulk_files), " dataset(s) available (0-",
         length(bulk_files) - 1L, ").")
  }

  sel <- task_id + 1L
  bulk_files <- bulk_files[sel]
  dataset_names <- dataset_names[sel]

  log_msg("Array task %d: processing %s", task_id, dataset_names)
} else {
  log_msg("No array index given, processing all datasets in sequence")
}

log_msg("Overwrite existing output: %s", OVERWRITE)

all_results <- list()
run_status <- list()

for (i in seq_along(bulk_files)) {

  bf <- bulk_files[i]
  ds <- dataset_names[i]

  message("\n==================  ", ds, "  ==================")

  st <- tsv_status(ds)

  if (all(st) && !isTRUE(OVERWRITE)) {
    log_msg("  mean and variance already written, skipping")

    rds_file <- file.path(rds_dir, paste0(ds, "_quasar.rds"))
    if (file.exists(rds_file)) all_results[[ds]] <- readRDS(rds_file)

    run_status[[length(run_status) + 1L]] <- data.frame(
      dataset = ds, status = "skipped",
      stringsAsFactors = FALSE
    )

    next
  }

  res <- tryCatch({

    bulk <- readRDS(bf)

    expr <- as.matrix(bulk$bulk_expression_profiles)

    log_msg("  bulk: %d genes x %d samples", nrow(expr), ncol(expr))

    shared <- intersect(rownames(expr), rownames(train_expr))
    log_msg("  shared genes with the training bulk: %d", length(shared))

    if (length(shared) < 50) {
      stop(ds, ": only ", length(shared),
           " genes shared with the training bulk -- aborting.")
    }

    log_msg("  running quasar()")

    fit <- quasar(expr, ref = train_ref)

    parts <- unwrap(fit)

    log_msg("  result: %s | fields: %s",
            if (isS4(fit)) "S4 object" else "list",
            paste(names(parts), collapse = ", "))

    samples <- colnames(expr)

    mean_mat <- orient(
      pick_field(parts,
                 c("mean", "proportions", "cell_proportions", "p_hat",
                   "estimates", "prediction", "predictions"),
                 "mean"),
      samples, ref_celltypes
    )

    samples <- rownames(mean_mat)
    celltypes <- colnames(mean_mat)

    log_msg("  mean: %d samples x %d cell types",
            nrow(mean_mat), ncol(mean_mat))

    var_mat <- orient(
      pick_field(parts,
                 c("variance", "variances", "var", "sigma2", "p_hat_var"),
                 "variance", required = FALSE),
      samples, celltypes
    )

    ci <- collect_intervals(
      pick_field(parts,
                 c("ci", "confidence_intervals", "conf_int", "CI"),
                 "confidence intervals", required = FALSE),
      samples, celltypes, "confidence intervals"
    )

    pi <- collect_intervals(
      pick_field(parts,
                 c("pi", "prediction_intervals", "pred_int", "PI"),
                 "prediction intervals", required = FALSE),
      samples, celltypes, "prediction intervals"
    )

    saveRDS(fit, file.path(rds_dir, paste0(ds, "_quasar.rds")))

    write_props(mean_mat, file.path(tsv_mean, paste0(ds, "_quasar_mean.tsv")))

    if (!is.null(var_mat)) {
      write_props(var_mat, file.path(tsv_var, paste0(ds, "_quasar_variance.tsv")))
    } else {
      # The completion check looks for this file, so an empty placeholder would
      # mask a missing component. Write nothing and let the rerun repeat it.
      log_msg("  no variance component to write")
    }

    write_intervals <- function(intervals, dir_path, tag) {
      for (lv in names(intervals)) {
        suffix <- if (identical(lv, "default")) "" else paste0("_", lv)

        lo_dir <- file.path(dir_path, if (identical(lv, "default")) "lower"
                            else file.path(lv, "lower"))
        hi_dir <- file.path(dir_path, if (identical(lv, "default")) "upper"
                            else file.path(lv, "upper"))

        dir.create(lo_dir, recursive = TRUE, showWarnings = FALSE)
        dir.create(hi_dir, recursive = TRUE, showWarnings = FALSE)

        write_props(intervals[[lv]]$lower,
                    file.path(lo_dir,
                              paste0(ds, "_quasar_", tag, suffix, "_lower.tsv")))
        write_props(intervals[[lv]]$upper,
                    file.path(hi_dir,
                              paste0(ds, "_quasar_", tag, suffix, "_upper.tsv")))
      }
    }

    write_intervals(ci, tsv_ci, "ci")
    write_intervals(pi, tsv_pi, "pi")

    log_msg("  wrote mean%s%s%s",
            if (!is.null(var_mat)) ", variance" else "",
            if (length(ci)) sprintf(", %d CI level(s)", length(ci)) else "",
            if (length(pi)) sprintf(", %d PI level(s)", length(pi)) else "")

    list(
      dataset    = ds,
      samples    = samples,
      cell_types = celltypes,
      mean       = mean_mat,
      variance   = var_mat,
      ci         = ci,
      pi         = pi,
      fit        = fit
    )

  }, error = function(e) {
    warning(ds, ": QUASAR failed -- ", conditionMessage(e))
    NULL
  })

  if (!is.null(res)) all_results[[ds]] <- res

  st_after <- tsv_status(ds)

  run_status[[length(run_status) + 1L]] <- data.frame(
    dataset = ds,
    status = if (is.null(res)) "failed" else "complete",
    n_tsv_present = sum(st_after),
    n_tsv_expected = length(st_after),
    stringsAsFactors = FALSE
  )

  gc(verbose = FALSE)
}

# Array tasks run concurrently, so the combined objects are written per task
# and only merged into one file when the script processed every dataset.
tag <- if (!is.na(task_id)) sprintf("_task%d", task_id) else ""

saveRDS(all_results,
        file.path(out_base, sprintf("all_quasar_predictions%s.rds", tag)))

if (length(run_status)) {
  run_status <- do.call(rbind, run_status)
  write.table(run_status,
              file.path(log_dir, sprintf("run_status%s.tsv", tag)),
              sep = "\t", quote = FALSE, row.names = FALSE)
  cat("\n"); print(run_status, row.names = FALSE)
}

cat("\nDone.\n")
cat("  rds:  ", rds_dir, "\n", sep = "")
cat("  tsv:  ", tsv_base, "\n", sep = "")
cat("  logs: ", log_dir, "\n", sep = "")