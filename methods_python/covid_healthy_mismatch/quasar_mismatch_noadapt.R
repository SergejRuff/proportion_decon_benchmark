#!/usr/bin/env Rscript
# =============================================================================
# quasar_mismatch_noadapt.R
#
# Same data, reference and QUASAR model as quasar_mismatch.R, but WITHOUT domain
# adaptation: no MixUp predictive-consistency loss and no OT alignment
# (mixup_lambdas = c(0, 0, 0), ot_weight = 0, alignment = FALSE; identical to the
# "none" condition of run_meth_realbulk/quasar_no_adapt/run_quasar_real_ablation.R).
# Everything else stays at the quasar() defaults, so the comparison with
# quasar_mismatch.R isolates the effect of domain adaptation.
#
# Output: PROJ/output/quasar_mismatch_noadapt/ (same layout and file names as
# quasar_mismatch.R) plus logs/adaptation_check_<dataset>.tsv, which records the
# maximum MixUp and OT loss per ensemble member (both must be 0).
# =============================================================================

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



DATA_ROOT <- file.path(PROJ,
                       "data/data_derived/covid_immune_atlas/rdsfiles")

TRAIN_PATH <- file.path(DATA_ROOT, "train_healthy_pb.RDS")
TEST_DIR   <- file.path(DATA_ROOT, "test")

out_base <- file.path(PROJ, "output/quasar_mismatch_noadapt")

# Domain adaptation switched off (see header); all other arguments are quasar() defaults.
NO_ADAPT <- list(mixup_lambdas = c(0, 0, 0), ot_weight = 0, alignment = FALSE)

max_abs <- function(x) {
  x <- suppressWarnings(as.numeric(x))
  x <- x[is.finite(x)]
  if (length(x)) max(abs(x)) else 0
}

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

# Default: preserve existing results. Set OVERWRITE=TRUE to replace them.
OVERWRITE <- identical(toupper(trimws(Sys.getenv("OVERWRITE", "FALSE"))), "TRUE")

write_output <- function(writer, object, file, ...) {
  if (is.character(file) && length(file) == 1L &&
      file.exists(file) && !OVERWRITE) return(invisible(NULL))
  writer(object, file, ...)
}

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
  write_output(write.table, df, file = file, sep = "\t", quote = FALSE,
              row.names = FALSE, col.names = TRUE)
  invisible(dim(mat))
}


unwrap <- function(x) {
  if (isS4(x)) {
    sn <- methods::slotNames(x)
    return(setNames(lapply(sn, function(s) methods::slot(x, s)), sn))
  }
  as.list(x)
}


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


# QUASAR returns four separate variance components and flat interval bounds, so
# the completion check names one file from each group rather than a single
# "variance" file that is never written.
expected_tsv <- function(ds) {
  c(mean = file.path(tsv_mean, paste0(ds, "_quasar_mean.tsv")),
    model_variance = file.path(tsv_var,
                               paste0(ds, "_quasar_model_variance.tsv")),
    ci_lower = file.path(tsv_ci, "lower",
                         paste0(ds, "_quasar_ci_lower.tsv")),
    pi_lower = file.path(tsv_pi, "lower",
                         paste0(ds, "_quasar_pi_lower.tsv")))
}

tsv_status <- function(ds) {
  f <- expected_tsv(ds)
  sz <- file.size(f)
  ok <- file.exists(f) & !is.na(sz) & sz > 0
  names(ok) <- names(f)
  ok
}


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


train_ref <- train

# ---------------------------------------------------------------------------
# Test datasets
# ---------------------------------------------------------------------------

bulk_files <- list.files(TEST_DIR, pattern = "\\.rds$", full.names = TRUE,
                         ignore.case = TRUE)

if (length(bulk_files) != 10L) stop("Expected 10 .rds test files in ", TEST_DIR, "; found ", length(bulk_files))


run_no <- suppressWarnings(as.integer(gsub("\\D", "",
                                          basename(bulk_files))))
bulk_files <- bulk_files[order(run_no, basename(bulk_files))]

dataset_names <- tools::file_path_sans_ext(basename(bulk_files))

log_msg("Test datasets found (%d):", length(dataset_names))
for (k in seq_along(dataset_names)) {
  log_msg("  [%d] %s", k - 1L, dataset_names[k])
}


# A zero-based CLI argument or Slurm task ID selects one bulk dataset.
args <- commandArgs(trailingOnly = TRUE)
task_arg <- if (length(args)) args[1L] else
  Sys.getenv("SLURM_ARRAY_TASK_ID", unset = NA_character_)
task_id <- NA_integer_
if (!is.na(task_arg)) {
  task_id <- suppressWarnings(as.integer(task_arg))
  if (!grepl("^[0-9]+$", task_arg) || is.na(task_id)) {
    stop("Array index must be a non-negative integer: ", task_arg)
  }
}
# Keep standalone output names; array tasks get separate summaries and caches.
task_tag <- if (is.na(task_id)) "" else paste0("_task", task_id)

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

    fit <- do.call(quasar, c(list(expr, ref = train_ref, shap = FALSE), NO_ADAPT))

    # Verify that no domain-adaptation loss was active in any ensemble member.
    members <- fit$model$members
    adapt_check <- do.call(rbind, lapply(names(members), function(nm) {
      h <- members[[nm]]$loss_histories
      data.frame(dataset = ds, member = nm,
                 max_mixup_loss = max_abs(h$mixup_consistency),
                 max_ot_loss = max_abs(h$ot_alignment))
    }))
    print(adapt_check, row.names = FALSE)
    write_output(write.table, adapt_check,
                 file.path(log_dir, paste0("adaptation_check_", ds, ".tsv")),
                 sep = "\t", quote = FALSE, row.names = FALSE)
    if (any(adapt_check$max_mixup_loss > 0) || any(adapt_check$max_ot_loss > 0)) {
      stop(ds, ": a domain-adaptation loss was active although it was switched off")
    }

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

    # QUASAR reports uncertainty as four separate variance components rather
    # than one, so each is written to its own file.
    variance_fields <- c("model_variance", "classical_variance",
                         "epistemic_variance", "dirichlet_variance")

    var_list <- list()

    for (vf in variance_fields) {
      if (is.null(parts[[vf]])) next
      var_list[[vf]] <- orient(parts[[vf]], samples, celltypes)
      log_msg("  variance <- $%s", vf)
    }

    if (!length(var_list)) log_msg("  no variance component found")

    # The interval bounds are flat matrices in the result, not a nested
    # structure: $ci carries the nominal level, while $ci_lower and $ci_upper
    # carry the bounds themselves.
    take_interval <- function(lo_name, hi_name, label) {
      lo <- parts[[lo_name]]
      hi <- parts[[hi_name]]

      if (is.null(lo) || is.null(hi)) {
        log_msg("  %s: not present", label)
        return(NULL)
      }

      log_msg("  %s <- $%s / $%s", label, lo_name, hi_name)

      list(lower = orient(lo, samples, celltypes),
           upper = orient(hi, samples, celltypes))
    }

    ci <- take_interval("ci_lower", "ci_upper", "confidence intervals")
    pi <- take_interval("pi_lower", "pi_upper", "prediction intervals")

    ci_level <- if (!is.null(parts$ci)) parts$ci else NA_real_

    if (length(ci_level) && !all(is.na(ci_level))) {
      log_msg("  nominal interval level: %s",
              paste(format(ci_level), collapse = ", "))
    }

    write_output(saveRDS, fit, file.path(rds_dir, paste0(ds, "_quasar.rds")))

    write_props(mean_mat, file.path(tsv_mean, paste0(ds, "_quasar_mean.tsv")))

    for (vf in names(var_list)) {
      write_props(var_list[[vf]],
                  file.path(tsv_var, sprintf("%s_quasar_%s.tsv", ds, vf)))
    }

    write_interval <- function(iv, dir_path, tag) {
      if (is.null(iv)) return(invisible(NULL))

      for (side in c("lower", "upper")) {
        d <- file.path(dir_path, side)
        dir.create(d, recursive = TRUE, showWarnings = FALSE)

        write_props(iv[[side]],
                    file.path(d, sprintf("%s_quasar_%s_%s.tsv", ds, tag, side)))
      }
    }

    write_interval(ci, tsv_ci, "ci")
    write_interval(pi, tsv_pi, "pi")

    log_msg("  wrote mean, %d variance component(s)%s%s",
            length(var_list),
            if (!is.null(ci)) ", CI" else "",
            if (!is.null(pi)) ", PI" else "")

    list(
      dataset    = ds,
      samples    = samples,
      cell_types = celltypes,
      mean       = mean_mat,
      variance   = var_list,
      ci         = ci,
      pi         = pi,
      ci_level   = ci_level,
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


tag <- if (!is.na(task_id)) sprintf("_task%d", task_id) else ""

write_output(saveRDS, all_results,
        file.path(out_base, sprintf("all_quasar_predictions%s.rds", tag)))

if (length(run_status)) {
  run_status <- do.call(rbind, run_status)
  write_output(write.table, run_status,
              file.path(log_dir, sprintf("run_status%s.tsv", tag)),
              sep = "\t", quote = FALSE, row.names = FALSE)
  cat("\n"); print(run_status, row.names = FALSE)
}

cat("\nDone.\n")
cat("  rds:  ", rds_dir, "\n", sep = "")
cat("  tsv:  ", tsv_base, "\n", sep = "")
cat("  logs: ", log_dir, "\n", sep = "")
