#!/usr/bin/env Rscript

rm(list = ls())

options(stringsAsFactors = FALSE)

suppressPackageStartupMessages({
  library(Matrix)
})

QUASAR_ROOT <- "/mnt/ceph-hdd/cold/nhr_ni_starter_26854/bulk_deconvolution/code/quasar_method/quasar_workflow"

quasar_files <- list.files(file.path(QUASAR_ROOT, "R"), full.names = TRUE)
invisible(lapply(quasar_files, source))

source(file.path(QUASAR_ROOT, "data-raw/try_new_methods/1908_contr_dualmix.R"))

if (!exists("quasar", mode = "function")) {
  stop("The sourced QUASAR workflow does not define a `quasar()` function.")
}

source("bench_helpers.R")

set.seed(0)

METHOD    <- "quasar"
OVERWRITE <- FALSE

task <- read_task()
ds   <- task$dataset

rds_dir  <- method_dir(task, METHOD, "quasar_predictions")
met_dir  <- method_dir(task, METHOD, "metrics")
tsv_mean <- method_dir(task, METHOD, "predictions", "mean")
tsv_var  <- method_dir(task, METHOD, "predictions", "variance")
tsv_ci   <- method_dir(task, METHOD, "predictions", "confidence_intervals")
tsv_pi   <- method_dir(task, METHOD, "predictions", "prediction_intervals")

mean_file <- file.path(tsv_mean, paste0(ds, "_quasar_mean.tsv"))

if (already_done(mean_file, OVERWRITE)) quit(save = "no", status = 0)

unwrap <- function(x) {
  if (isS4(x)) {
    sn <- methods::slotNames(x)
    return(setNames(lapply(sn, function(s) methods::slot(x, s)), sn))
  }
  as.list(x)
}

pick_field <- function(res, candidates, label) {
  for (nm in candidates) {
    if (!is.null(res[[nm]])) {
      log_msg("  %s <- $%s", label, nm)
      return(res[[nm]])
    }
  }
  stop(label, " not found in the QUASAR result. Tried: ",
       paste(candidates, collapse = ", "),
       "\n  available: ", paste(names(res), collapse = ", "))
}

orient <- function(m, samples, celltypes) {
  if (is.null(m)) return(NULL)

  m <- as.matrix(m)

  if (nrow(m) != length(samples) && ncol(m) == length(samples)) m <- t(m)

  if (nrow(m) == length(samples)) rownames(m) <- samples
  if (ncol(m) == length(celltypes)) colnames(m) <- celltypes

  m
}

take_interval <- function(parts, lo_name, hi_name, samples, celltypes) {
  lo <- parts[[lo_name]]
  hi <- parts[[hi_name]]

  if (is.null(lo) || is.null(hi)) {
    log_msg("  %s / %s: not present", lo_name, hi_name)
    return(NULL)
  }

  list(lower = orient(lo, samples, celltypes),
       upper = orient(hi, samples, celltypes))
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

res <- tryCatch({

  train <- readRDS(task$train_rds)

  if (!is.list(train) || is.null(train$bulk_expression_profiles) ||
      is.null(train$ground_truth_proportions)) {
    stop("The training RDS must contain $bulk_expression_profiles and ",
         "$ground_truth_proportions.")
  }

  train_prop <- as.matrix(train$ground_truth_proportions)
  if (nrow(train_prop) != ncol(train$bulk_expression_profiles)) {
    train_prop <- t(train_prop)
  }
  ref_celltypes <- colnames(train_prop)

  log_msg("training bulk: %d genes x %d samples",
          nrow(train$bulk_expression_profiles),
          ncol(train$bulk_expression_profiles))
  log_msg("cell types (%d): %s", length(ref_celltypes),
          paste(ref_celltypes, collapse = ", "))

  bulk <- load_bulk(task$test_rds)
  expr <- bulk$expr

  log_msg("test bulk: %d genes x %d samples", nrow(expr), ncol(expr))

  shared <- intersect(rownames(expr), rownames(train$bulk_expression_profiles))
  log_msg("shared genes with the training bulk: %d", length(shared))

  if (length(shared) < 50) {
    stop("only ", length(shared), " genes shared with the training bulk")
  }

  log_msg("running quasar()")

  fit   <- quasar(expr, ref = train)
  parts <- unwrap(fit)

  log_msg("result fields: %s", paste(names(parts), collapse = ", "))

  samples <- colnames(expr)

  mean_mat <- orient(
    pick_field(parts, c("mean", "proportions", "cell_proportions", "p_hat",
                        "estimates", "prediction", "predictions"), "mean"),
    samples, ref_celltypes
  )

  samples   <- rownames(mean_mat)
  celltypes <- colnames(mean_mat)

  var_list <- list()
  for (vf in c("model_variance", "classical_variance",
               "epistemic_variance", "dirichlet_variance")) {
    if (!is.null(parts[[vf]])) var_list[[vf]] <- orient(parts[[vf]], samples, celltypes)
  }

  conf_iv <- take_interval(parts, "ci_lower", "ci_upper", samples, celltypes)
  pred_iv <- take_interval(parts, "pi_lower", "pi_upper", samples, celltypes)

  saveRDS(fit, file.path(rds_dir, paste0(ds, "_quasar.rds")))

  write_props(mean_mat, mean_file)

  for (vf in names(var_list)) {
    write_props(var_list[[vf]],
                file.path(tsv_var, sprintf("%s_quasar_%s.tsv", ds, vf)))
  }

  write_interval(conf_iv, tsv_ci, "ci")
  write_interval(pred_iv, tsv_pi, "pi")

  mets <- save_metrics(mean_mat, bulk$gt,
                       file.path(met_dir, paste0(ds, "_metrics.rds")))

  list(dim = dim(mean_mat), mets = mets, n_var = length(var_list))

}, error = function(e) {
  write_status(task, METHOD, "failed", error = conditionMessage(e))
  stop(ds, ": QUASAR failed -- ", conditionMessage(e), call. = FALSE)
})

write_status(task, METHOD, "complete", mets = res$mets,
             n_samples = res$dim[1], n_celltypes = res$dim[2],
             n_variance_components = res$n_var)
