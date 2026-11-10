#!/usr/bin/env Rscript

rm(list = ls())

options(stringsAsFactors = FALSE)

suppressPackageStartupMessages({
  library(Seurat)
  library(SeuratObject)
  library(Matrix)
})

PROJ <- "/mnt/ceph-hdd/cold/nhr_ni_starter_26854/bulk_deconvolution"

quasar_files <- list.files(file.path(PROJ, "code/quasar_method/quasar_workflow/R"), full.names = TRUE)
invisible(lapply(quasar_files, source))

if (!exists("quasar", mode = "function")) {
  stop("The sourced QUASAR workflow does not define a `quasar()` function.")
}

set.seed(0)

NO_ADAPT <- list(mixup_lambdas = c(0, 0, 0), ot_weight = 0, gate_threshold = NULL)

bulk_dir <- file.path(PROJ, "data/data_derived/real_bulk/bulk")
sc_ref <- file.path(PROJ, "data/data_derived/real_bulk/bulk/train/train_real.rds")

out_base <- file.path(PROJ, "output/quasar_real_no_adapt")
rds_dir <- file.path(out_base, "quasar_predictions")
log_dir <- file.path(out_base, "logs")
tsv_base <- file.path(out_base, "predictions")
tsv_mean <- file.path(tsv_base, "mean")
tsv_var <- file.path(tsv_base, "variance")
tsv_ci <- file.path(tsv_base, "confidence_intervals")
tsv_pi <- file.path(tsv_base, "prediction_intervals")

for (d in c(out_base, rds_dir, log_dir, tsv_base, tsv_mean, tsv_var, tsv_ci, tsv_pi)) {
  dir.create(d, recursive = TRUE, showWarnings = FALSE)
}

OVERWRITE <- identical(toupper(trimws(Sys.getenv("OVERWRITE", "FALSE"))), "TRUE")

write_output <- function(writer, object, file, ...) {
  if (is.character(file) && length(file) == 1L && file.exists(file) && !OVERWRITE) return(invisible(NULL))
  writer(object, file, ...)
}

log_msg <- function(fmt, ...) {
  message("[", format(Sys.time(), "%H:%M:%S"), "] ", sprintf(fmt, ...))
}

write_props <- function(mat, file) {
  mat <- as.matrix(mat)
  df <- data.frame(sample = rownames(mat), mat, check.names = FALSE, stringsAsFactors = FALSE)
  write_output(write.table, df, file = file, sep = "\t", quote = FALSE, row.names = FALSE, col.names = TRUE)
  invisible(dim(mat))
}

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
  stop(label, " not found in the QUASAR result. Tried: ", paste(candidates, collapse = ", "),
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
  list(lower = orient(lo, samples, celltypes), upper = orient(hi, samples, celltypes))
}

write_interval <- function(iv, dir_path, ds, tag) {
  if (is.null(iv)) return(invisible(NULL))
  for (side in c("lower", "upper")) {
    d <- file.path(dir_path, side)
    dir.create(d, recursive = TRUE, showWarnings = FALSE)
    write_props(iv[[side]], file.path(d, sprintf("%s_quasar_%s_%s.tsv", ds, tag, side)))
  }
}

expected_tsv <- function(ds) {
  c(mean = file.path(tsv_mean, paste0(ds, "_quasar_mean.tsv")),
    model_variance = file.path(tsv_var, paste0(ds, "_quasar_model_variance.tsv")),
    ci_lower = file.path(tsv_ci, "lower", paste0(ds, "_quasar_ci_lower.tsv")),
    pi_lower = file.path(tsv_pi, "lower", paste0(ds, "_quasar_pi_lower.tsv")))
}

tsv_status <- function(ds) {
  f <- expected_tsv(ds)
  sz <- file.size(f)
  setNames(file.exists(f) & !is.na(sz) & sz > 0, names(f))
}

stopifnot(file.exists(sc_ref), dir.exists(bulk_dir))

log_msg("Reading reference: %s", sc_ref)
sc_d <- readRDS(sc_ref)

bulk_files <- sort(list.files(bulk_dir, pattern = "\\.rds$", full.names = TRUE, ignore.case = TRUE))
if (length(bulk_files) != 8L) {
  stop("Expected 8 real-bulk RDS files in ", bulk_dir, "; found ", length(bulk_files))
}
dataset_names <- tools::file_path_sans_ext(basename(bulk_files))

log_msg("Bulk datasets found (%d):", length(dataset_names))
for (k in seq_along(dataset_names)) log_msg("  [%d] %s", k - 1L, dataset_names[k])

args <- commandArgs(trailingOnly = TRUE)
task_id <- if (length(args) >= 1L) {
  suppressWarnings(as.integer(args[1]))
} else {
  env <- Sys.getenv("SLURM_ARRAY_TASK_ID", unset = NA_character_)
  if (is.na(env) || !nzchar(env)) NA_integer_ else suppressWarnings(as.integer(env))
}

if (!is.na(task_id)) {
  if (task_id < 0L || task_id >= length(bulk_files)) {
    stop("Array index ", task_id, " is out of range: ", length(bulk_files), " dataset(s) available (0-",
         length(bulk_files) - 1L, ").")
  }
  bulk_files <- bulk_files[task_id + 1L]
  dataset_names <- dataset_names[task_id + 1L]
  log_msg("Array task %d: processing %s", task_id, dataset_names)
} else {
  log_msg("No array index given, processing all datasets in sequence")
}

log_msg("Domain adaptation: OFF (mixup_lambdas = 0/0/0, ot_weight = 0, no gate)")
log_msg("Overwrite existing output: %s", OVERWRITE)

run_status <- list()

for (i in seq_along(bulk_files)) {
  bf <- bulk_files[i]
  ds <- dataset_names[i]
  message("\n==================  ", ds, "  ==================")

  if (all(tsv_status(ds)) && !isTRUE(OVERWRITE)) {
    log_msg("  outputs already written, skipping")
    run_status[[length(run_status) + 1L]] <- data.frame(dataset = ds, status = "skipped")
    next
  }

  res <- tryCatch({
    bulk <- readRDS(bf)
    expr <- as.matrix(bulk$bulk_expression_profiles)
    log_msg("  bulk: %d genes x %d samples", nrow(expr), ncol(expr))

    shared <- intersect(rownames(expr), rownames(sc_d$bulk_expression_profiles))
    log_msg("  shared genes with the reference: %d", length(shared))
    if (length(shared) < 50) stop(ds, ": only ", length(shared), " genes shared with the reference")

    log_msg("  running quasar() without domain adaptation")
    fit <- do.call(quasar, c(list(expr, ref = sc_d, shap = FALSE), NO_ADAPT))
    parts <- unwrap(fit)

    losses <- lapply(fit$model$members, function(m) m$loss_histories)
    da_max <- max(vapply(losses, function(h) max(abs(c(h$mixup_consistency, h$ot_alignment))), numeric(1)))
    log_msg("  max MixUp/OT loss over all members: %g", da_max)
    if (da_max > 0) stop("a domain-adaptation loss was active although it should be off")

    samples <- colnames(expr)
    ref_celltypes <- parts$celltypes
    if (is.null(ref_celltypes)) stop("QUASAR result does not contain $celltypes.")

    mean_mat <- orient(pick_field(parts, c("mean", "proportions", "cell_proportions", "p_hat", "estimates",
                                           "prediction", "predictions"), "mean"), samples, ref_celltypes)
    samples <- rownames(mean_mat)
    celltypes <- colnames(mean_mat)
    log_msg("  mean: %d samples x %d cell types", nrow(mean_mat), ncol(mean_mat))

    var_list <- list()
    for (vf in c("model_variance", "classical_variance", "epistemic_variance", "dirichlet_variance")) {
      if (!is.null(parts[[vf]])) var_list[[vf]] <- orient(parts[[vf]], samples, celltypes)
    }

    ci <- take_interval(parts, "ci_lower", "ci_upper", samples, celltypes)
    pi <- take_interval(parts, "pi_lower", "pi_upper", samples, celltypes)

    write_output(saveRDS, fit, file.path(rds_dir, paste0(ds, "_quasar.rds")))
    write_props(mean_mat, file.path(tsv_mean, paste0(ds, "_quasar_mean.tsv")))
    for (vf in names(var_list)) {
      write_props(var_list[[vf]], file.path(tsv_var, sprintf("%s_quasar_%s.tsv", ds, vf)))
    }
    write_interval(ci, tsv_ci, ds, "ci")
    write_interval(pi, tsv_pi, ds, "pi")

    log_msg("  wrote mean, %d variance component(s)%s%s", length(var_list),
            if (!is.null(ci)) ", CI" else "", if (!is.null(pi)) ", PI" else "")
    TRUE
  }, error = function(e) {
    warning(ds, ": QUASAR failed -- ", conditionMessage(e))
    NULL
  })

  st_after <- tsv_status(ds)
  run_status[[length(run_status) + 1L]] <- data.frame(
    dataset = ds, status = if (is.null(res)) "failed" else "complete",
    n_tsv_present = sum(st_after), n_tsv_expected = length(st_after)
  )
  gc(verbose = FALSE)
}

tag <- if (!is.na(task_id)) sprintf("_task%d", task_id) else ""
if (length(run_status)) {
  run_status <- do.call(rbind, lapply(run_status, function(x) {
    x[setdiff(c("dataset", "status", "n_tsv_present", "n_tsv_expected"), names(x))] <- NA
    x
  }))
  write_output(write.table, run_status, file.path(log_dir, sprintf("run_status%s.tsv", tag)),
               sep = "\t", quote = FALSE, row.names = FALSE)
  cat("\n"); print(run_status, row.names = FALSE)
}

cat("\nDone.\n")
cat("  rds:  ", rds_dir, "\n", sep = "")
cat("  tsv:  ", tsv_base, "\n", sep = "")
cat("  logs: ", log_dir, "\n", sep = "")
