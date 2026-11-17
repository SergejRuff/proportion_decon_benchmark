#!/usr/bin/env Rscript
# =============================================================================
# run_quasar_real_ablation.R
#
# Domain-adaptation ablation of QUASAR on the 8 real bulk datasets.
#
#   none        no MixUp, no OT alignment
#   mixup_only  MixUp (default lambdas), alignment = FALSE
#   both        QUASAR defaults: MixUp + gated OT alignment
#
# Read-outs: mixup_only vs none = effect of MixUp; both vs mixup_only = what the
# gated alignment step adds (the alignment only runs where the heterogeneity
# gate opens, i.e. homogeneous cohorts; there it also switches the MixUp share
# from mixup_lambda_off to mixup_lambda_on). Where the gate stays closed, both
# and mixup_only train the same model. "Alignment only" does not exist in
# QUASAR: the gate is decided at the first MixUp step.
#
# All conditions use the same QUASAR code, reference, seed and quasar()
# defaults otherwise (shap = FALSE; the main run in run_quasar_real.R is the
# "both" setting with shap = TRUE, which does not change the predictions).
#
# Usage
#   Rscript run_quasar_real_ablation.R <task>          task 0-23 = condition x dataset
#       (0-7 none, 8-15 mixup_only, 16-23 both; dataset order = sorted file names)
#   QUASAR_CONDITION=mixup_only Rscript run_quasar_real_ablation.R <0-7>
#   no task: all conditions x datasets in sequence (or all datasets of QUASAR_CONDITION)
#
# Output: PROJ/output/quasar_real_ablation/<condition>/{quasar_predictions,predictions,logs}
#   logs/gate_<dataset>.tsv  per-member gate decision and MixUp / OT loss maxima
# =============================================================================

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

# Extra quasar() arguments per condition (everything else = quasar() defaults).
CONDITIONS <- list(
  none       = list(mixup_lambdas = c(0, 0, 0), ot_weight = 0, alignment = FALSE),
  mixup_only = list(alignment = FALSE),
  both       = list()
)

bulk_dir <- file.path(PROJ, "data/data_derived/real_bulk/bulk")
sc_ref <- file.path(PROJ, "data/data_derived/real_bulk/bulk/train/train_real.rds")
out_root <- file.path(PROJ, "output/quasar_real_ablation")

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

# Largest absolute finite value; loss histories hold NA at steps without that loss.
max_abs <- function(x) {
  x <- suppressWarnings(as.numeric(x))
  x <- x[is.finite(x)]
  if (length(x)) max(abs(x)) else 0
}

# ---------------------------------------------------------------------------
# Inputs and task selection
# ---------------------------------------------------------------------------

stopifnot(file.exists(sc_ref), dir.exists(bulk_dir))

bulk_files <- sort(list.files(bulk_dir, pattern = "\\.rds$", full.names = TRUE, ignore.case = TRUE))
if (length(bulk_files) != 8L) {
  stop("Expected 8 real-bulk RDS files in ", bulk_dir, "; found ", length(bulk_files))
}
dataset_names <- tools::file_path_sans_ext(basename(bulk_files))

cond_env <- trimws(Sys.getenv("QUASAR_CONDITION", ""))
if (nzchar(cond_env) && !cond_env %in% names(CONDITIONS)) {
  stop("QUASAR_CONDITION must be one of: ", paste(names(CONDITIONS), collapse = ", "))
}

jobs <- expand.grid(ds = seq_along(bulk_files), condition = names(CONDITIONS), stringsAsFactors = FALSE)
jobs <- jobs[, c("condition", "ds")]
if (nzchar(cond_env)) jobs <- jobs[jobs$condition == cond_env, , drop = FALSE]
rownames(jobs) <- NULL

args <- commandArgs(trailingOnly = TRUE)
task_id <- if (length(args) >= 1L) {
  suppressWarnings(as.integer(args[1]))
} else {
  env <- Sys.getenv("SLURM_ARRAY_TASK_ID", unset = NA_character_)
  if (is.na(env) || !nzchar(env)) NA_integer_ else suppressWarnings(as.integer(env))
}

log_msg("Bulk datasets (%d):", length(dataset_names))
for (k in seq_along(dataset_names)) log_msg("  [%d] %s", k - 1L, dataset_names[k])

if (!is.na(task_id)) {
  if (task_id < 0L || task_id >= nrow(jobs)) {
    stop("Task ", task_id, " is out of range (0-", nrow(jobs) - 1L, ")",
         if (nzchar(cond_env)) paste0(" for QUASAR_CONDITION=", cond_env) else "")
  }
  jobs <- jobs[task_id + 1L, , drop = FALSE]
  log_msg("Task %d: condition %s, dataset %s", task_id, jobs$condition, dataset_names[jobs$ds])
} else {
  log_msg("No task given, running %d condition x dataset combination(s) in sequence", nrow(jobs))
}
log_msg("Overwrite existing output: %s", OVERWRITE)

log_msg("Reading reference: %s", sc_ref)
sc_d <- readRDS(sc_ref)

# ---------------------------------------------------------------------------
# Run
# ---------------------------------------------------------------------------

run_status <- list()

for (j in seq_len(nrow(jobs))) {
  cond <- jobs$condition[j]
  bf   <- bulk_files[jobs$ds[j]]
  ds   <- dataset_names[jobs$ds[j]]
  args_cond <- CONDITIONS[[cond]]

  out_base <- file.path(out_root, cond)
  rds_dir  <- file.path(out_base, "quasar_predictions")
  log_dir  <- file.path(out_base, "logs")
  tsv_base <- file.path(out_base, "predictions")
  tsv_mean <- file.path(tsv_base, "mean")
  tsv_var  <- file.path(tsv_base, "variance")
  tsv_ci   <- file.path(tsv_base, "confidence_intervals")
  tsv_pi   <- file.path(tsv_base, "prediction_intervals")
  for (d in c(out_base, rds_dir, log_dir, tsv_base, tsv_mean, tsv_var, tsv_ci, tsv_pi)) {
    dir.create(d, recursive = TRUE, showWarnings = FALSE)
  }

  expected <- c(mean = file.path(tsv_mean, paste0(ds, "_quasar_mean.tsv")),
                model_variance = file.path(tsv_var, paste0(ds, "_quasar_model_variance.tsv")),
                ci_lower = file.path(tsv_ci, "lower", paste0(ds, "_quasar_ci_lower.tsv")),
                pi_lower = file.path(tsv_pi, "lower", paste0(ds, "_quasar_pi_lower.tsv")),
                gate = file.path(log_dir, paste0("gate_", ds, ".tsv")))
  present <- function() { sz <- file.size(expected); file.exists(expected) & !is.na(sz) & sz > 0 }

  message("\n==================  ", cond, " / ", ds, "  ==================")
  log_msg("  quasar() extra arguments: %s",
          if (length(args_cond)) paste(names(args_cond), vapply(args_cond, function(a) paste(a, collapse = "/"), ""),
                                       sep = " = ", collapse = ", ") else "none (defaults)")

  if (all(present()) && !isTRUE(OVERWRITE)) {
    log_msg("  outputs already written, skipping")
    run_status[[length(run_status) + 1L]] <- data.frame(condition = cond, dataset = ds, status = "skipped",
                                                        n_present = sum(present()), n_expected = length(expected))
    next
  }

  res <- tryCatch({
    bulk <- readRDS(bf)
    expr <- as.matrix(bulk$bulk_expression_profiles)
    log_msg("  bulk: %d genes x %d samples", nrow(expr), ncol(expr))

    shared <- intersect(rownames(expr), rownames(sc_d$bulk_expression_profiles))
    log_msg("  shared genes with the reference: %d", length(shared))
    if (length(shared) < 50) stop(ds, ": only ", length(shared), " genes shared with the reference")

    fit <- do.call(quasar, c(list(expr, ref = sc_d, shap = FALSE), args_cond))
    parts <- unwrap(fit)

    # Per-member gate decision and loss check
    members <- fit$model$members
    gate <- do.call(rbind, lapply(names(members), function(nm) {
      m <- members[[nm]]; h <- m$loss_histories
      data.frame(condition = cond, dataset = ds, member = nm,
                 anchor_mode = if (is.null(m$anchor_mode)) NA_character_ else as.character(m$anchor_mode),
                 cohort_shift_similarity = if (is.null(m$anchor_similarity)) NA_real_ else as.numeric(m$anchor_similarity),
                 gate_open = if (is.null(m$gate_open)) NA else as.logical(m$gate_open),
                 max_mixup_loss = max_abs(h$mixup_consistency),
                 max_ot_loss = max_abs(h$ot_alignment))
    }))
    print(gate, row.names = FALSE)

    mix_max <- max(gate$max_mixup_loss); ot_max <- max(gate$max_ot_loss)
    if (cond == "none" && (mix_max > 0 || ot_max > 0))
      stop("none: a domain-adaptation loss was active (MixUp ", mix_max, ", OT ", ot_max, ")")
    if (cond == "mixup_only" && ot_max > 0) stop("mixup_only: OT alignment loss was active (", ot_max, ")")
    if (cond %in% c("mixup_only", "both") && mix_max == 0) stop(cond, ": MixUp loss never active")
    if (cond == "both" && any(gate$gate_open %in% TRUE) && ot_max == 0)
      stop("both: gate open but OT alignment loss never active")
    log_msg("  max MixUp loss %g | max OT loss %g | gate open in %d/%d member(s)",
            mix_max, ot_max, sum(gate$gate_open %in% TRUE), nrow(gate))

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
    for (iv in list(list(x = ci, dir = tsv_ci, tag = "ci"), list(x = pi, dir = tsv_pi, tag = "pi"))) {
      if (is.null(iv$x)) next
      for (side in c("lower", "upper")) {
        dir.create(file.path(iv$dir, side), recursive = TRUE, showWarnings = FALSE)
        write_props(iv$x[[side]], file.path(iv$dir, side, sprintf("%s_quasar_%s_%s.tsv", ds, iv$tag, side)))
      }
    }
    write_output(write.table, gate, expected[["gate"]], sep = "\t", quote = FALSE, row.names = FALSE)

    log_msg("  wrote mean, %d variance component(s)%s%s, gate table", length(var_list),
            if (!is.null(ci)) ", CI" else "", if (!is.null(pi)) ", PI" else "")
    TRUE
  }, error = function(e) {
    warning(cond, " / ", ds, ": QUASAR failed -- ", conditionMessage(e))
    NULL
  })

  run_status[[length(run_status) + 1L]] <- data.frame(
    condition = cond, dataset = ds, status = if (is.null(res)) "failed" else "complete",
    n_present = sum(present()), n_expected = length(expected))
  if (exists("fit")) rm(fit)
  gc(verbose = FALSE)
}

run_status <- do.call(rbind, run_status)
tag <- if (!is.na(task_id)) sprintf("_task%d", task_id) else ""
dir.create(file.path(out_root, "logs"), recursive = TRUE, showWarnings = FALSE)
write_output(write.table, run_status, file.path(out_root, "logs", sprintf("run_status%s%s.tsv",
             if (nzchar(cond_env)) paste0("_", cond_env) else "", tag)),
             sep = "\t", quote = FALSE, row.names = FALSE)
cat("\n"); print(run_status, row.names = FALSE)
cat("\nDone. Output: ", out_root, "\n", sep = "")
if (any(run_status$status == "failed")) quit(status = 1)
