#!/usr/bin/env Rscript
## =====================================================================
## QUASAR CI/PI benchmark: fit one independent training-data repetition.
## Default: exact-label suite created by create_simulated_data_linear.R.
## Task IDs index exact_tasks.csv across all functions. Legacy noisy-label
## data remain available with explicit CI_DESIGN=lin/comp and CI_KAPPA.
##
## Exact data: independent training compositions and paired expression x = S p;
## fixed test expression with known f(x) = p, no added label noise.
## Usage: Rscript run_quasar_ci.R <global_task_id>
##        CI_SCENARIO=exact_f1 Rscript run_quasar_ci.R  (all local repetitions)
##
## Output: <CI_OUT_DIR>/rds/rep_XXX.rds with point estimates, epistemic,
##         classical, model and Dirichlet (aleatoric) variance, CI and PI
##         bounds. Same layout as benchmark_ci/run_quasar.R, plus the PI fields.
## =====================================================================
options(stringsAsFactors = FALSE)
suppressPackageStartupMessages(library(Matrix))

PROJ      <- Sys.getenv("CI_PROJ", "/mnt/ceph-hdd/cold/nhr_ni_starter_26854/bulk_deconvolution")
CI_DIR    <- Sys.getenv("CI_DIR", file.path(PROJ, "data/data_derived/benchmark_ci"))
## Explicit CI_KAPPA and CI_DESIGN=comp/lin select existing legacy data.
KAPPA     <- Sys.getenv("CI_KAPPA", "")
DESIGN    <- Sys.getenv("CI_DESIGN", if (nzchar(KAPPA)) "comp" else "exact")
## Subsets use the same nested row IDs, but compositions differ across refits.
N_TRAIN   <- as.integer(Sys.getenv("CI_N_TRAIN", "0"))
stopifnot(!is.na(N_TRAIN), N_TRAIN >= 0L)
N_TAG     <- if (N_TRAIN > 0L) paste0("_n", N_TRAIN) else ""
## Optional precision penalty weight of QUASAR (quasar()'s default 0.1 when unset). A set value is
## passed to quasar() and tags the default output/result directories with _pw<value>, so runs with
## different weights never mix; unset keeps the previous settings and directories unchanged.
PRECISION_WEIGHT <- Sys.getenv("PRECISION_WEIGHT", "")
PW_TAG <- if (nzchar(PRECISION_WEIGHT)) paste0("_pw", PRECISION_WEIGHT) else ""
if (nzchar(PRECISION_WEIGHT)) {
  pw <- suppressWarnings(as.numeric(PRECISION_WEIGHT))
  if (!is.finite(pw) || pw < 0) stop("PRECISION_WEIGHT must be a nonnegative number, got: ", PRECISION_WEIGHT)
}
args <- commandArgs(TRUE)
task <- if (length(args)) args[[1]] else Sys.getenv("SLURM_ARRAY_TASK_ID", "")
if (DESIGN == "exact") {
  if (nzchar(KAPPA)) stop("Exact-label experiment does not use CI_KAPPA")
  suite <- readRDS(file.path(CI_DIR, "exact_suite.rds"))
  if (!identical(suite$version, 2L)) stop("Old simulation design: generate the three-function experiment in a new CI_DIR")
  scenario <- Sys.getenv("CI_SCENARIO", "")
  if (!nzchar(scenario)) {
    if (!nzchar(task)) stop("Supply a global task ID from exact_tasks.csv, or set CI_SCENARIO to fit all its repetitions")
    job <- suite$jobs[suite$jobs$task_id == as.integer(task), , drop = FALSE]
    if (nrow(job) != 1L || anyNA(job)) stop("Invalid suite task ID: ", task)
    scenario <- job$scenario
    task <- as.character(job$repetition_task_id)
  }
  if (!scenario %in% suite$scenarios) stop("Unknown CI_SCENARIO: ", scenario)
  suffix <- scenario
} else {
  suffix <- if (nzchar(KAPPA)) paste0(DESIGN, "_k", KAPPA) else "30rep"
}
DATA_DIR <- Sys.getenv("CI_DATA_DIR", file.path(CI_DIR, paste0("simulated_data_", suffix)))
OUT_DIR <- Sys.getenv("CI_OUT_DIR", file.path(CI_DIR, "output", paste0("quasar_", suffix, N_TAG, PW_TAG)))
CODE_DIR  <- Sys.getenv("QUASAR_CODE_DIR", file.path(PROJ, "code/quasar_method/quasar_workflow/R"))
OVERWRITE <- identical(toupper(Sys.getenv("OVERWRITE", "FALSE")), "TRUE")

## QUASAR defaults: everything not listed here is quasar()'s own default
## (ci = 0.95, n_sim, normalization, gene filtering, MixUp + gated OT alignment, ...).
## n_ensemble / n_steps equal the defaults; the N_STEPS / N_ENSEMBLE env vars exist
## only for quick smoke tests. Results with different settings are kept apart by
## the settings check below.
quasar_args <- list(
  n_ensemble = as.integer(Sys.getenv("N_ENSEMBLE", "5")),
  n_steps    = as.integer(Sys.getenv("N_STEPS", "5000")),
  verbose    = 1
)
stopifnot(quasar_args$n_ensemble >= 2L)
if (nzchar(PRECISION_WEIGHT)) quasar_args$precision_weight <- as.numeric(PRECISION_WEIGHT)

keep_fields <- c("cell_proportions", "epistemic_variance", "classical_variance",
                 "model_variance", "dirichlet_variance",
                 "ci_lower", "ci_upper", "pi_lower", "pi_upper")

## ---------------------------------------------------------------------
## Helpers
## ---------------------------------------------------------------------
md5 <- function(path) unname(tools::md5sum(path))

align <- function(x, rows, cols, label) {
  m <- as.matrix(x)
  if (!is.null(rownames(m)) && setequal(rownames(m), cols) && setequal(colnames(m), rows)) m <- t(m)
  if (!setequal(rownames(m), rows) || !setequal(colnames(m), cols)) {
    stop(label, ": sample or cell-type names do not match the manifest")
  }
  m <- m[rows, cols, drop = FALSE]
  if (any(!is.finite(m))) stop(label, " contains non-finite values")
  m
}

## ---------------------------------------------------------------------
## Inputs and integrity checks
## ---------------------------------------------------------------------
manifest_path <- file.path(DATA_DIR, "manifest.rds")
if (!file.exists(manifest_path)) stop("Manifest not found: ", manifest_path)
manifest     <- readRDS(manifest_path)
exact <- identical(manifest$design, "exact_linear")
if ((DESIGN == "exact") != exact) stop("Selected design does not match data manifest")
if (exact && !identical(manifest$scenario, scenario)) stop("Selected scenario does not match data manifest")
manifest_md5 <- md5(manifest_path)

for (f in names(manifest$shared_md5)) {
  p <- file.path(DATA_DIR, f)
  if (!file.exists(p) || !identical(md5(p), manifest$shared_md5[[f]])) stop("Missing or changed file: ", p)
}

src_files <- sort(list.files(CODE_DIR, pattern = "\\.[Rr]$", full.names = TRUE))
if (!length(src_files)) stop("No QUASAR R files in ", CODE_DIR)
invisible(lapply(src_files, function(f) suppressPackageStartupMessages(sys.source(f, envir = globalenv()))))
if (!is.null(quasar_args$precision_weight) && !"precision_weight" %in% names(formals(quasar)))
  stop("PRECISION_WEIGHT is set, but the QUASAR code in ", CODE_DIR, " has no precision_weight argument; upload the updated QUASAR files")
if (!exists("quasar", mode = "function")) stop("QUASAR code does not define quasar()")
source_md5 <- setNames(md5(src_files), basename(src_files))

rows <- seq_len(nrow(manifest$repetitions))
if (nzchar(task)) {
  task_id <- suppressWarnings(as.integer(task))
  if (is.na(task_id) || !task_id %in% manifest$repetitions$task_id) stop("Invalid zero-based task id: ", task)
  rows <- which(manifest$repetitions$task_id == task_id)
}

if (!exact) train_expression <- readRDS(file.path(DATA_DIR, "training_expression.rds"))
train_samples <- manifest$training_samples
if (N_TRAIN > 0L) {
  if (N_TRAIN > length(train_samples)) stop("CI_N_TRAIN = ", N_TRAIN, " exceeds the ", length(train_samples), " training mixtures")
  set.seed((if (!is.null(manifest$config$seed)) manifest$config$seed else 1L) + 424242L)
  order_all <- sample.int(length(train_samples))
  train_samples <- train_samples[sort(order_all[seq_len(N_TRAIN)])]
  if (!exact) {
    if (!all(train_samples %in% colnames(train_expression))) stop("Training expression lacks manifest samples")
    train_expression <- train_expression[, train_samples, drop = FALSE]
  }
}
test_expression  <- readRDS(file.path(DATA_DIR, "test_expression.rds"))
if (exact) signatures <- readRDS(file.path(DATA_DIR, "signatures.rds"))

if (requireNamespace("torch", quietly = TRUE)) {
  torch::torch_set_num_threads(max(1L, as.integer(Sys.getenv("SLURM_CPUS_PER_TASK", "1"))))
}

dir.create(file.path(OUT_DIR, "rds"), recursive = TRUE, showWarnings = FALSE)

cat("Data:   ", DATA_DIR, "\nOutput: ", OUT_DIR, "\nQUASAR: ", CODE_DIR,
    "\nTraining mixtures: ", length(train_samples), if (N_TRAIN > 0L) " (subset)" else " (all)",
    "\nTasks:  ", paste(manifest$repetitions$task_id[rows], collapse = ","), "\n")

## ---------------------------------------------------------------------
## Fit
## ---------------------------------------------------------------------
for (i in rows) {
  row  <- manifest$repetitions[i, ]
  name <- sprintf("rep_%03d", row$repetition)
  out_path <- file.path(OUT_DIR, "rds", paste0(name, ".rds"))

  if (file.exists(out_path) && !OVERWRITE) {
    old <- readRDS(out_path)
    why <- character()
    if (!identical(old$quasar_args, quasar_args)) {
      why <- c(why, sprintf("settings: old %s, now %s",
                            deparse1(old$quasar_args), deparse1(quasar_args)))
    }
    if (!identical(old$source_md5, source_md5)) {
      f_all   <- union(names(old$source_md5), names(source_md5))
      changed <- f_all[vapply(f_all, function(f)
        !identical(old$source_md5[f], source_md5[f]), logical(1))]
      added   <- setdiff(names(source_md5), names(old$source_md5))
      removed <- setdiff(names(old$source_md5), names(source_md5))
      changed <- setdiff(changed, c(added, removed))
      why <- c(why, paste0("QUASAR code in ", CODE_DIR, ":",
        if (length(changed)) paste0(" changed [", paste(changed, collapse = ", "), "]"),
        if (length(added))   paste0(" added [",   paste(added,   collapse = ", "), "]"),
        if (length(removed)) paste0(" removed [", paste(removed, collapse = ", "), "]")))
    }
    if (!identical(old$manifest_md5, manifest_md5)) {
      why <- c(why, paste0("data manifest ", manifest_path, " changed"))
    }
    old_n <- if (is.null(old$n_train)) length(manifest$training_samples) else old$n_train
    if (!identical(as.integer(old_n), length(train_samples))) {
      why <- c(why, sprintf("training size: old %d, now %d", old_n, length(train_samples)))
    }
    if (length(why)) {
      stop(name, " (", out_path, ") exists but differs from this run:\n  - ",
           paste(why, collapse = "\n  - "),
           "\nUse a new CI_OUT_DIR, or OVERWRITE=TRUE to refit.", call. = FALSE)
    }
    cat("Skipping existing ", name, "\n")
    next
  }

  rep_path <- file.path(DATA_DIR, row$file)
  if (!file.exists(rep_path) || !identical(md5(rep_path), row$md5)) stop("Missing or changed labels: ", rep_path)
  sim <- readRDS(rep_path)
  if (!identical(sim$repetition, row$repetition)) stop("Repetition metadata mismatch in ", rep_path)

  labels <- align(sim$ground_truth_proportions, manifest$training_samples, manifest$cell_types, "Training labels")
  labels <- labels[train_samples, , drop = FALSE]
  if (any(labels < 0) || any(abs(rowSums(labels) - 1) > 1e-6)) stop("Invalid simulated proportions")
  ## Compositions build the expression; with label noise QUASAR is trained on the noisy labels instead
  compositions <- labels
  if (exact && !is.null(sim$training_labels)) {
    labels <- align(sim$training_labels, manifest$training_samples, manifest$cell_types, "Noisy training labels")
    labels <- labels[train_samples, , drop = FALSE]
    if (any(labels < 0) || any(abs(rowSums(labels) - 1) > 1e-6)) stop("Invalid noisy training labels")
  }

  if (exact) {
    train_expression <- signatures %*% t(compositions) * manifest$config$cells
    if (!identical(colnames(train_expression), train_samples) ||
        !identical(rownames(train_expression), manifest$genes)) stop("Training expression names differ from manifest")
    if (any(!is.finite(train_expression)) || any(train_expression < 0)) stop("Invalid training expression")
  }
  ref <- list(bulk_expression_profiles = train_expression, ground_truth_proportions = labels)

  cat("Fitting ", name, " (seed ", row$fit_seed, ") at ", format(Sys.time()), "\n", sep = "")
  started <- Sys.time()
  fit <- do.call(quasar, c(list(bulk_e = test_expression, ref = ref, seed_num = row$fit_seed), quasar_args))

  missing <- setdiff(c(keep_fields, "pred_per_member"), names(fit))
  if (length(missing)) stop("QUASAR result lacks: ", paste(missing, collapse = ", "))

  result <- lapply(fit[keep_fields], align, rows = manifest$test_samples, cols = manifest$cell_types, label = "QUASAR output")
  result <- c(result, list(
    repetition      = row$repetition,
    task_id         = row$task_id,
    fit_seed        = row$fit_seed,
    simulation_seed = row$simulation_seed,
    n_members       = length(fit$pred_per_member),
    n_train         = length(train_samples),
    kappa           = if (exact) NA_real_ else manifest$kappa,
    design          = manifest$design,
    scenario        = manifest$scenario,
    function_id     = manifest$function_id,
    function_seed   = manifest$function_seed,
    ci_level        = if (!is.null(fit$ci)) fit$ci else eval(formals(quasar)$ci),
    manifest_md5    = manifest_md5,
    source_md5      = source_md5,
    quasar_args     = quasar_args,
    runtime_seconds = as.numeric(difftime(Sys.time(), started, units = "secs")),
    session         = capture.output(sessionInfo())
  ))

  tmp <- paste0(out_path, ".tmp")
  saveRDS(result, tmp)
  file.rename(tmp, out_path)
  cat("Saved ", out_path, " (", round(result$runtime_seconds), " s)\n", sep = "")

  rm(fit, result, ref, labels, sim)
  invisible(gc())
}
