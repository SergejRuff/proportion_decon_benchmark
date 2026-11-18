#!/usr/bin/env Rscript
## =====================================================================
## QUASAR CI/PI benchmark: fit QUASAR on one simulated repetition.
##
## Data (from benchmark_ci/create_simulated_data.R):
##   training expression (fixed) + repetition-specific noisy labels
##   Dir(kappa * f0(x)), test expression (fixed), f0 = frozen teacher mean.
##
## Usage:  Rscript run_quasar_ci.R <task_id>     (zero-based, = Slurm array id)
##         Rscript run_quasar_ci.R               (all repetitions in sequence)
##
## Output: <CI_OUT_DIR>/rds/rep_XXX.rds with point estimates, epistemic,
##         classical, model and Dirichlet (aleatoric) variance, CI and PI
##         bounds. Same layout as benchmark_ci/run_quasar.R, plus the PI fields.
## =====================================================================
options(stringsAsFactors = FALSE)
suppressPackageStartupMessages(library(Matrix))

PROJ      <- Sys.getenv("CI_PROJ", "/mnt/ceph-hdd/cold/nhr_ni_starter_26854/bulk_deconvolution")
CI_DIR    <- Sys.getenv("CI_DIR", file.path(PROJ, "data/data_derived/benchmark_ci"))
## CI_KAPPA selects a composition-target data set (create_simulated_data_composition.R);
## without it the original teacher data set is used.
KAPPA     <- Sys.getenv("CI_KAPPA", "")
DATA_DIR  <- Sys.getenv("CI_DATA_DIR", file.path(CI_DIR,
  if (nzchar(KAPPA)) paste0("simulated_data_comp_k", KAPPA) else "simulated_data_30rep"))
OUT_DIR   <- Sys.getenv("CI_OUT_DIR", file.path(CI_DIR,
  if (nzchar(KAPPA)) paste0("output/quasar_comp_k", KAPPA) else "output/quasar_30rep"))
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
manifest_md5 <- md5(manifest_path)

for (f in names(manifest$shared_md5)) {
  p <- file.path(DATA_DIR, f)
  if (!file.exists(p) || !identical(md5(p), manifest$shared_md5[[f]])) stop("Missing or changed file: ", p)
}

src_files <- sort(list.files(CODE_DIR, pattern = "\\.[Rr]$", full.names = TRUE))
if (!length(src_files)) stop("No QUASAR R files in ", CODE_DIR)
invisible(lapply(src_files, function(f) suppressPackageStartupMessages(sys.source(f, envir = globalenv()))))
if (!exists("quasar", mode = "function")) stop("QUASAR code does not define quasar()")
source_md5 <- setNames(md5(src_files), basename(src_files))

args <- commandArgs(TRUE)
task <- if (length(args)) args[[1]] else Sys.getenv("SLURM_ARRAY_TASK_ID", "")
rows <- seq_len(nrow(manifest$repetitions))
if (nzchar(task)) {
  task_id <- suppressWarnings(as.integer(task))
  if (is.na(task_id) || !task_id %in% manifest$repetitions$task_id) stop("Invalid zero-based task id: ", task)
  rows <- which(manifest$repetitions$task_id == task_id)
}

train_expression <- readRDS(file.path(DATA_DIR, "training_expression.rds"))
test_expression  <- readRDS(file.path(DATA_DIR, "test_expression.rds"))

if (requireNamespace("torch", quietly = TRUE)) {
  torch::torch_set_num_threads(max(1L, as.integer(Sys.getenv("SLURM_CPUS_PER_TASK", "1"))))
}

dir.create(file.path(OUT_DIR, "rds"), recursive = TRUE, showWarnings = FALSE)

cat("Data:   ", DATA_DIR, "\nOutput: ", OUT_DIR, "\nQUASAR: ", CODE_DIR,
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
    if (!identical(old$quasar_args, quasar_args) || !identical(old$source_md5, source_md5) ||
        !identical(old$manifest_md5, manifest_md5)) {
      stop(name, " exists with different settings, QUASAR code or data; use a new CI_OUT_DIR or OVERWRITE=TRUE")
    }
    cat("Skipping existing ", name, "\n")
    next
  }

  rep_path <- file.path(DATA_DIR, row$file)
  if (!file.exists(rep_path) || !identical(md5(rep_path), row$md5)) stop("Missing or changed labels: ", rep_path)
  sim <- readRDS(rep_path)
  if (!identical(sim$repetition, row$repetition)) stop("Repetition metadata mismatch in ", rep_path)

  labels <- align(sim$ground_truth_proportions, manifest$training_samples, manifest$cell_types, "Training labels")
  if (any(labels < 0) || any(abs(rowSums(labels) - 1) > 1e-6)) stop("Invalid simulated proportions")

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
