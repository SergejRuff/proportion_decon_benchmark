#!/usr/bin/env Rscript
## Console-only check: does longer training reduce QUASAR's bias in the CI simulation?
## Compares a non-default training length (output/quasar_<design>_k<kappa>_s<N_STEPS>) with the
## default 5000-step run on the same data. Prints numbers only; writes no files, figures or tables.
## Usage: CI_DESIGN=lin CI_KAPPA=20 N_STEPS=10000 Rscript check_training_length.R
options(stringsAsFactors = FALSE)
PROJ    <- Sys.getenv("CI_PROJ", "/mnt/ceph-hdd/cold/nhr_ni_starter_26854/bulk_deconvolution")
CI_DIR  <- Sys.getenv("CI_DIR", file.path(PROJ, "data/data_derived/benchmark_ci"))
DESIGN  <- Sys.getenv("CI_DESIGN", "lin")
KAPPA   <- Sys.getenv("CI_KAPPA", "20")
N_STEPS <- as.integer(Sys.getenv("N_STEPS", "10000"))
DATA_DIR <- file.path(CI_DIR, sprintf("simulated_data_%s_k%s", DESIGN, KAPPA))

manifest <- readRDS(file.path(DATA_DIR, "manifest.rds"))
samples <- manifest$test_samples; cts <- manifest$cell_types
align <- function(x) { m <- as.matrix(x); if (setequal(rownames(m), cts)) m <- t(m); m[samples, cts, drop = FALSE] }
f0 <- align(readRDS(file.path(DATA_DIR, "test_function_values.rds")))

summarise_run <- function(out_dir, label) {
  paths <- list.files(file.path(out_dir, "rds"), pattern = "^rep_[0-9]+\\.rds$", full.names = TRUE)
  if (length(paths) < 2L) { cat(label, ": fewer than 2 finished repetitions in ", out_dir, "\n", sep = ""); return(invisible(NULL)) }
  reps <- lapply(paths, readRDS)
  est  <- simplify2array(lapply(reps, function(r) align(r$cell_proportions)))
  lo   <- simplify2array(lapply(reps, function(r) align(r$ci_lower)))
  hi   <- simplify2array(lapply(reps, function(r) align(r$ci_upper)))
  epi  <- simplify2array(lapply(reps, function(r) align(r$epistemic_variance)))
  f0a  <- array(f0, dim(est))
  bias <- apply(est, c(1, 2), mean) - f0
  sdm  <- sqrt(apply(epi, c(1, 2), mean))
  cat(sprintf("%-22s reps=%2d  CI coverage of f0 = %5.1f%%  RMSE vs f0 = %.2f pp  mean|bias| = %.2f pp  median |bias|/SD = %.2f  CI width = %.2f pp\n",
              label, length(paths), 100 * mean(f0a >= lo & f0a <= hi), 100 * sqrt(mean((est - f0a)^2)),
              100 * mean(abs(bias)), stats::median(abs(bias) / sdm), 100 * mean(hi - lo)))
}
summarise_run(file.path(CI_DIR, "output", sprintf("quasar_%s_k%s", DESIGN, KAPPA)), "5000 steps (default)")
summarise_run(file.path(CI_DIR, "output", sprintf("quasar_%s_k%s_s%d", DESIGN, KAPPA, N_STEPS)), sprintf("%d steps", N_STEPS))
