#!/usr/bin/env Rscript
## Console-only comparison of two QUASAR output folders on the same CI simulation data.
## Prints numbers only; writes no files.
## Usage: CI_SCENARIO=exact_mix0 Rscript compare_runs.R <output folder A> <output folder B>
## Legacy data: explicitly set CI_DESIGN=lin/comp and CI_KAPPA.
options(stringsAsFactors = FALSE)
PROJ   <- Sys.getenv("CI_PROJ", "/mnt/ceph-hdd/cold/nhr_ni_starter_26854/bulk_deconvolution")
CI_DIR <- Sys.getenv("CI_DIR", file.path(PROJ, "data/data_derived/benchmark_ci"))
design <- Sys.getenv("CI_DESIGN", if (nzchar(Sys.getenv("CI_KAPPA"))) "lin" else "exact")
if (design == "exact") {
  suite <- readRDS(file.path(CI_DIR, "exact_suite.rds"))
  scenario <- Sys.getenv("CI_SCENARIO", suite$scenarios[1])
  if (!scenario %in% suite$scenarios) stop("Unknown CI_SCENARIO")
  suffix <- scenario
} else suffix <- sprintf("%s_k%s", design, Sys.getenv("CI_KAPPA", "20"))
DATA_DIR <- Sys.getenv("CI_DATA_DIR", file.path(CI_DIR, paste0("simulated_data_", suffix)))
runs <- commandArgs(trailingOnly = TRUE)
if (length(runs) < 1L) stop("Give one or more output folders")

manifest <- readRDS(file.path(DATA_DIR, "manifest.rds"))
samples <- manifest$test_samples; cts <- manifest$cell_types
align <- function(x) { m <- as.matrix(x); if (setequal(rownames(m), cts)) m <- t(m); m[samples, cts, drop = FALSE] }
f0 <- align(readRDS(file.path(DATA_DIR, "test_function_values.rds")))

for (out_dir in runs) {
  paths <- list.files(file.path(out_dir, "rds"), pattern = "^rep_[0-9]+\\.rds$", full.names = TRUE)
  if (length(paths) < 2L) { cat(basename(out_dir), ": fewer than 2 finished repetitions\n"); next }
  reps <- lapply(paths, readRDS)
  for (r in reps) if (!identical(r$manifest_md5, unname(tools::md5sum(file.path(DATA_DIR, "manifest.rds")))) )
    stop("Results do not match selected simulation: ", out_dir)
  est <- simplify2array(lapply(reps, function(r) align(r$cell_proportions)))
  lo  <- simplify2array(lapply(reps, function(r) align(r$ci_lower)))
  hi  <- simplify2array(lapply(reps, function(r) align(r$ci_upper)))
  epi <- simplify2array(lapply(reps, function(r) align(r$epistemic_variance)))
  f0a <- array(f0, dim(est))
  bias <- apply(est, c(1, 2), mean) - f0
  cat(sprintf("%-24s reps=%2d  CI coverage of f0 = %5.1f%%  RMSE vs f0 = %.2f pp  mean|bias| = %.2f pp  median |bias|/SD = %.2f  CI width = %.2f pp\n",
              basename(out_dir), length(paths), 100 * mean(f0a >= lo & f0a <= hi), 100 * sqrt(mean((est - f0a)^2)),
              100 * mean(abs(bias)), stats::median(abs(bias) / sqrt(apply(epi, c(1, 2), mean))), 100 * mean(hi - lo)))
}
