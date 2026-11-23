#!/usr/bin/env Rscript
## Why does the CI miss? Reads per_target_predictions.csv of one results folder and reports, overall,
## per cell type and per range of the true value f(x): systematic bias, epistemic SD (what the CI uses),
## empirical SD across fits, and bias/SD ratio. Console output only.
## Usage: Rscript diagnose_ci_bias.R <results_folder>
args <- commandArgs(trailingOnly = TRUE)
if (!length(args)) stop("Usage: Rscript diagnose_ci_bias.R <results_folder>")
d <- read.csv(file.path(args[[1]], "per_target_predictions.csv"))
d$epi_sd <- sqrt(d$mean_epistemic_var)
d$z <- abs(d$bias) / pmax(d$epi_sd, 1e-12)
summ <- function(x) data.frame(
  n = nrow(x), mean_f0_pct = 100 * mean(x$f0), share_f0_below_1pct = mean(x$f0 < 0.01),
  rms_bias_pp = 100 * sqrt(mean(x$bias^2)), mean_bias_pp = 100 * mean(x$bias),
  median_epi_sd_pp = 100 * median(x$epi_sd), median_emp_sd_pp = 100 * median(x$sd_estimate),
  median_abs_bias_over_epi_sd = median(x$z), share_abs_bias_gt_2sd = mean(x$z > 2))
p <- function(title, x) { cat("\n==", title, "==\n"); print(x, digits = 3, row.names = FALSE) }
p("All targets", summ(d))
ct <- do.call(rbind, lapply(split(d, d$cell_type), function(x) cbind(cell_type = x$cell_type[1], summ(x))))
p("Per cell type (sorted by bias/SD)", ct[order(-ct$median_abs_bias_over_epi_sd), ])
d$f0_bin <- cut(d$f0, c(-Inf, 0.001, 0.01, 0.05, 0.1, 0.2, Inf),
                labels = c("<0.1%", "0.1-1%", "1-5%", "5-10%", "10-20%", ">20%"))
bn <- do.call(rbind, lapply(split(d, d$f0_bin), function(x) cbind(f0_range = as.character(x$f0_bin[1]), summ(x))))
p("Per range of the true value f(x)", bn)
