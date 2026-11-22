#!/usr/bin/env Rscript
## =====================================================================
## Default: exact-label known-function benchmark; see plot_exact_ci.R.
## The implementation below the routing block is retained for legacy runs.
## Legacy CI_KAPPA experiment:
##
## Truths (known by construction of the simulation):
##   CI target: f0(x), the frozen teacher mean (test_function_values.rds)
##   PI target: a fresh noisy label y ~ Dir(kappa * f0(x)), drawn here once
##              per repetition with a fixed seed
##   aleatoric variance: f0 (1 - f0) / (kappa + 1)
##   epistemic variance: variance of the estimates across repetitions
##
## A method that separates the two should show:
##   CI covers f0 at the nominal level, PI covers y at the nominal level,
##   CI under-covers y, PI over-covers f0,
##   epistemic_variance ~ empirical variance across fits,
##   dirichlet_variance ~ true aleatoric variance.
##
## Usage (HPC paths are the defaults; locally point CI_DIR at your copy):
##   CI_DIR=/home/sergej/Schreibtisch/benchmark_ci Rscript plot_ci_benchmark.R
## Works with a partial set of repetitions (>= 2) and reports how many.
## =====================================================================
## Default route: exact-label known-function experiment (no kappa).
if (Sys.getenv("CI_DESIGN", if (nzchar(Sys.getenv("CI_KAPPA"))) "comp" else "exact") == "exact") {
  script <- sub("^--file=", "", commandArgs()[grepl("^--file=", commandArgs())][1])
  source(file.path(dirname(normalizePath(script)), "plot_exact_ci.R"))
  quit(save = "no")
}

options(stringsAsFactors = FALSE)
suppressPackageStartupMessages(library(ggplot2))

PROJ     <- Sys.getenv("CI_PROJ", "/mnt/ceph-hdd/cold/nhr_ni_starter_26854/bulk_deconvolution")
CI_DIR   <- Sys.getenv("CI_DIR", file.path(PROJ, "data/data_derived/benchmark_ci"))
## CI_KAPPA selects a composition-target data set (create_simulated_data_composition.R)
KAPPA_TAG <- Sys.getenv("CI_KAPPA", "")
DESIGN   <- Sys.getenv("CI_DESIGN", "comp")
SUFFIX   <- if (nzchar(KAPPA_TAG)) paste0(DESIGN, "_k", KAPPA_TAG) else "30rep"
## CI_N_TRAIN selects a training-size run (output/quasar_comp_k<kappa>_n<N>)
N_TRAIN  <- as.integer(Sys.getenv("CI_N_TRAIN", "0"))
N_TAG    <- if (N_TRAIN > 0L) paste0("_n", N_TRAIN) else ""
DATA_DIR <- Sys.getenv("CI_DATA_DIR", file.path(CI_DIR, paste0("simulated_data_", SUFFIX)))
OUT_DIR  <- Sys.getenv("CI_OUT_DIR", file.path(CI_DIR, paste0("output/quasar_", SUFFIX, N_TAG)))
RES_DIR  <- Sys.getenv("CI_RESULTS_DIR", file.path(CI_DIR, paste0("results_", SUFFIX, N_TAG)))
LEVELS   <- seq(0.05, 0.95, by = 0.05)
Y_SEED_OFFSET <- 7919L

dir.create(RES_DIR, recursive = TRUE, showWarnings = FALSE)

## ---------------------------------------------------------------------
## Load
## ---------------------------------------------------------------------
manifest <- readRDS(file.path(DATA_DIR, "manifest.rds"))
samples  <- manifest$test_samples
cts      <- manifest$cell_types
kappa    <- manifest$kappa

align <- function(x) {
  m <- as.matrix(x)
  if (setequal(rownames(m), cts) && setequal(colnames(m), samples)) m <- t(m)
  m[samples, cts, drop = FALSE]
}

f0 <- align(readRDS(file.path(DATA_DIR, "test_function_values.rds")))

paths <- file.path(OUT_DIR, "rds", sprintf("rep_%03d.rds", manifest$repetitions$repetition))
have  <- file.exists(paths)
if (sum(have) < 2L) stop("Need at least 2 finished repetitions in ", file.path(OUT_DIR, "rds"))
if (!all(have)) message("Using ", sum(have), " of ", length(paths), " repetitions (others not finished)")

res <- lapply(paths[have], readRDS)
reps <- manifest$repetitions[have, ]
for (r in res) {
  if (!identical(r$quasar_args, res[[1]]$quasar_args) || !identical(r$source_md5, res[[1]]$source_md5)) {
    stop("Results mix different QUASAR settings or code versions")
  }
}
R  <- length(res)
df <- res[[1]]$n_members - 1L
ci_level <- res[[1]]$ci_level

get <- function(field) lapply(res, function(r) align(r[[field]]))
est <- get("cell_proportions"); epi <- get("epistemic_variance"); ale <- get("dirichlet_variance")
ci_lo <- get("ci_lower"); ci_hi <- get("ci_upper"); pi_lo <- get("pi_lower"); pi_hi <- get("pi_upper")

## fresh noisy test labels, one draw per repetition
draw_dirichlet <- function(alpha, seed) {
  set.seed(seed)
  g <- matrix(rgamma(length(alpha), shape = alpha), nrow(alpha), dimnames = dimnames(alpha))
  g / rowSums(g)
}
y <- lapply(seq_len(R), function(i) draw_dirichlet(kappa * f0, reps$simulation_seed[i] + Y_SEED_OFFSET))

## ---------------------------------------------------------------------
## Coverage at QUASAR's own level, using its exported bounds
## ---------------------------------------------------------------------
inside <- function(t, lo, hi) t >= lo & t <= hi
cov_tab <- function(lo, hi, truth) Reduce(`+`, Map(function(l, h, t) inside(t, l, h), lo, hi, truth)) / R

f0_list <- rep(list(f0), R)
cov95 <- list(
  "CI vs f0" = cov_tab(ci_lo, ci_hi, f0_list),
  "CI vs y"  = cov_tab(ci_lo, ci_hi, y),
  "PI vs f0" = cov_tab(pi_lo, pi_hi, f0_list),
  "PI vs y"  = cov_tab(pi_lo, pi_hi, y)
)
coverage_95 <- do.call(rbind, lapply(names(cov95), function(k) data.frame(
  comparison = k, cell_type = c("all", cts),
  coverage = c(mean(cov95[[k]]), colMeans(cov95[[k]])), nominal = ci_level)))
coverage_95$interval <- sub(" vs.*", "", coverage_95$comparison)
coverage_95$target   <- sub(".*vs ", "", coverage_95$comparison)

## ---------------------------------------------------------------------
## Calibration curves across levels
##   CI: QUASAR's analytic t-interval on epistemic variance (exact formula)
##   PI: Gaussian approximation on epistemic + Dirichlet variance (QUASAR's
##       exported PI uses Monte Carlo draws and exists only at ci_level)
## ---------------------------------------------------------------------
curve_rows <- list()
for (lev in LEVELS) {
  qt_ <- qt((1 + lev) / 2, df); qz <- qnorm((1 + lev) / 2)
  ci_b <- lapply(seq_len(R), function(i) {
    h <- qt_ * sqrt(pmax(epi[[i]], 0)); list(lo = pmax(est[[i]] - h, 0), hi = pmin(est[[i]] + h, 1))
  })
  pi_b <- lapply(seq_len(R), function(i) {
    h <- qz * sqrt(pmax(epi[[i]] + ale[[i]], 0)); list(lo = pmax(est[[i]] - h, 0), hi = pmin(est[[i]] + h, 1))
  })
  cov <- function(b, truth) mean(unlist(Map(function(bb, t) inside(t, bb$lo, bb$hi), b, truth)))
  curve_rows[[length(curve_rows) + 1L]] <- data.frame(
    level = lev,
    interval = c("CI", "CI", "PI", "PI"),
    target   = c("f0", "y", "f0", "y"),
    coverage = c(cov(ci_b, f0_list), cov(ci_b, y), cov(pi_b, f0_list), cov(pi_b, y)))
}
curves <- do.call(rbind, curve_rows)

## ---------------------------------------------------------------------
## Variance decomposition check per (sample, cell type)
## ---------------------------------------------------------------------
mean_est  <- Reduce(`+`, est) / R
emp_var   <- Reduce(`+`, lapply(est, function(m) (m - mean_est)^2)) / (R - 1L)
mean_epi  <- Reduce(`+`, epi) / R
mean_ale  <- Reduce(`+`, ale) / R
true_ale  <- f0 * (1 - f0) / (kappa + 1)
bias      <- mean_est - f0

variance_check <- rbind(
  data.frame(component = "epistemic", cell_type = rep(cts, each = length(samples)),
             truth = as.vector(emp_var), estimate = as.vector(mean_epi)),
  data.frame(component = "aleatoric", cell_type = rep(cts, each = length(samples)),
             truth = as.vector(true_ale), estimate = as.vector(mean_ale)))

nz <- f0 > 0
summary_tab <- data.frame(
  kappa                     = kappa,
  n_train                   = if (!is.null(res[[1]]$n_train)) res[[1]]$n_train else length(manifest$training_samples),
  repetitions               = R,
  ensemble_members          = df + 1L,
  ci_level                  = ci_level,
  coverage_CI_f0            = mean(cov95[["CI vs f0"]]),
  coverage_PI_y             = mean(cov95[["PI vs y"]]),
  coverage_CI_y             = mean(cov95[["CI vs y"]]),
  coverage_PI_f0            = mean(cov95[["PI vs f0"]]),
  epistemic_ratio_median    = median(mean_epi / pmax(emp_var, 1e-12)),
  aleatoric_ratio_median    = median(mean_ale / true_ale),
  mean_ci_width             = mean(unlist(Map(`-`, ci_hi, ci_lo))),
  mean_pi_width             = mean(unlist(Map(`-`, pi_hi, pi_lo))),
  rmse                      = sqrt(mean((mean_est - f0)^2)),
  median_abs_bias_over_sd   = median(abs(bias) / pmax(sqrt(emp_var), 1e-12)),
  ## targets with a nonzero true proportion (zero targets are covered almost trivially because
  ## the bounds are clipped at 0; real compositions contain many absent cell types)
  share_zero_targets        = mean(f0 == 0),
  coverage_CI_f0_nonzero    = mean(cov95[["CI vs f0"]][f0 > 0]),
  coverage_PI_y_nonzero     = mean(cov95[["PI vs y"]][f0 > 0]),
  aleatoric_ratio_nonzero   = median((mean_ale / true_ale)[f0 > 0]),
  ## CI coverage of the across-repetition mean estimate: checks the CI width alone (no bias)
  coverage_CI_refit_mean    = mean(cov_tab(ci_lo, ci_hi, rep(list(mean_est), R))),
  ## variance components (medians over nonzero targets) for summarize_uncertainty_separation.R
  median_epistemic_var      = median(mean_epi[nz]),
  median_empirical_var      = median(emp_var[nz]),
  median_aleatoric_var      = median(mean_ale[nz]),
  median_true_aleatoric_var = median(true_ale[nz]),
  implied_kappa_median      = median((f0 * (1 - f0) / pmax(mean_ale, 1e-12) - 1)[nz])
)

## ---------------------------------------------------------------------
## Tables
## ---------------------------------------------------------------------
write.csv(summary_tab,  file.path(RES_DIR, "summary.csv"), row.names = FALSE)
write.csv(coverage_95,  file.path(RES_DIR, "coverage_at_ci_level.csv"), row.names = FALSE)
write.csv(curves,       file.path(RES_DIR, "calibration_curves.csv"), row.names = FALSE)
write.csv(data.frame(sample = rep(samples, times = length(cts)), cell_type = rep(cts, each = length(samples)),
                     f0 = as.vector(f0), mean_estimate = as.vector(mean_est), bias = as.vector(bias),
                     empirical_var = as.vector(emp_var), mean_epistemic_var = as.vector(mean_epi),
                     true_aleatoric_var = as.vector(true_ale), mean_dirichlet_var = as.vector(mean_ale)),
          file.path(RES_DIR, "per_target_variances.csv"), row.names = FALSE)

## ---------------------------------------------------------------------
## Plots (no titles or captions)
## ---------------------------------------------------------------------
pal <- c("CI vs f0" = "#1b6ca8", "CI vs y" = "#8fbbe0", "PI vs y" = "#c0392b", "PI vs f0" = "#eaa79f")
base <- theme_classic(base_size = 13)

curves$comparison <- paste(curves$interval, "vs", curves$target)
p_curve <- ggplot(curves, aes(level, coverage, colour = comparison)) +
  geom_abline(slope = 1, intercept = 0, linetype = 2, colour = "grey50") +
  geom_line(linewidth = 0.9) + geom_point(size = 1.6) +
  scale_colour_manual(values = pal) +
  coord_equal(xlim = c(0, 1), ylim = c(0, 1)) +
  labs(x = "Nominal coverage", y = "Empirical coverage", colour = NULL) + base

cov_all <- coverage_95[coverage_95$cell_type == "all", ]
cov_all$comparison <- factor(cov_all$comparison, levels = names(pal))
p_bars <- ggplot(cov_all, aes(comparison, coverage, fill = comparison)) +
  geom_col(width = 0.65) +
  geom_hline(yintercept = ci_level, linetype = 2, colour = "grey30") +
  scale_fill_manual(values = pal, guide = "none") +
  scale_y_continuous(limits = c(0, 1)) +
  labs(x = NULL, y = sprintf("Coverage at %g%% level", 100 * ci_level)) + base

cov_ct <- coverage_95[coverage_95$cell_type != "all" & coverage_95$comparison %in% c("CI vs f0", "PI vs y"), ]
p_ct <- ggplot(cov_ct, aes(coverage, reorder(cell_type, coverage), colour = comparison)) +
  geom_vline(xintercept = ci_level, linetype = 2, colour = "grey50") +
  geom_point(size = 2.6) +
  scale_colour_manual(values = pal) +
  scale_x_continuous(limits = c(0, 1)) +
  labs(x = sprintf("Coverage at %g%% level", 100 * ci_level), y = NULL, colour = NULL) + base

p_var <- ggplot(variance_check, aes(truth, estimate)) +
  geom_abline(slope = 1, intercept = 0, linetype = 2, colour = "grey50") +
  geom_point(alpha = 0.25, size = 0.7, colour = "#34495e") +
  scale_x_log10() + scale_y_log10() +
  facet_wrap(~ component, scales = "free") +
  labs(x = "True variance", y = "QUASAR variance") + base

widths <- rbind(
  data.frame(interval = "CI", cell_type = rep(cts, each = length(samples)),
             width = as.vector(Reduce(`+`, Map(`-`, ci_hi, ci_lo)) / R)),
  data.frame(interval = "PI", cell_type = rep(cts, each = length(samples)),
             width = as.vector(Reduce(`+`, Map(`-`, pi_hi, pi_lo)) / R)))
p_width <- ggplot(widths, aes(cell_type, width, fill = interval)) +
  geom_boxplot(outlier.size = 0.4) +
  scale_fill_manual(values = c(CI = "#1b6ca8", PI = "#c0392b")) +
  scale_y_log10() +
  labs(x = NULL, y = "Mean interval width", fill = NULL) + base +
  theme(axis.text.x = element_text(angle = 40, hjust = 1))

save_plot <- function(p, name, w, h) {
  for (ext in c("png", "pdf")) ggsave(file.path(RES_DIR, paste0(name, ".", ext)), p, width = w, height = h, dpi = 300)
}
save_plot(p_curve, "calibration_curves", 6.5, 5.5)
save_plot(p_bars,  "coverage_ci_vs_pi", 6, 4.5)
save_plot(p_ct,    "coverage_by_cell_type", 7, 5)
save_plot(p_var,   "variance_check", 9, 4.5)
save_plot(p_width, "interval_widths", 9, 5)

print(t(summary_tab))
message("Saved tables and plots to ", RES_DIR)
