#!/usr/bin/env Rscript
## Summarize the known-function experiments. The CI is evaluated against f(x). The PI is evaluated
## against the noisy test targets y_test ~ Dirichlet(kappa f(x)) when the data were generated with
## CI_LABEL_KAPPA (Sluijterman-style), and against f(x) in the noise-free design.
## Error bars are SD across independent fits, not binomial errors over correlated
## cell types/test points. Coverage uses QUASAR's exported bounds unchanged.
options(stringsAsFactors = FALSE)
suppressPackageStartupMessages({ library(ggplot2); library(patchwork) })
PROJ <- Sys.getenv("CI_PROJ", "/mnt/ceph-hdd/cold/nhr_ni_starter_26854/bulk_deconvolution")
CI_DIR <- Sys.getenv("CI_DIR", file.path(PROJ, "data/data_derived/benchmark_ci"))
N_TRAIN <- as.integer(Sys.getenv("CI_N_TRAIN", "0"))
N_TAG <- if (N_TRAIN > 0L) paste0("_n", N_TRAIN) else ""
## Same tag as run_quasar_ci.R: results of a run with PRECISION_WEIGHT=<value> are read from and written to *_pw<value>
PRECISION_WEIGHT <- Sys.getenv("PRECISION_WEIGHT", "")
PW_TAG <- if (nzchar(PRECISION_WEIGHT)) paste0("_pw", PRECISION_WEIGHT) else ""
suite <- readRDS(file.path(CI_DIR, "exact_suite.rds"))
if (!identical(suite$version, 2L)) stop("Old simulation design: select the new three-function experiment with CI_DIR")
scenarios <- suite$scenarios
selected <- Sys.getenv("CI_SCENARIO", "")
if (nzchar(selected)) {
  if (!selected %in% scenarios) stop("Unknown CI_SCENARIO: ", selected)
  scenarios <- selected
}
if (length(scenarios) > 1L && (nzchar(Sys.getenv("CI_OUT_DIR")) || nzchar(Sys.getenv("CI_DATA_DIR"))))
  stop("Set CI_SCENARIO when overriding CI_OUT_DIR or CI_DATA_DIR")
RES_DIR <- Sys.getenv("CI_RESULTS_DIR", file.path(CI_DIR, paste0("results_exact", N_TAG, PW_TAG,
  if (nzchar(selected)) paste0("_", selected) else "")))
fit_rows <- list(); target_rows <- list(); curve_rows <- list(); status_rows <- list(); pi_check_rows <- list()
CURVE_LEVELS <- c(seq(0.01, 0.99, by = 0.01))
## Truths at zero (point mass), scored exactly as quasar_picp_curve() does by default
## (zero_handling = "point_mass", zero_floor = 0.01): a truth at or below the floor (1% of the predicted
## mean) is credited with the share of its point mass [0, p0] inside the central PIT range
## [(1 - level) / 2, (1 + level) / 2], where p0 is the predictive mass at or below the floor.
ZERO_FLOOR <- 0.01
atom_credit <- function(p, level) {
  lo <- (1 - level) / 2; hi <- (1 + level) / 2
  out <- pmax(0, pmin(p, hi) - lo) / p
  out[p <= 0] <- as.numeric(level >= 1)
  out
}
## Coverage of one interval: plain interval check, with point-mass credit for truths at zero
cover_with_zeros <- function(truth, lo, hi, p0, floor_m, level) {
  hit <- as.numeric(truth >= lo & truth <= hi)
  atom <- truth <= floor_m
  hit[atom] <- atom_credit(p0[atom], level)
  hit
}
settings <- NULL
for (scenario in scenarios) {
  data_dir <- Sys.getenv("CI_DATA_DIR", file.path(CI_DIR, paste0("simulated_data_", scenario)))
  out_dir <- Sys.getenv("CI_OUT_DIR", file.path(CI_DIR, "output", paste0("quasar_", scenario, N_TAG, PW_TAG)))
  manifest_path <- file.path(data_dir, "manifest.rds")
  manifest <- readRDS(manifest_path)
  if (!identical(manifest$design, "exact_linear") || !identical(manifest$scenario, scenario))
    stop("Wrong manifest for ", scenario)
  samples <- manifest$test_samples; cts <- manifest$cell_types
  align <- function(x) {
    m <- as.matrix(x)
    if (setequal(rownames(m), cts) && setequal(colnames(m), samples)) m <- t(m)
    if (!setequal(rownames(m), samples) || !setequal(colnames(m), cts)) stop("Result names do not match manifest")
    m <- m[samples, cts, drop = FALSE]
    if (any(!is.finite(m))) stop("Non-finite result")
    m
  }
  for (f in names(manifest$shared_md5)) {
    path <- file.path(data_dir, f)
    if (!file.exists(path) || !identical(unname(tools::md5sum(path)), manifest$shared_md5[[f]]))
      stop("Missing or changed simulation input: ", path)
  }
  f0 <- align(readRDS(file.path(data_dir, "test_function_values.rds")))
  kappa <- if (is.null(manifest$label_kappa)) Inf else manifest$label_kappa
  y_pi <- if (is.finite(kappa)) align(readRDS(file.path(data_dir, "test_noisy_targets.rds"))) else f0
  pi_target <- if (is.finite(kappa)) "y" else "f(x)"
  paths <- file.path(out_dir, "rds", sprintf("rep_%03d.rds", manifest$repetitions$repetition))
  have <- file.exists(paths)
  status_rows[[length(status_rows) + 1L]] <- data.frame(scenario = scenario,
    planned = length(paths), completed = sum(have), missing_repetitions = paste(manifest$repetitions$repetition[!have], collapse = ","))
  if (!all(have)) warning(scenario, ": ", sum(have), "/", length(paths), " fits available")
  if (sum(have) < 2L) next
  res <- lapply(paths[have], readRDS)
  rows <- manifest$repetitions[have, , drop = FALSE]
  expected_n <- if (N_TRAIN > 0L) N_TRAIN else length(manifest$training_samples)
  for (i in seq_along(res)) {
    r <- res[[i]]
    if (!identical(r$manifest_md5, unname(tools::md5sum(manifest_path))) ||
        !identical(r$repetition, rows$repetition[i]) || !identical(r$scenario, scenario) ||
        !identical(r$design, "exact_linear") || r$n_train != expected_n)
      stop("Result provenance differs from selected experiment: ", paths[have][i])
    this_settings <- r[c("quasar_args", "source_md5", "n_members", "ci_level")]
    if (is.null(settings)) settings <- this_settings
    if (!identical(this_settings, settings)) stop("Results mix QUASAR settings or source versions")
    if (!is.finite(r$ci_level) || r$ci_level <= 0 || r$ci_level >= 1 || r$n_members < 2)
      stop("Invalid interval metadata")
  }
  est <- lapply(res, function(r) align(r$cell_proportions))
  epi <- lapply(res, function(r) align(r$epistemic_variance))
  ale <- lapply(res, function(r) align(r$dirichlet_variance))
  ## Epistemic components as QUASAR combines them: epistemic = classical + model / M
  ## (quasar_perform_deconv.R). Used for the ablation curves CI (model) and CI (classical).
  var_model <- lapply(res, function(r) align(r$model_variance) / r$n_members)
  var_class <- lapply(res, function(r) align(r$classical_variance))
  epi_gap <- max(abs(unlist(Map(function(e, m, c) e - (m + c), epi, var_model, var_class))))
  if (epi_gap > 1e-8) stop("epistemic_variance != classical_variance + model_variance / M (max diff ", signif(epi_gap, 3), ")")
  if (any(unlist(epi) < 0) || any(unlist(ale) < 0)) stop("Negative variance")
  R <- length(res)
  mean_est <- Reduce(`+`, est) / R
  empirical_var <- Reduce(`+`, lapply(est, function(m) (m - mean_est)^2)) / (R - 1L)
  mean_epi <- Reduce(`+`, epi) / R
  mean_ale <- Reduce(`+`, ale) / R
  target_rows[[length(target_rows) + 1L]] <- data.frame(scenario = scenario,
    function_id = manifest$function_id, n_train = expected_n, repetitions = R,
    sample = rep(samples, times = length(cts)), cell_type = rep(cts, each = length(samples)),
    f0 = as.vector(f0), mean_estimate = as.vector(mean_est),
    sd_estimate = as.vector(sqrt(empirical_var)), bias = as.vector(mean_est - f0),
    empirical_var = as.vector(empirical_var), mean_epistemic_var = as.vector(mean_epi),
    mean_dirichlet_var = as.vector(mean_ale),
    true_aleatoric_var = if (is.finite(kappa)) as.vector(f0 * (1 - f0) / (kappa + 1)) else 0)
  for (i in seq_len(R)) {
    tot <- epi[[i]] + ale[[i]]
    m <- pmin(pmax(est[[i]], 1e-6), 1 - 1e-6)
    k <- pmax(m * (1 - m) / pmax(tot, 1e-12) - 1, 1e-3)
    a <- m * k; b <- (1 - m) * k
    df_ci <- res[[i]]$n_members - 1L
    floor_m <- pmax(ZERO_FLOOR * est[[i]], 0)
    p0_ci <- pt((floor_m - est[[i]]) / sqrt(pmax(epi[[i]], 1e-24)), df = df_ci)
    p0_pi <- pbeta(floor_m, a, b)
    for (interval in c("CI", "PI")) {
      lo <- align(res[[i]][[paste0(tolower(interval), "_lower")]])
      hi <- align(res[[i]][[paste0(tolower(interval), "_upper")]])
      if (any(lo > hi)) stop("Reversed interval bounds")
      truth <- if (interval == "PI") y_pi else f0
      covered <- cover_with_zeros(truth, lo, hi, if (interval == "PI") p0_pi else p0_ci, floor_m, res[[i]]$ci_level)
      dim(covered) <- dim(truth)
      for (ct in c("all", cts)) {
        ix <- if (ct == "all") seq_along(cts) else match(ct, cts)
        fit_rows[[length(fit_rows) + 1L]] <- data.frame(scenario = scenario,
          function_id = manifest$function_id, n_train = expected_n,
          repetition = res[[i]]$repetition, cell_type = ct, interval = interval,
          target = if (interval == "PI") pi_target else "f(x)", nominal = res[[i]]$ci_level,
          picp = mean(covered[, ix, drop = FALSE]),
          mean_width = mean((hi - lo)[, ix, drop = FALSE]),
          rmse = sqrt(mean((est[[i]][, ix, drop = FALSE] - f0[, ix, drop = FALSE])^2)))
      }
    }
    # Coverage curve over nominal levels for both intervals.
    # CI: QUASAR's analytic t interval on the epistemic variance (exact formula), plus two ablations
    #     with the same t interval on one component only: model variance / M (plain Deep Ensemble)
    #     and classical variance (BDE retraining term).
    # PI: QUASAR stores its Monte Carlo PI only at the fitted level, so the curve uses a Beta
    #     distribution with QUASAR's mean and total predictive variance (epistemic + Dirichlet);
    #     its agreement with QUASAR's own PI at the fitted level is printed below.
    ci_vars <- list(CI_model = var_model[[i]], CI_classical = var_class[[i]], CI = epi[[i]])
    ci_p0 <- lapply(ci_vars, function(v) pt((floor_m - est[[i]]) / sqrt(pmax(v, 1e-24)), df = df_ci))
    for (level in CURVE_LEVELS) {
      tq <- qt((1 + level) / 2, df_ci)
      for (nm in names(ci_vars)) {
        half <- tq * sqrt(ci_vars[[nm]])
        lo <- pmax(est[[i]] - half, 0); hi <- pmin(est[[i]] + half, 1)
        curve_rows[[length(curve_rows) + 1L]] <- data.frame(scenario = scenario,
          repetition = res[[i]]$repetition, level = level, interval = nm,
          coverage = mean(cover_with_zeros(f0, lo, hi, ci_p0[[nm]], floor_m, level)), width = mean(hi - lo))
      }
      plo <- qbeta((1 - level) / 2, a, b); phi <- qbeta((1 + level) / 2, a, b)
      curve_rows[[length(curve_rows) + 1L]] <- data.frame(scenario = scenario,
        repetition = res[[i]]$repetition, level = level, interval = "PI",
        coverage = mean(cover_with_zeros(y_pi, plo, phi, p0_pi, floor_m, level)), width = mean(phi - plo))
    }
    lv <- res[[i]]$ci_level
    plo <- qbeta((1 - lv) / 2, a, b); phi <- qbeta((1 + lv) / 2, a, b)
    qlo <- align(res[[i]]$pi_lower); qhi <- align(res[[i]]$pi_upper)
    pi_check_rows[[length(pi_check_rows) + 1L]] <- data.frame(scenario = scenario,
      repetition = res[[i]]$repetition, level = lv,
      quasar_pi_coverage = mean(cover_with_zeros(y_pi, qlo, qhi, p0_pi, floor_m, lv)),
      beta_pi_coverage = mean(cover_with_zeros(y_pi, plo, phi, p0_pi, floor_m, lv)),
      share_truth_at_zero = mean(y_pi <= floor_m),
      quasar_pi_width = mean(qhi - qlo), beta_pi_width = mean(phi - plo),
      max_abs_bound_difference = max(abs(c(plo - qlo, phi - qhi))))
  }
}
dir.create(RES_DIR, recursive = TRUE, showWarnings = FALSE)
write.csv(do.call(rbind, status_rows), file.path(RES_DIR, "completion.csv"), row.names = FALSE)
if (!length(fit_rows)) stop("No scenario has at least two valid fits; see completion.csv")
fits <- do.call(rbind, fit_rows)
targets <- do.call(rbind, target_rows)
curves <- do.call(rbind, curve_rows)
groups <- split(fits, interaction(fits$scenario, fits$cell_type, fits$interval, drop = TRUE))
summary <- do.call(rbind, lapply(groups, function(d) {
  cbind(d[1, c("scenario", "function_id", "n_train", "cell_type", "interval", "target", "nominal")],
    repetitions = nrow(d), picp_mean = mean(d$picp), picp_sd = sd(d$picp),
    mean_width = mean(d$mean_width), width_sd = sd(d$mean_width),
    rmse_mean = mean(d$rmse), rmse_sd = sd(d$rmse))
}))
write.csv(fits, file.path(RES_DIR, "per_fit_metrics.csv"), row.names = FALSE)
write.csv(summary, file.path(RES_DIR, "summary.csv"), row.names = FALSE)
write.csv(targets, file.path(RES_DIR, "per_target_predictions.csv"), row.names = FALSE)
write.csv(curves, file.path(RES_DIR, "picp_width_per_fit.csv"), row.names = FALSE)

pi_check <- do.call(rbind, pi_check_rows)
write.csv(pi_check, file.path(RES_DIR, "pi_curve_check.csv"), row.names = FALSE)

## Curves per function: median across fits (line) and range across fits (band)
curve_summary <- do.call(rbind, lapply(split(curves, interaction(curves$scenario, curves$interval, curves$level, drop = TRUE)), function(d)
  data.frame(scenario = d$scenario[1], interval = d$interval[1], level = d$level[1], fits = nrow(d),
             coverage_median = median(d$coverage), coverage_min = min(d$coverage), coverage_max = max(d$coverage),
             width_median = median(d$width), width_min = min(d$width), width_max = max(d$width))))
curve_summary <- rbind(curve_summary, do.call(rbind, lapply(split(curve_summary, interaction(curve_summary$scenario, curve_summary$interval, drop = TRUE)), function(d)
  data.frame(scenario = d$scenario[1], interval = d$interval[1], level = 0, fits = d$fits[1],
             coverage_median = 0, coverage_min = 0, coverage_max = 0, width_median = 0, width_min = 0, width_max = 0))))
curve_summary <- curve_summary[order(curve_summary$scenario, curve_summary$interval, curve_summary$level), ]
write.csv(curve_summary, file.path(RES_DIR, "picp_width_curves.csv"), row.names = FALSE)

## Pooled over all functions: median across all fits (line) and range across all fits (band).
## Per-function curves stay in picp_width_curves.csv.
pooled <- do.call(rbind, lapply(split(curves, interaction(curves$interval, curves$level, drop = TRUE)), function(d)
  data.frame(interval = d$interval[1], level = d$level[1], fits = nrow(d),
             coverage_median = median(d$coverage), coverage_min = min(d$coverage), coverage_max = max(d$coverage),
             width_median = median(d$width), width_min = min(d$width), width_max = max(d$width))))
pooled <- rbind(pooled, data.frame(interval = unique(pooled$interval), level = 0, fits = pooled$fits[1],
  coverage_median = 0, coverage_min = 0, coverage_max = 0, width_median = 0, width_min = 0, width_max = 0))
pooled <- pooled[order(pooled$interval, pooled$level), ]
write.csv(pooled, file.path(RES_DIR, "picp_width_curves_pooled.csv"), row.names = FALSE)

## One figure: A = PICP curve (left), B = mean interval width per nominal level (right). No titles or captions.
BASE_PT <- 9
AXIS_BREAKS <- seq(0, 1, by = 0.1)
INTERVALS <- c(CI_model = "CI (model variance)", CI_classical = "CI (finite-data variance)",
               CI = "CI (model + finite-data)", PI = "PI")
pal <- setNames(c("#E69F00", "#009E73", "#1b6ca8", "#c0392b"), unname(INTERVALS))
pooled$interval <- factor(INTERVALS[as.character(pooled$interval)], levels = unname(INTERVALS))
theme_fig <- theme_bw(base_size = BASE_PT) +
  theme(aspect.ratio = 1,
        panel.grid.minor = element_blank(),
        panel.grid.major = element_line(colour = "grey92", linewidth = 0.3),
        axis.text = element_text(colour = "black", size = BASE_PT - 2),
        axis.text.x = element_text(angle = 90, vjust = 0.5, hjust = 1),
        plot.tag = element_text(face = "bold", size = BASE_PT + 4),
        legend.position = "bottom", legend.title = element_blank(),
        legend.key.width = grid::unit(1.2, "lines"))
pct <- function(f) f(labels = scales::percent, breaks = AXIS_BREAKS, limits = c(0, 1), expand = c(0.01, 0.01))
p_picp <- ggplot(pooled, aes(level, coverage_median, colour = interval, fill = interval)) +
  geom_abline(slope = 1, intercept = 0, linetype = 2, colour = "grey45", linewidth = 0.4) +
  geom_ribbon(aes(ymin = coverage_min, ymax = coverage_max), colour = NA, alpha = 0.2) +
  geom_line(linewidth = 0.6) +
  scale_colour_manual(values = pal) + scale_fill_manual(values = pal) +
  pct(scale_x_continuous) + pct(scale_y_continuous) +
  labs(x = "Nominal coverage", y = "Observed coverage (PICP)", tag = "A") +
  theme_fig
width_pts <- pooled[abs(round(pooled$level / 0.05) * 0.05 - pooled$level) < 1e-9, ]
p_width <- ggplot(pooled, aes(level, width_median, colour = interval, fill = interval)) +
  geom_ribbon(aes(ymin = width_min, ymax = width_max), colour = NA, alpha = 0.2) +
  geom_line(linewidth = 0.6) +
  geom_point(data = width_pts, size = 0.9, show.legend = FALSE) +
  scale_colour_manual(values = pal) + scale_fill_manual(values = pal) +
  pct(scale_x_continuous) +
  scale_y_continuous(limits = c(0, NA), expand = expansion(mult = c(0.01, 0.05))) +
  labs(x = "Nominal coverage", y = "Mean interval width", tag = "B") +
  theme_fig
fig <- (p_picp | p_width) + plot_layout(guides = "collect") & theme(legend.position = "bottom")
for (ext in c("png", "pdf")) {
  ggsave(file.path(RES_DIR, paste0("picp_width_ci_pi.", ext)), fig, width = 7, height = 4, dpi = 300, bg = "white")
}
print(overall <- summary[summary$cell_type == "all", ], row.names = FALSE)
cat("\nPI curve check at the fitted level (Beta approximation vs QUASAR's own PI):\n")
print(pi_check, digits = 3, row.names = FALSE)
at95 <- curve_summary[abs(curve_summary$level - 0.95) < 1e-9, c("scenario", "interval", "coverage_median", "width_median")]
cat("\nCurve values at 95% per function:\n"); print(at95, digits = 3, row.names = FALSE)
cat("\nCurve values at 95%, pooled over all fits:\n")
print(pooled[abs(pooled$level - 0.95) < 1e-9, c("interval", "fits", "coverage_median", "coverage_min", "coverage_max", "width_median")], digits = 3, row.names = FALSE)
message("Saved tables and plots to ", RES_DIR)
