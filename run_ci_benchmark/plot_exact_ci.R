#!/usr/bin/env Rscript
## Summarize exact-label experiments. Both CI and PI are evaluated against f(x).
## Error bars are SD across independent fits, not binomial errors over correlated
## cell types/test points. Coverage uses QUASAR's exported bounds unchanged.
options(stringsAsFactors = FALSE)
suppressPackageStartupMessages({ library(ggplot2); library(patchwork) })
PROJ <- Sys.getenv("CI_PROJ", "/mnt/ceph-hdd/cold/nhr_ni_starter_26854/bulk_deconvolution")
CI_DIR <- Sys.getenv("CI_DIR", file.path(PROJ, "data/data_derived/benchmark_ci"))
N_TRAIN <- as.integer(Sys.getenv("CI_N_TRAIN", "0"))
N_TAG <- if (N_TRAIN > 0L) paste0("_n", N_TRAIN) else ""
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
RES_DIR <- Sys.getenv("CI_RESULTS_DIR", file.path(CI_DIR, paste0("results_exact", N_TAG,
  if (nzchar(selected)) paste0("_", selected) else "")))
fit_rows <- list(); target_rows <- list(); curve_rows <- list(); status_rows <- list()
settings <- NULL
for (scenario in scenarios) {
  data_dir <- Sys.getenv("CI_DATA_DIR", file.path(CI_DIR, paste0("simulated_data_", scenario)))
  out_dir <- Sys.getenv("CI_OUT_DIR", file.path(CI_DIR, "output", paste0("quasar_", scenario, N_TAG)))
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
    mean_dirichlet_var = as.vector(mean_ale), true_aleatoric_var = 0)
  for (i in seq_len(R)) {
    for (interval in c("CI", "PI")) {
      lo <- align(res[[i]][[paste0(tolower(interval), "_lower")]])
      hi <- align(res[[i]][[paste0(tolower(interval), "_upper")]])
      if (any(lo > hi)) stop("Reversed interval bounds")
      covered <- f0 >= lo & f0 <= hi
      for (ct in c("all", cts)) {
        ix <- if (ct == "all") seq_along(cts) else match(ct, cts)
        fit_rows[[length(fit_rows) + 1L]] <- data.frame(scenario = scenario,
          function_id = manifest$function_id, n_train = expected_n,
          repetition = res[[i]]$repetition, cell_type = ct, interval = interval,
          target = "f(x)", nominal = res[[i]]$ci_level,
          picp = mean(covered[, ix, drop = FALSE]),
          mean_width = mean((hi - lo)[, ix, drop = FALSE]),
          rmse = sqrt(mean((est[[i]][, ix, drop = FALSE] - f0[, ix, drop = FALSE])^2)))
      }
    }
    # CI only: the same analytic t interval as QUASAR. No approximate PI curve.
    for (level in seq(0.05, 0.95, 0.05)) {
      half <- qt((1 + level) / 2, res[[i]]$n_members - 1L) * sqrt(epi[[i]])
      lo <- pmax(est[[i]] - half, 0); hi <- pmin(est[[i]] + half, 1)
      curve_rows[[length(curve_rows) + 1L]] <- data.frame(scenario = scenario,
        repetition = res[[i]]$repetition, level = level,
        coverage = mean(f0 >= lo & f0 <= hi))
    }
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
write.csv(curves, file.path(RES_DIR, "ci_calibration_per_fit.csv"), row.names = FALSE)

base <- theme_classic(base_size = 11) + theme(legend.position = "bottom")
pal <- c(CI = "#1b6ca8", PI = "#c0392b")
overall <- summary[summary$cell_type == "all", ]
scenario_labels <- setNames(paste0(overall$function_id[overall$interval == "CI"],
  "\nn = ", overall$n_train[overall$interval == "CI"],
  "; fits = ", overall$repetitions[overall$interval == "CI"]), overall$scenario[overall$interval == "CI"])
coverage_panel <- function(interval) {
  d <- overall[overall$interval == interval, ]
  ggplot(d, aes(scenario, picp_mean)) +
    geom_hline(yintercept = unique(d$nominal), linetype = 2, colour = "grey40") +
    geom_errorbar(aes(ymin = picp_mean - picp_sd, ymax = picp_mean + picp_sd), width = 0.15, colour = pal[[interval]]) +
    geom_point(size = 2.5, colour = pal[[interval]]) +
    scale_x_discrete(labels = scenario_labels) +
    scale_y_continuous(breaks = seq(0, 1, 0.2)) + coord_cartesian(ylim = c(0, 1)) +
    labs(x = "Known function", y = paste(interval, "coverage of f(x)")) + base
}
p_width <- ggplot(overall, aes(scenario, mean_width, colour = interval, group = interval)) +
  geom_errorbar(aes(ymin = mean_width - width_sd, ymax = mean_width + width_sd),
                position = position_dodge(width = 0.4), width = 0.15) +
  geom_point(position = position_dodge(width = 0.4), size = 2.5) +
  scale_x_discrete(labels = scenario_labels) + scale_colour_manual(values = pal, name = NULL) +
  labs(x = "Known function", y = "Mean interval width (proportion)") + base
fig <- (coverage_panel("CI") | coverage_panel("PI") | p_width) +
  plot_annotation(caption = paste0("Points: mean across independent training-set refits; bars: ±1 SD. Dashed lines: nominal coverage.\n",
    "Exact labels, x = S p. Both interval types target f(x) = p; PI coverage here does not validate observation-noise calibration."),
    tag_levels = "A")

cell <- summary[summary$cell_type != "all", ]
p_cell <- ggplot(cell, aes(picp_mean, cell_type, colour = interval)) +
  geom_vline(xintercept = unique(cell$nominal), linetype = 2, colour = "grey40") +
  geom_errorbar(aes(xmin = picp_mean - picp_sd, xmax = picp_mean + picp_sd),
    orientation = "y", width = 0.3, position = position_dodge(width = 0.5)) +
  geom_point(position = position_dodge(width = 0.5), size = 1.8) +
  facet_wrap(~scenario, labeller = as_labeller(scenario_labels)) +
  scale_colour_manual(values = pal, name = NULL) + coord_cartesian(xlim = c(0, 1)) +
  labs(x = "Coverage of f(x), mean ± SD across fits", y = NULL) + base
curve_summary <- do.call(rbind, lapply(split(curves, interaction(curves$scenario, curves$level, drop = TRUE)), function(d)
  data.frame(scenario = d$scenario[1], level = d$level[1], coverage = mean(d$coverage), sd = sd(d$coverage))))
write.csv(curve_summary, file.path(RES_DIR, "ci_calibration.csv"), row.names = FALSE)
p_cal <- ggplot(curve_summary, aes(level, coverage)) +
  geom_abline(slope = 1, intercept = 0, linetype = 2, colour = "grey40") +
  geom_ribbon(aes(ymin = pmax(coverage - sd, 0), ymax = pmin(coverage + sd, 1)), fill = pal[["CI"]], alpha = 0.15) +
  geom_line(colour = pal[["CI"]]) + facet_wrap(~scenario, labeller = as_labeller(scenario_labels)) +
  coord_equal(xlim = c(0, 1), ylim = c(0, 1)) +
  labs(x = "Nominal CI coverage", y = "CI coverage of f(x)", caption = "Shading: ±1 SD across fits; analytic t intervals.") + base
for (ext in c("png", "pdf")) {
  ggsave(file.path(RES_DIR, paste0("ci_benchmark_grid.", ext)), fig, width = max(11, 3 * length(unique(overall$scenario))), height = 4.5, dpi = 300, bg = "white")
  ggsave(file.path(RES_DIR, paste0("coverage_by_cell_type.", ext)), p_cell, width = max(7, 4 * length(unique(overall$scenario))), height = 5, dpi = 300, bg = "white")
  ggsave(file.path(RES_DIR, paste0("ci_calibration.", ext)), p_cal, width = max(6, 3.5 * length(unique(overall$scenario))), height = 4, dpi = 300, bg = "white")
}
print(overall, row.names = FALSE)
message("Saved tables and plots to ", RES_DIR)
