# Base-R analysis of saved per-run measurements. No model dependencies.

SCALING_METRICS <- c(runtime_ms = "ms/sample", peak_ram_mib = "MiB/sample",
                     mean_ram_mib = "MiB/sample", min_ram_mib = "MiB/sample")
row_key <- function(d, cols) do.call(paste, c(d[cols], sep = "|"))
run_key <- function(d) row_key(d, c("method_id", "series", "train_n", "test_n", "rep"))

condition_summary <- function(runs) {
  cols <- c("method_id", "series", "train_n", "test_n", "phase")
  template <- runs[FALSE, cols, drop = FALSE]
  template$n_repeats <- integer()
  metrics <- c("runtime_s", names(SCALING_METRICS), "gpu_peak_mib")
  for (metric in metrics) for (stat in c("n", "mean", "sd", "min", "max"))
    template[[paste0(metric, "_", stat)]] <- numeric()
  if (!nrow(runs)) return(template)
  rows <- lapply(split(runs, row_key(runs, cols)), function(g) {
    row <- g[1, cols, drop = FALSE]
    row$n_repeats <- length(unique(g$rep))
    for (metric in metrics) {
      v <- g[[metric]][is.finite(g[[metric]])]
      vals <- c(n = length(v), mean = if (length(v)) mean(v) else NA_real_,
                sd = if (length(v) > 1L) stats::sd(v) else NA_real_,
                min = if (length(v)) min(v) else NA_real_,
                max = if (length(v)) max(v) else NA_real_)
      for (stat in names(vals)) row[[paste0(metric, "_", stat)]] <- vals[[stat]]
    }
    row
  })
  do.call(rbind, rows)
}

# One curve per repetition: RAM samples within a run are NOT replicates.
# Fit only complete size grids, so failed large jobs cannot silently change
# the fitted size range.
fit_scaling <- function(runs, train_sizes, test_sizes, n_repeats = 3L,
                        relative_precision_target = 0.10) {
  if (length(relative_precision_target) != 1L ||
      !is.finite(relative_precision_target) || relative_precision_target <= 0)
    stop("relative_precision_target must be positive and finite")
  repeat_template <- data.frame(
    method_id = character(), series = character(), phase = character(),
    metric = character(), unit = character(), rep = integer(),
    n_sizes = integer(), expected_sizes = integer(), complete = logical(),
    min_n = numeric(), max_n = numeric(), intercept = numeric(), slope = numeric(),
    r_squared = numeric(), residual_sd = numeric())
  slope_template <- data.frame(
    method_id = character(), series = character(), phase = character(),
    metric = character(), unit = character(), n_repeats = integer(),
    expected_repeats = integer(), n_sizes = integer(), min_n = numeric(), max_n = numeric(),
    intercept_mean = numeric(), slope = numeric(), slope_sd = numeric(), slope_se = numeric(),
    ci_level = numeric(), ci_df = numeric(), ci_lower = numeric(), ci_upper = numeric(),
    ci_half_width = numeric(), relative_ci_half_width = numeric(),
    relative_precision_target = numeric(), ci_includes_zero = logical(),
    precision_assessment = character(), mean_r_squared = numeric(),
    estimate_with_ci = character())
  if (!nrow(runs)) return(list(repeats = repeat_template, slopes = slope_template))
  cols <- c("method_id", "series", "phase")
  repeat_rows <- slope_rows <- list()
  for (g in split(runs, row_key(runs, cols))) {
    sizes <- if (g$series[1] == "training_size") train_sizes else test_sizes
    for (metric in names(SCALING_METRICS)) {
      fits <- lapply(seq_len(n_repeats), function(r) {
        d <- g[g$rep == r & is.finite(g[[metric]]), , drop = FALSE]
        if (anyDuplicated(d$varying_n)) stop("Duplicate size within repetition: ",
          paste(g[1, cols], collapse = "/"), "/", r)
        complete <- nrow(d) == length(sizes) && setequal(d$varying_n, sizes)
        row <- data.frame(g[1, cols, drop = FALSE], metric = metric,
          unit = unname(SCALING_METRICS[metric]), rep = r,
          n_sizes = nrow(d), expected_sizes = length(sizes), complete = complete,
          min_n = min(sizes), max_n = max(sizes), intercept = NA_real_,
          slope = NA_real_, r_squared = NA_real_, residual_sd = NA_real_)
        if (complete) {
          fit <- stats::lm(d[[metric]] ~ d$varying_n)
          row$intercept <- unname(stats::coef(fit)[1])
          row$slope <- unname(stats::coef(fit)[2])
          residuals <- stats::residuals(fit)
          sst <- sum((d[[metric]] - mean(d[[metric]]))^2)
          row$r_squared <- if (sst > 0) 1 - sum(residuals^2) / sst else NA_real_
          row$residual_sd <- sqrt(sum(residuals^2) / (nrow(d) - 2L))
        }
        row
      })
      fits <- do.call(rbind, fits)
      repeat_rows[[length(repeat_rows) + 1L]] <- fits
      good <- fits[fits$complete & is.finite(fits$slope), , drop = FALSE]
      n <- nrow(good)
      beta <- if (n) mean(good$slope) else NA_real_
      sd <- if (n > 1L) stats::sd(good$slope) else NA_real_
      se <- sd / sqrt(n)
      half <- if (n > 1L) stats::qt(0.975, n - 1L) * se else NA_real_
      relative <- if (is.finite(beta) && abs(beta) > 1e-12) half / abs(beta) else NA_real_
      lower <- beta - half; upper <- beta + half
      assessment <- if (n < n_repeats) "incomplete_repetitions" else
        if (!is.finite(relative)) "near_zero_slope" else
        if (relative <= relative_precision_target) "target_met" else "more_repetitions_needed"
      row <- data.frame(g[1, cols, drop = FALSE], metric = metric,
        unit = unname(SCALING_METRICS[metric]), n_repeats = n,
        expected_repeats = n_repeats, n_sizes = length(sizes),
        min_n = min(sizes), max_n = max(sizes),
        intercept_mean = if (n) mean(good$intercept) else NA_real_,
        slope = beta, slope_sd = sd, slope_se = se, ci_level = 0.95,
        ci_df = if (n > 1L) n - 1L else NA_real_, ci_lower = lower, ci_upper = upper,
        ci_half_width = half, relative_ci_half_width = relative,
        relative_precision_target = relative_precision_target,
        ci_includes_zero = if (is.finite(half)) lower <= 0 && upper >= 0 else NA,
        precision_assessment = assessment,
        mean_r_squared = if (any(is.finite(good$r_squared)))
          mean(good$r_squared, na.rm = TRUE) else NA_real_,
        estimate_with_ci = if (is.finite(half))
          sprintf("%.6g %s (95%% CI %.6g to %.6g)", beta, SCALING_METRICS[metric], lower, upper)
          else NA_character_)
      slope_rows[[length(slope_rows) + 1L]] <- row
    }
  }
  list(repeats = do.call(rbind, repeat_rows), slopes = do.call(rbind, slope_rows))
}
