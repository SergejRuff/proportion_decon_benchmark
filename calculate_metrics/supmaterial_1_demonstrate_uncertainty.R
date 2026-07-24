quasar_files <- list.files("/home/sergej/Schreibtisch/program/quasar/R/", full.names = TRUE)
invisible(lapply(quasar_files, source))

library(dplyr)
library(tidyr)
library(tibble)
library(ggplot2)
library(patchwork)

pred_root <- "methods_r/output/cov_seed/python"
gt_dir <- "/home/sergej/Schreibtisch/program/10_compare_deconvolution_methods/analysis/data_derived/covid_immune_atlas/pseudo_bulk_all/"
ref_levels <- c(0.005, 0.01, 0.02)
rare_thresholds <- c(0.005, 0.01, 0.05)
bin_breaks <- c(0, 0.005, 0.01, 0.05, 1)
bin_labels <- c("truth <0.5%", "truth 0.5-1%", "truth 1-5%", "truth >=5%")

read_prop <- function(f) {
  sep <- if (grepl("\\.csv$", f, ignore.case = TRUE)) "," else "\t"
  df <- read.delim(f, header = TRUE, sep = sep, check.names = FALSE, stringsAsFactors = FALSE)
  if (ncol(df) == 1) {
    alt <- if (sep == "\t") "," else "\t"
    df2 <- read.delim(f, header = TRUE, sep = alt, check.names = FALSE, stringsAsFactors = FALSE)
    if (ncol(df2) > 1) df <- df2
  }
  if (!is.numeric(df[[1]])) {
    rn <- as.character(df[[1]])
    df <- df[, -1, drop = FALSE]
    rownames(df) <- rn
  }
  m <- as.matrix(df)
  storage.mode(m) <- "numeric"
  m[is.na(m)] <- 0
  m
}

run_id_from_file <- function(x) {
  if (length(x) == 0) return(character(0))
  b <- basename(x)
  id <- sub(".*run[_.-]?(\\d+).*", "\\1", b)
  id[id == b] <- NA_character_
  out <- rep(NA_character_, length(b))
  ok <- !is.na(id)
  out[ok] <- paste0("run_", as.integer(id[ok]))
  out
}

list_subdirs <- function(p) {
  x <- list.files(p, full.names = TRUE)
  if (length(x) == 0) return(character(0))
  x[file.info(x)$isdir %in% TRUE]
}

find_prop_files <- function(d) {
  f <- list.files(d, pattern = "\\.(tsv|txt|csv)$", full.names = TRUE, recursive = TRUE)
  f[!grepl("^\\.", basename(f))]
}

sort_by_number <- function(x, prefix) {
  n <- suppressWarnings(as.numeric(sub(prefix, "", basename(x))))
  x[order(n, basename(x), na.last = TRUE)]
}

orient_gt <- function(g, est) {
  if (length(intersect(rownames(g), rownames(est))) == 0 &&
      length(intersect(colnames(g), rownames(est))) > 0) {
    g <- t(g)
  }
  g
}

gt_files <- list.files(gt_dir, pattern = "\\.rds$", full.names = TRUE)
gt_runs <- run_id_from_file(gt_files)
gt_files <- gt_files[!is.na(gt_runs)]
gt_runs <- gt_runs[!is.na(gt_runs)]
gt_by_run <- setNames(
  lapply(gt_files, function(f) {
    g <- readRDS(f)$ground_truth_proportions
    g <- as.matrix(g)
    storage.mode(g) <- "numeric"
    g
  }),
  gt_runs
)

methods <- basename(list_subdirs(pred_root))
pooled <- list()

for (m in methods) {
  seed_dirs <- sort_by_number(list_subdirs(file.path(pred_root, m)), "seed_")
  seeds <- basename(seed_dirs)
  if (length(seed_dirs) == 0) next
  pooled[[m]] <- list()
  for (i in seq_along(seeds)) {
    fs <- find_prop_files(seed_dirs[i])
    if (length(fs) == 0) next
    runs <- run_id_from_file(fs)
    fs <- fs[!is.na(runs)]
    runs <- runs[!is.na(runs)]
    if (length(fs) == 0) next
    dup <- duplicated(runs)
    fs <- fs[!dup]
    runs <- runs[!dup]
    est_by_run <- setNames(lapply(fs, read_prop), runs)
    common_runs <- intersect(names(est_by_run), names(gt_by_run))
    if (length(common_runs) == 0) next
    common_runs <- common_runs[order(as.numeric(sub("run_", "", common_runs)))]
    gt_use <- lapply(common_runs, function(r) orient_gt(gt_by_run[[r]], est_by_run[[r]]))
    names(gt_use) <- common_runs
    cts <- sort(Reduce(intersect, c(lapply(est_by_run[common_runs], colnames), lapply(gt_use, colnames))))
    if (length(cts) == 0) next
    E <- list()
    G <- list()
    for (r in common_runs) {
      e <- est_by_run[[r]]
      g <- gt_use[[r]]
      sm <- sort(intersect(rownames(e), rownames(g)))
      e <- e[sm, cts, drop = FALSE]
      g <- g[sm, cts, drop = FALSE]
      rownames(e) <- paste0(r, "|", sm)
      rownames(g) <- paste0(r, "|", sm)
      E[[r]] <- e
      G[[r]] <- g
    }
    pooled[[m]][[seeds[i]]] <- list(est = do.call(rbind, E), gt = do.call(rbind, G), seed_idx = i)
  }
}

pooled <- pooled[vapply(pooled, length, integer(1)) > 0]
if (length(pooled) == 0) stop("No predictions could be loaded. Check pred_root and the file layout.")

long <- bind_rows(lapply(names(pooled), function(m) {
  bind_rows(lapply(names(pooled[[m]]), function(s) {
    P <- pooled[[m]][[s]]$est
    G <- pooled[[m]][[s]]$gt
    data.frame(
      method = m,
      seed = s,
      seed_idx = pooled[[m]][[s]]$seed_idx,
      sample = rep(rownames(P), times = ncol(P)),
      celltype = rep(colnames(P), each = nrow(P)),
      estimate = as.vector(P),
      truth = as.vector(G),
      stringsAsFactors = FALSE
    )
  }))
})) %>%
  dplyr::mutate(
    run = sub("\\|.*", "", sample),
    sample_id = sub(".*\\|", "", sample),
    unit = paste(method, sample, celltype, sep = "::")
  )

run_levels <- unique(long$run)[order(as.numeric(sub("run_", "", unique(long$run))))]
long <- long %>% dplyr::mutate(run = factor(run, levels = run_levels))

delta_p <- long %>%
  dplyr::group_by(method, run, sample, sample_id, celltype, unit) %>%
  dplyr::summarise(
    truth = dplyr::first(truth),
    pred_min = min(estimate),
    pred_max = max(estimate),
    pred_mean = mean(estimate),
    delta_p = max(estimate) - min(estimate),
    pred_sd = sd(estimate),
    seed_at_min = seed[which.min(estimate)],
    seed_at_max = seed[which.max(estimate)],
    .groups = "drop"
  ) %>%
  dplyr::mutate(
    truth_bin = cut(truth, breaks = bin_breaks, labels = bin_labels, include.lowest = TRUE, right = FALSE),
    delta_over_truth = ifelse(truth > 0, delta_p / truth, NA_real_)
  )

sample_rmse <- long %>%
  dplyr::group_by(method, run, sample, sample_id, seed, seed_idx) %>%
  dplyr::summarise(rmse = sqrt(mean((estimate - truth)^2)), .groups = "drop")

delta_rmse <- sample_rmse %>%
  dplyr::group_by(method, run, sample, sample_id) %>%
  dplyr::summarise(
    rmse_min = min(rmse),
    rmse_max = max(rmse),
    rmse_median = median(rmse),
    delta_rmse = max(rmse) - min(rmse),
    fold_change = max(rmse) / (min(rmse) + 1e-12),
    best_seed = seed[which.min(rmse)],
    worst_seed = seed[which.max(rmse)],
    .groups = "drop"
  )

delta_rmse_run <- delta_rmse %>%
  dplyr::group_by(method, run) %>%
  dplyr::summarise(
    n_samples = dplyr::n(),
    median_rmse = median(rmse_median),
    median_delta_rmse = median(delta_rmse),
    q90_delta_rmse = quantile(delta_rmse, 0.9),
    max_delta_rmse = max(delta_rmse),
    n_ge_0005 = sum(delta_rmse >= 0.005),
    n_ge_001 = sum(delta_rmse >= 0.01),
    n_ge_002 = sum(delta_rmse >= 0.02),
    frac_ge_0005 = mean(delta_rmse >= 0.005),
    frac_ge_001 = mean(delta_rmse >= 0.01),
    frac_ge_002 = mean(delta_rmse >= 0.02),
    .groups = "drop"
  )

delta_p_run <- delta_p %>%
  dplyr::group_by(method, run) %>%
  dplyr::summarise(
    n_predictions = dplyr::n(),
    median_delta_p = median(delta_p),
    q90_delta_p = quantile(delta_p, 0.9),
    max_delta_p = max(delta_p),
    n_ge_0005 = sum(delta_p >= 0.005),
    n_ge_001 = sum(delta_p >= 0.01),
    n_ge_002 = sum(delta_p >= 0.02),
    frac_ge_0005 = mean(delta_p >= 0.005),
    frac_ge_001 = mean(delta_p >= 0.01),
    frac_ge_002 = mean(delta_p >= 0.02),
    .groups = "drop"
  )

truth_inventory <- delta_p %>%
  dplyr::group_by(method, truth_bin) %>%
  dplyr::summarise(n_units = dplyr::n(), .groups = "drop") %>%
  pivot_wider(names_from = truth_bin, values_from = n_units, values_fill = 0)

rare_summary <- bind_rows(lapply(rare_thresholds, function(th) {
  delta_p %>%
    dplyr::filter(truth < th) %>%
    dplyr::group_by(method) %>%
    dplyr::summarise(
      truth_below = th,
      n_units = dplyr::n(),
      median_truth = median(truth),
      median_delta_p = median(delta_p),
      q90_delta_p = quantile(delta_p, 0.9),
      max_delta_p = max(delta_p),
      median_delta_over_truth = median(delta_over_truth, na.rm = TRUE),
      frac_delta_exceeds_truth = mean(delta_p >= truth),
      frac_delta_ge_0005 = mean(delta_p >= 0.005),
      frac_delta_ge_001 = mean(delta_p >= 0.01),
      .groups = "drop"
    )
})) %>%
  dplyr::arrange(method, truth_below)

rare_summary_run <- bind_rows(lapply(rare_thresholds, function(th) {
  delta_p %>%
    dplyr::filter(truth < th) %>%
    dplyr::group_by(method, run) %>%
    dplyr::summarise(
      truth_below = th,
      n_units = dplyr::n(),
      median_delta_p = median(delta_p),
      frac_delta_exceeds_truth = mean(delta_p >= truth),
      frac_delta_ge_001 = mean(delta_p >= 0.01),
      .groups = "drop"
    )
})) %>%
  dplyr::arrange(method, truth_below, run)

rare_celltypes <- delta_p %>%
  dplyr::filter(truth < 0.01) %>%
  dplyr::group_by(method, celltype) %>%
  dplyr::summarise(
    n_units = dplyr::n(),
    median_truth = median(truth),
    median_delta_p = median(delta_p),
    median_delta_over_truth = median(delta_over_truth, na.rm = TRUE),
    frac_delta_exceeds_truth = mean(delta_p >= truth),
    .groups = "drop"
  ) %>%
  dplyr::arrange(method, dplyr::desc(median_delta_over_truth))

worst_rare_units <- delta_p %>%
  dplyr::filter(truth < 0.01) %>%
  dplyr::arrange(dplyr::desc(delta_over_truth)) %>%
  dplyr::select(method, run, sample_id, celltype, truth, pred_min, pred_max, delta_p,
                delta_over_truth, seed_at_min, seed_at_max) %>%
  head(30)

worst_samples <- delta_rmse %>%
  dplyr::arrange(dplyr::desc(delta_rmse)) %>%
  dplyr::select(method, run, sample_id, rmse_min, rmse_max, delta_rmse, fold_change, best_seed, worst_seed) %>%
  head(30)

exceedance <- function(df, value_col, group_cols, grid) {
  df %>%
    dplyr::group_by(dplyr::across(dplyr::all_of(group_cols))) %>%
    dplyr::group_modify(~ tibble(
      x = grid,
      frac = vapply(grid, function(g) mean(.x[[value_col]] >= g, na.rm = TRUE), numeric(1))
    )) %>%
    dplyr::ungroup()
}

delta_p_profile <- delta_p %>%
  dplyr::group_by(method, run) %>%
  dplyr::summarise(
    med = median(delta_p),
    q25 = quantile(delta_p, 0.25),
    q75 = quantile(delta_p, 0.75),
    q10 = quantile(delta_p, 0.10),
    q90 = quantile(delta_p, 0.90),
    .groups = "drop"
  ) %>%
  dplyr::mutate(run_idx = as.numeric(run))

grid_rmse <- exp(seq(log(1e-4), log(max(delta_rmse$delta_rmse) * 1.05), length.out = 240))
exceed_rmse <- exceedance(delta_rmse, "delta_rmse", c("method", "run"), grid_rmse)

ratio_data <- delta_p %>% dplyr::filter(!is.na(delta_over_truth), delta_over_truth > 0)
grid_ratio <- exp(seq(log(1e-3), log(max(ratio_data$delta_over_truth) * 1.05), length.out = 240))
exceed_ratio <- exceedance(ratio_data, "delta_over_truth", c("method"), grid_ratio)

exceed_rmse_env <- exceed_rmse %>%
  dplyr::group_by(method, x) %>%
  dplyr::summarise(
    frac_min = min(frac),
    frac_max = max(frac),
    frac_med = median(frac),
    .groups = "drop"
  )

exceed_ratio_bg <- exceed_ratio %>% dplyr::rename(method_bg = method)

scatter_data <- delta_p %>% dplyr::filter(truth > 0, delta_p > 0)

dropped_counts <- delta_p %>%
  dplyr::group_by(method) %>%
  dplyr::summarise(
    n_units = dplyr::n(),
    n_truth_zero = sum(truth == 0),
    n_delta_zero = sum(delta_p == 0),
    .groups = "drop"
  )

base_theme <- theme_bw(base_size = 9) +
  theme(
    panel.grid.minor = element_blank(),
    strip.background = element_rect(fill = "grey92", colour = NA),
    strip.text = element_text(size = 8),
    legend.position = "bottom",
    legend.key.size = unit(0.4, "cm")
  )

p1 <- ggplot(delta_p_profile, aes(x = run_idx)) +
  geom_hline(yintercept = ref_levels, linetype = "dashed", linewidth = 0.3, colour = "grey55") +
  geom_ribbon(aes(ymin = q10, ymax = q90), alpha = 0.15, fill = "grey25") +
  geom_ribbon(aes(ymin = q25, ymax = q75), alpha = 0.3, fill = "grey25") +
  geom_line(aes(y = med), linewidth = 0.5) +
  geom_point(aes(y = med), size = 1.2) +
  facet_wrap(~ method, nrow = 1) +
  scale_x_continuous(breaks = seq_along(run_levels), labels = run_levels) +
  scale_y_continuous(trans = "sqrt") +
  labs(x = NULL, y = "seed-induced range of one prediction") +
  base_theme +
  theme(axis.text.x = element_text(angle = 45, hjust = 1, size = 7))

p2 <- ggplot() +
  geom_vline(xintercept = ref_levels, linetype = "dashed", linewidth = 0.3, colour = "grey55") +
  geom_ribbon(data = exceed_rmse_env, aes(x = x, ymin = frac_min, ymax = frac_max),
              fill = "grey20", alpha = 0.18) +
  geom_line(data = exceed_rmse, aes(x = x, y = frac, group = run),
            colour = "grey20", linewidth = 0.25, alpha = 0.55) +
  geom_line(data = exceed_rmse_env, aes(x = x, y = frac_med), colour = "grey5", linewidth = 0.75) +
  facet_wrap(~ method, nrow = 1) +
  scale_x_continuous(trans = "log10", labels = function(z) format(z, scientific = FALSE, drop0trailing = TRUE)) +
  scale_y_continuous(limits = c(0, 1)) +
  labs(x = "seed-induced range of per-sample RMSE", y = "fraction of samples at least this large") +
  base_theme

p3 <- ggplot(scatter_data, aes(x = truth, y = delta_p)) +
  geom_abline(slope = 1, intercept = 0, linewidth = 0.4, colour = "grey25") +
  geom_vline(xintercept = rare_thresholds, linetype = "dashed", linewidth = 0.3, colour = "grey55") +
  geom_point(size = 0.25, alpha = 0.12) +
  facet_wrap(~ method, nrow = 1) +
  scale_x_continuous(trans = "log10", labels = function(z) format(z, scientific = FALSE, drop0trailing = TRUE)) +
  scale_y_continuous(trans = "log10", labels = function(z) format(z, scientific = FALSE, drop0trailing = TRUE)) +
  labs(x = "true proportion of that cell type in that sample", y = "seed-induced range of the prediction") +
  base_theme

p4 <- ggplot() +
  geom_vline(xintercept = 1, linewidth = 0.4, colour = "grey25") +
  geom_line(data = exceed_ratio_bg, aes(x = x, y = frac, group = method_bg),
            colour = "grey72", linewidth = 0.4) +
  geom_line(data = exceed_ratio, aes(x = x, y = frac), colour = "grey5", linewidth = 0.8) +
  facet_wrap(~ method, nrow = 1) +
  scale_x_continuous(trans = "log10", labels = function(z) format(z, scientific = FALSE, drop0trailing = TRUE)) +
  scale_y_continuous(limits = c(0, 1)) +
  labs(x = "seed-induced range divided by the true proportion",
       y = "fraction of predictions at least this large") +
  base_theme

figure_main <- p1 / p2 / p3 / p4 +
  plot_layout(heights = c(1, 1, 1.1, 1)) +
  plot_annotation(tag_levels = "A") &
  theme(
    plot.tag = element_text(size = 11, face = "bold", hjust = 0, vjust = 1),
    plot.tag.position = c(0.015, 0.985)
  )

print(figure_main)

print(as.data.frame(delta_rmse_run), digits = 3)
print(as.data.frame(delta_p_run), digits = 3)
print(as.data.frame(truth_inventory))
print(as.data.frame(dropped_counts))
print(as.data.frame(rare_summary), digits = 3)
print(as.data.frame(rare_summary_run), digits = 3)
print(as.data.frame(rare_celltypes), digits = 3)
print(as.data.frame(worst_rare_units), digits = 3)
print(as.data.frame(worst_samples), digits = 3)



saveRDS(figure_main, "calculate_metrics/output/uncertainty_plot.RDS")
 
metrics_tables <- list(
  delta_rmse_run = as.data.frame(delta_rmse_run),
  delta_p_run = as.data.frame(delta_p_run),
  truth_inventory = as.data.frame(truth_inventory),
  dropped_counts = as.data.frame(dropped_counts),
  rare_summary = as.data.frame(rare_summary),
  rare_summary_run = as.data.frame(rare_summary_run),
  rare_celltypes = as.data.frame(rare_celltypes),
  worst_rare_units = as.data.frame(worst_rare_units),
  worst_samples = as.data.frame(worst_samples)
)
 
dir.create("calculate_metrics/output", recursive = TRUE, showWarnings = FALSE)
saveRDS(metrics_tables, "calculate_metrics/output/metrics_tables.RDS")
