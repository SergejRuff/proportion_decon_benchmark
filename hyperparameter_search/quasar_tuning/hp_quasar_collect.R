options(stringsAsFactors = FALSE, warn = 1)

PROJ <- "/mnt/ceph-hdd/cold/nhr_ni_starter_26854/bulk_deconvolution"
OUT_ROOT <- Sys.getenv("HP_OUT_ROOT", file.path(PROJ, "output", "quasar_hyperparameter_tuning_dropout"))
RESULT_DIR <- file.path(OUT_ROOT, "results")
CELLTYPE_DIR <- file.path(OUT_ROOT, "per_celltype")
METRIC_DIR <- file.path(OUT_ROOT, "metrics")
FAILED_DIR <- file.path(OUT_ROOT, "failed")
FIGURE_DIR <- file.path(OUT_ROOT, "figures")
dir.create(FIGURE_DIR, recursive = TRUE, showWarnings = FALSE)

read_all <- function(dir) {
  files <- list.files(dir, pattern = "^config_[0-9]+\\.tsv$", full.names = TRUE)
  if (!length(files)) return(NULL)
  do.call(rbind, lapply(files, read.delim, check.names = FALSE))
}

grid <- read.delim(file.path(OUT_ROOT, "hyperparameter_grid.tsv"), check.names = FALSE)
run_info <- if (file.exists(file.path(OUT_ROOT, "run_info.rds"))) readRDS(file.path(OUT_ROOT, "run_info.rds")) else NULL
search_file <- file.path(OUT_ROOT, "random_search_configs.tsv")
if (!file.exists(search_file)) stop("No random_search_configs.tsv in ", OUT_ROOT, "; run the tuning first.")
search <- read.delim(search_file, check.names = FALSE)
search_info <- if (file.exists(file.path(OUT_ROOT, "random_search_info.rds"))) readRDS(file.path(OUT_ROOT, "random_search_info.rds")) else NULL
default_id <- search$config_id[as.logical(search$is_default)]

results <- read_all(RESULT_DIR)
if (is.null(results)) stop("No finished configurations in ", RESULT_DIR)
n_outside <- sum(!results$config_id %in% search$config_id)
results <- results[results$config_id %in% search$config_id, ]
if (!nrow(results)) stop("None of the random-search configurations has finished yet.")
results$is_default <- results$config_id %in% default_id

results <- results[order(results$rmse, -results$pearson, results$jsd), ]
results$rank_rmse <- rank(results$rmse, ties.method = "min")
results$rank_pearson <- rank(-results$pearson, ties.method = "min")
results$rank_jsd <- rank(results$jsd, ties.method = "min")
results$mean_rank <- rowMeans(results[, c("rank_rmse", "rank_pearson", "rank_jsd")])
best <- results[1, ]

per_ct <- read_all(CELLTYPE_DIR)
if (!is.null(per_ct)) per_ct <- per_ct[per_ct$config_id %in% search$config_id, ]
if (!is.null(per_ct)) {
  per_ct <- merge(grid[, c("config_id", "consistency_weight", "alignment_weight", "lr", "batch_size", "dropout")], per_ct, by = "config_id")
}

metric_files <- file.path(METRIC_DIR, sprintf("config_%04d_metrics.rds", search$config_id))
metric_files <- metric_files[file.exists(metric_files)]
per_sample_jsd <- if (length(metric_files)) {
  do.call(rbind, lapply(metric_files, function(f) {
    m <- readRDS(f)
    v <- m$per_sample_jsd
    v <- v[names(v) != "mean"]
    data.frame(config_id = m$config$config_id, sample = names(v), jsd = unname(v))
  }))
} else NULL

hyperparameters <- c(consistency_weight = "Consistency weight", alignment_weight = "Alignment weight", lr = "Learning rate",
                     batch_size = "Batch size", dropout = "Dropout")

value_levels <- function(h) {
  switch(h,
    consistency_weight = unique(grid$consistency_weight[order(grid$consistency_index)]),
    alignment_weight = as.character(sort(unique(grid$alignment_weight))),
    lr = as.character(sort(unique(grid$lr), decreasing = TRUE)),
    batch_size = as.character(sort(unique(grid$batch_size))),
    dropout = unique(grid$dropout[order(grid$dropout_index)]))
}

marginal <- do.call(rbind, lapply(names(hyperparameters), function(h) {
  do.call(rbind, lapply(value_levels(h), function(v) {
    r <- results[as.character(results[[h]]) == v, ]
    if (!nrow(r)) return(NULL)
    data.frame(hyperparameter = h, value = v, n_configs = nrow(r),
               mean_rmse = mean(r$rmse, na.rm = TRUE), median_rmse = stats::median(r$rmse, na.rm = TRUE), best_rmse = min(r$rmse, na.rm = TRUE),
               mean_pearson = mean(r$pearson, na.rm = TRUE), best_pearson = max(r$pearson, na.rm = TRUE),
               mean_jsd = mean(r$jsd, na.rm = TRUE), best_jsd = min(r$jsd, na.rm = TRUE))
  }))
}))

write.table(results, file.path(OUT_ROOT, "tuning_results_all.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
write.table(marginal, file.path(OUT_ROOT, "tuning_results_by_hyperparameter.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
if (!is.null(per_ct)) {
  write.table(per_ct, file.path(OUT_ROOT, "tuning_results_per_celltype.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
}

failed <- sub("\\.txt$", "", list.files(FAILED_DIR, pattern = "\\.txt$"))
failed <- failed[failed %in% sprintf("config_%04d", search$config_id)]
saveRDS(list(
  grid = grid,
  random_search = search,
  random_search_info = search_info,
  results = results,
  best = best,
  per_celltype = per_ct,
  per_sample_jsd = per_sample_jsd,
  by_hyperparameter = marginal,
  failed = failed,
  run_info = run_info,
  created = format(Sys.time())
), file.path(OUT_ROOT, "tuning_results.rds"))

message("Finished random-search configurations: ", nrow(results), " of ", nrow(search),
        " (drawn from a grid of ", nrow(grid), "; ", n_outside, " other finished configurations ignored)")
default_row <- results[results$is_default, ]
if (nrow(default_row)) {
  message(sprintf("QUASAR default (config %d): rank %d of %d | RMSE %.4f | Pearson %.4f | JSD %.4f",
                  default_row$config_id, which(results$is_default), nrow(results),
                  default_row$rmse, default_row$pearson, default_row$jsd))
} else {
  message("QUASAR default (config ", default_id, ") has not finished yet.")
}
message("Failed (see ", FAILED_DIR, "): ", length(failed))
message("Best (lowest RMSE): config ", best$config_id, " | consistency weight ", best$consistency_weight, " | alignment weight ", best$alignment_weight,
        " | lr ", format(best$lr), " | batch ", best$batch_size, " | dropout ", best$dropout,
        sprintf(" | RMSE %.4f | Pearson %.4f | JSD %.4f", best$rmse, best$pearson, best$jsd))

needed <- c("ggplot2", "patchwork")
missing_pkgs <- needed[!vapply(needed, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing_pkgs)) {
  message("Figure skipped: missing package(s) ", paste(missing_pkgs, collapse = ", "),
          ". Copy ", OUT_ROOT, " and run this script locally with HP_OUT_ROOT=<copy>.")
  quit(save = "no", status = 0)
}

library(ggplot2)

base_size <- 15
best_colour <- "#C0392B"
num <- function(x, d = 3) formatC(x, format = "f", digits = d)
lr_label <- function(x) formatC(as.numeric(x), format = "g")

panel_theme <- theme_bw(base_size = base_size) +
  theme(panel.grid.minor = element_blank(),
        axis.text = element_text(colour = "black", size = base_size - 3),
        legend.title = element_text(size = base_size - 2),
        legend.text = element_text(size = base_size - 4))

zoom_upper <- function(x) {
  q <- stats::quantile(x, 0.95, na.rm = TRUE)
  lo <- min(x, na.rm = TRUE)
  q + 0.08 * (q - lo)
}
zoom_lower <- function(x) {
  q <- stats::quantile(x, 0.05, na.rm = TRUE)
  hi <- max(x, na.rm = TRUE)
  q - 0.08 * (hi - q)
}
x_lim <- c(min(results$rmse) - 0.04 * (zoom_upper(results$rmse) - min(results$rmse)), zoom_upper(results$rmse))
y_lim <- c(zoom_lower(results$pearson), max(results$pearson) + 0.04 * (max(results$pearson) - zoom_lower(results$pearson)))

best_label <- sprintf("Best configuration\nConsistency weight %s | Alignment weight %s\nLearning rate %s | Batch size %d | Dropout %s\nRMSE %s | Pearson r %s | JSD %s",
                      best$consistency_weight, best$alignment_weight, lr_label(best$lr), as.integer(best$batch_size),
                      best$dropout, num(best$rmse), num(best$pearson), num(best$jsd))

p_scatter <- ggplot(results, aes(x = rmse, y = pearson)) +
  geom_point(aes(colour = jsd), size = 1.8, alpha = 0.75) +
  geom_point(data = best, shape = 23, size = 5.5, stroke = 1.4, colour = "black", fill = best_colour) +
  annotate("label", x = Inf, y = Inf,
           label = best_label, hjust = 1, vjust = 1, size = 0.75 * base_size / 3.2, fill = "white",
           lineheight = 1.05, label.padding = grid::unit(0.75 * 0.7, "lines")) +
  scale_colour_viridis_c(option = "viridis", direction = -1, name = "Mean JSD") +
  coord_cartesian(xlim = x_lim, ylim = y_lim) +
  labs(x = "Mean RMSE (validation, shifted)", y = "Mean Pearson r") +
  panel_theme +
  theme(legend.position = "right", legend.key.height = grid::unit(1.4, "lines"))

long <- do.call(rbind, lapply(names(hyperparameters), function(h) {
  data.frame(hyperparameter = hyperparameters[[h]], value = as.character(results[[h]]),
             rmse = results$rmse, is_best = results$config_id == best$config_id)
}))
long$hyperparameter <- factor(long$hyperparameter, levels = unname(hyperparameters))
level_order <- unlist(lapply(names(hyperparameters), function(h) {
  v <- value_levels(h)
  if (h == "lr") lr_label(v) else v
}))
long$value[long$hyperparameter == "Learning rate"] <- lr_label(long$value[long$hyperparameter == "Learning rate"])
long$value <- factor(long$value, levels = unique(level_order))

c_lim <- c(min(results$rmse) - 0.04 * (zoom_upper(results$rmse) - min(results$rmse)), zoom_upper(results$rmse))

p_effects <- ggplot(long, aes(x = value, y = rmse)) +
  geom_boxplot(outlier.shape = NA, fill = "grey92", colour = "grey35", width = 0.65, linewidth = 0.45) +
  geom_point(position = position_jitter(width = 0.18, height = 0, seed = 1), size = 0.7,
             alpha = 0.35, colour = "grey30") +
  geom_point(data = long[long$is_best, ], shape = 23, size = 4, stroke = 1.1, colour = "black",
             fill = best_colour) +
  facet_wrap(~hyperparameter, nrow = 1, scales = "free_x") +
  coord_cartesian(ylim = c_lim) +
  labs(x = NULL, y = "Mean RMSE (validation, shifted)") +
  panel_theme +
  theme(strip.background = element_rect(fill = "grey92", colour = NA),
        strip.text = element_text(face = "bold", size = base_size - 1),
        axis.text.x = element_text(angle = 40, hjust = 1))

top_n <- min(10L, nrow(results))
top <- results[seq_len(top_n), ]
cols <- c("Rank", "Consistency\nweight", "Alignment\nweight", "Learning\nrate", "Batch\nsize", "Dropout", "RMSE", "Pearson r", "JSD")
cells <- data.frame(
  rank = seq_len(top_n),
  consistency = top$consistency_weight,
  alignment = as.character(top$alignment_weight),
  lr = lr_label(top$lr),
  batch = as.character(top$batch_size),
  dropout = top$dropout,
  rmse = num(top$rmse, 4),
  pearson = num(top$pearson, 4),
  jsd = num(top$jsd, 4)
)
col_widths <- c(0.75, 1.55, 1.4, 1.25, 0.95, 1.85, 1.1, 1.2, 1)
x_pos <- cumsum(col_widths) - col_widths / 2
table_long <- do.call(rbind, lapply(seq_along(cols), function(j) {
  data.frame(x = x_pos[j], y = top_n + 1 - seq_len(top_n), label = as.character(cells[[j]]),
             face = ifelse(seq_len(top_n) == 1L, "bold", "plain"))
}))
header <- data.frame(x = x_pos, y = top_n + 1, label = cols)

p_table <- ggplot() +
  geom_text(data = table_long, aes(x = x, y = y, label = label, fontface = face),
            size = base_size / 3.7, colour = "black") +
  geom_text(data = header, aes(x = x, y = y + 0.1, label = label), size = base_size / 3.7,
            fontface = "bold", colour = "black", lineheight = 0.9) +
  geom_hline(yintercept = top_n + 0.55, colour = "grey40", linewidth = 0.5) +
  coord_cartesian(xlim = c(-0.05, sum(col_widths) + 0.05), ylim = c(0.4, top_n + 1.7), expand = FALSE) +
  theme_void(base_size = base_size) +
  theme(plot.margin = margin(6, 12, 6, 12))

dropout_levels <- value_levels("dropout")
dropout_colours <- setNames(c("grey35", "#0072B2", "#D55E00")[seq_along(dropout_levels)], dropout_levels)
others <- setdiff(names(hyperparameters), "dropout")

interaction <- do.call(rbind, lapply(others, function(h) {
  levels_h <- value_levels(h)
  do.call(rbind, lapply(levels_h, function(v) {
    do.call(rbind, lapply(dropout_levels, function(d) {
      r <- results[as.character(results[[h]]) == v & results$dropout == d, ]
      if (!nrow(r) || all(is.na(r$rmse))) return(NULL)
      data.frame(hyperparameter = hyperparameters[[h]], value = if (h == "lr") lr_label(v) else v,
                 dropout = d, best_rmse = min(r$rmse, na.rm = TRUE))
    }))
  }))
}))
interaction$hyperparameter <- factor(interaction$hyperparameter, levels = unname(hyperparameters[others]))
interaction$value <- factor(interaction$value, levels = unique(level_order))
interaction$dropout <- factor(interaction$dropout, levels = dropout_levels)

p_interaction <- ggplot(interaction, aes(x = value, y = best_rmse, colour = dropout, group = dropout)) +
  geom_line(linewidth = 0.8, alpha = 0.9) +
  geom_point(size = 2.4) +
  facet_wrap(~hyperparameter, nrow = 1, scales = "free_x") +
  scale_colour_manual(values = dropout_colours, name = "Dropout") +
  labs(x = NULL, y = "Best RMSE (validation, shifted)") +
  panel_theme +
  theme(strip.background = element_rect(fill = "grey92", colour = NA),
        strip.text = element_text(face = "bold", size = base_size - 1),
        axis.text.x = element_text(angle = 40, hjust = 1),
        legend.position = "right")

figure <- patchwork::wrap_plots(A = p_scatter, C = p_table, B = p_effects, D = p_interaction,
                                design = "AC\nBB\nDD", widths = c(1.05, 1.1), heights = c(1, 0.85, 0.85)) +
  patchwork::plot_annotation(tag_levels = list(c("A", "C", "B", "D"))) &
  theme(plot.tag = element_text(face = "bold", size = base_size + 3))

save_figure <- function(plot, name, width, height) {
  base <- file.path(FIGURE_DIR, name)
  saveRDS(plot, paste0(base, ".rds"))
  pdf_device <- if (capabilities("cairo")) grDevices::cairo_pdf else grDevices::pdf
  ggsave(paste0(base, ".pdf"), plot, width = width, height = height, device = pdf_device, bg = "white")
  ggsave(paste0(base, ".png"), plot, width = width, height = height, dpi = 300, bg = "white")
  ggsave(paste0(base, ".tiff"), plot, width = width, height = height, dpi = 300, compression = "lzw", bg = "white")
  message("Figure written: ", base, ".{pdf,png,tiff,rds}")
}

save_figure(figure, "quasar_hyperparameter_tuning", width = 20, height = 18)
message("\nWritten: tuning_results.rds, tuning_results_all.tsv, tuning_results_per_celltype.tsv, ",
        "tuning_results_by_hyperparameter.tsv in ", OUT_ROOT)
