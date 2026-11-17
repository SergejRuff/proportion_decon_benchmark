#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(ggplot2)
  library(dplyr)
  library(tools)
})

quasar_files <- list.files("/home/sergej/Schreibtisch/program/quasar/R/", pattern = "\\.R$", full.names = TRUE)
invisible(lapply(quasar_files, source))
source("/home/sergej/Schreibtisch/program/proportion_decon_benchmark/calculate_metrics/help_met.R")

set.seed(1)

REAL_ROOT <- "/home/sergej/Schreibtisch/program/proportion_decon_benchmark/methods_python/run_meth_realbulk"
GT_DIR <- "/home/sergej/Schreibtisch/program/10_compare_deconvolution_methods/analysis/data_derived/real_bulk_pbmc_8k/bulk/rds_files"
# Output of run_quasar_real_ablation.R copied from the HPC: <setting>/predictions/mean/<dataset>_quasar_mean.tsv
ABLATION_DIR <- Sys.getenv("QUASAR_ABLATION_DIR",
                           file.path(REAL_ROOT, "quasar_no_adapt", "output", "quasar_real_ablation"))
OUT_DIR <- Sys.getenv("QUASAR_HEATMAP_OUT", file.path(REAL_ROOT, "quasar_no_adapt", "output"))
OUT_NAME <- "realbulk_quasar_domain_adaptation_heatmap"

EPSILON <- 1e-12
FIG_DPI <- 300
FIG_WIDTH <- 11
ROW_HEIGHT_IN <- 0.19
TEXT_PT <- 6.3
BASE_PT <- 7.5

DATASET_LABELS <- c(
  gse107011 = "GSE107011\n(Monaco I)",
  gse107572 = "GSE107572",
  gse107990 = "GSE107990\n(Monaco II)",
  gse120502 = "GSE120502",
  gse193141 = "GSE193141",
  gse65133 = "GSE65133",
  sdy67_scaden = "SDY67\n(PBMC1)",
  sdy67 = "SDY67\n(expanded)"
)
DATASET_ORDER <- names(DATASET_LABELS)
MICROARRAY_DATASETS <- c("gse107990", "gse65133")
MICROARRAY_LABEL_COLOUR <- "#5B2182"

CELLTYPE_LABELS <- c(
  bcells = "B cells",
  cd4tcells = "CD4 T",
  cd8tcells = "CD8 T",
  monocytes = "Monocytes",
  nk = "NK",
  unknown = "Unknown"
)

MEAN_KEY <- "mean"
MEAN_GAP <- 0.35

METRICS <- c(pearson = "Pearson r", rmse = "RMSE", jsd = "JSD")
HIGHER_IS_BETTER <- c(pearson = TRUE, rmse = FALSE, jsd = FALSE)

# Rows per dataset: QUASAR with domain adaptation (MixUp + gated alignment) and without.
# The colour of the adapted rows is the change relative to "no adapt."; bold marks the better of the two.
abl <- function(setting) file.path(ABLATION_DIR, setting, "predictions", "mean")
METHOD_SPEC <- list(
  list(label = "QUASAR", adapted = TRUE, dir = abl("both"), pattern = "_quasar_mean\\.tsv$"),
  list(label = "QUASAR (no adapt.)", adapted = FALSE, dir = abl("none"), pattern = "_quasar_mean\\.tsv$")
)
METHOD_LEVELS <- vapply(METHOD_SPEC, `[[`, character(1), "label")
METHOD_ADAPTED <- setNames(vapply(METHOD_SPEC, `[[`, logical(1), "adapted"), METHOD_LEVELS)

read_props <- function(path) {
  df <- utils::read.delim(path, sep = "\t", check.names = FALSE, stringsAsFactors = FALSE)
  rn <- as.character(df[[1]])
  df <- df[, -1, drop = FALSE]
  df <- df[, vapply(df, is.numeric, logical(1)), drop = FALSE]
  m <- as.matrix(df)
  rownames(m) <- rn
  storage.mode(m) <- "double"
  m
}

normalize_celltype_names <- function(nms) {
  tolower(trimws(gsub("\\.", " ", nms)))
}

celltype_metrics <- function(method, dataset, est_path, gt_mat) {
  est <- read_props(est_path)
  colnames(gt_mat) <- normalize_celltype_names(colnames(gt_mat))
  colnames(est) <- normalize_celltype_names(colnames(est))
  ct <- intersect(colnames(gt_mat), colnames(est))
  if (!length(ct)) {
    warning(method, " / ", dataset, ": no shared cell types")
    return(NULL)
  }
  if (!length(intersect(rownames(gt_mat), rownames(est)))) {
    if (nrow(gt_mat) != nrow(est)) {
      warning(method, " / ", dataset, ": sample names do not match")
      return(NULL)
    }
    rownames(est) <- rownames(gt_mat)
  }
  sm <- intersect(rownames(gt_mat), rownames(est))
  split <- split_quasar_metrics(quasar_prop_metrics(est[sm, ct, drop = FALSE], gt_mat[sm, ct, drop = FALSE],
                                                    epsilon = EPSILON))
  metrics <- split$values
  ct_names <- names(metrics$cell_type_rmse)
  data.frame(
    method = method,
    dataset = dataset,
    celltype = c(ct_names, MEAN_KEY),
    pearson = c(as.numeric(metrics$pearson_celltype_cor[ct_names]), split$mean[["pearson_celltype_cor"]]),
    rmse = c(as.numeric(metrics$cell_type_rmse[ct_names]), split$mean[["cell_type_rmse"]]),
    jsd = c(as.numeric(metrics$per_celltype_jsd[ct_names]), split$mean[["per_sample_jsd"]]),
    stringsAsFactors = FALSE
  )
}

gt_files <- list.files(GT_DIR, pattern = "\\.rds$", full.names = TRUE, ignore.case = TRUE)
if (!length(gt_files)) stop("No ground-truth .rds files in: ", GT_DIR)
names(gt_files) <- tolower(tools::file_path_sans_ext(basename(gt_files)))
gt_files <- gt_files[intersect(DATASET_ORDER, names(gt_files))]
gt_list <- lapply(gt_files, function(f) as.matrix(readRDS(f)$ground_truth_proportions))

stats_l <- list()
for (spec in METHOD_SPEC) {
  if (!dir.exists(spec$dir)) {
    message(sprintf("[miss] %s: folder not found: %s", spec$label, spec$dir))
    next
  }
  files <- list.files(spec$dir, pattern = spec$pattern, full.names = TRUE)
  file_datasets <- tolower(sub(spec$pattern, "", basename(files)))
  for (ds in names(gt_list)) {
    hit <- files[file_datasets == ds]
    if (length(hit) != 1L) {
      message(sprintf("[miss] %s: %d file(s) for %s", spec$label, length(hit), ds))
      next
    }
    res <- celltype_metrics(spec$label, ds, hit, gt_list[[ds]])
    if (!is.null(res)) stats_l[[length(stats_l) + 1L]] <- res
  }
}
if (!length(stats_l)) stop("No QUASAR predictions found under ", ABLATION_DIR)
missing_arms <- setdiff(METHOD_LEVELS, unique(vapply(stats_l, function(x) x$method[1], character(1))))
if (length(missing_arms)) stop("No predictions for: ", paste(missing_arms, collapse = ", "), " (check ", ABLATION_DIR, ")")
ct_stats <- do.call(rbind, stats_l)

long <- do.call(rbind, lapply(names(METRICS), function(m) {
  data.frame(ct_stats[, c("method", "dataset", "celltype")], metric = m, value = ct_stats[[m]],
             stringsAsFactors = FALSE)
}))

long <- long |>
  dplyr::group_by(dataset, celltype, metric) |>
  dplyr::mutate(
    score = ifelse(HIGHER_IS_BETTER[metric], value, -value),
    n_arms = sum(is.finite(score)),
    rank = ifelse(n_arms == length(METHOD_LEVELS), rank(-score, ties.method = "first", na.last = "keep"), NA_integer_)
  ) |>
  dplyr::ungroup()

partner <- long |>
  dplyr::filter(!METHOD_ADAPTED[method]) |>
  dplyr::transmute(dataset, celltype, metric, baseline_score = score)

long <- long |>
  dplyr::mutate(adapted = METHOD_ADAPTED[method]) |>
  dplyr::left_join(partner, by = c("dataset", "celltype", "metric")) |>
  dplyr::mutate(gain = ifelse(adapted, score - baseline_score, NA_real_))

gain_scale <- long |>
  dplyr::filter(adapted, celltype != MEAN_KEY) |>
  dplyr::group_by(metric) |>
  dplyr::summarise(scale = stats::quantile(abs(gain), 0.95, na.rm = TRUE), .groups = "drop") |>
  dplyr::mutate(scale = ifelse(is.finite(scale) & scale > 0, scale, 1))

long <- long |>
  dplyr::left_join(gain_scale, by = "metric") |>
  dplyr::mutate(effect = pmax(-1, pmin(1, gain / scale)))

format_value <- function(x) {
  out <- sprintf("%.3f", x)
  out <- sub("^0\\.", ".", out)
  out <- sub("^-0\\.", "-.", out)
  out[!is.finite(x)] <- "–"
  out
}

cell_types <- setdiff(unique(long$celltype), MEAN_KEY)
ct_levels <- intersect(names(CELLTYPE_LABELS), cell_types)
extra_ct <- setdiff(sort(cell_types), ct_levels)
ct_levels <- c(ct_levels, extra_ct)
ct_display <- c(CELLTYPE_LABELS, setNames(extra_ct, extra_ct))[ct_levels]
x_breaks <- c(seq_along(ct_levels), length(ct_levels) + 1 + MEAN_GAP)
x_labels <- c(unname(ct_display), "Mean")

datasets_present <- intersect(DATASET_ORDER, unique(long$dataset))

plot_df <- long |>
  dplyr::filter(dataset %in% datasets_present) |>
  dplyr::mutate(
    x = ifelse(celltype == MEAN_KEY, length(ct_levels) + 1 + MEAN_GAP, match(celltype, ct_levels)),
    y = factor(method, levels = rev(METHOD_LEVELS)),
    metric_lab = factor(METRICS[metric], levels = unname(METRICS)),
    dataset_lab = factor(unname(DATASET_LABELS[dataset]), levels = unname(DATASET_LABELS[datasets_present])),
    label = format_value(value),
    face = ifelse(!is.na(rank) & rank == 1L, "bold", "plain")
  )

fill_df <- tidyr::expand_grid(
  dataset = datasets_present, method = METHOD_LEVELS, celltype = c(ct_levels, MEAN_KEY), metric = names(METRICS)
) |>
  dplyr::anti_join(plot_df, by = c("dataset", "method", "celltype", "metric")) |>
  dplyr::mutate(
    x = ifelse(celltype == MEAN_KEY, length(ct_levels) + 1 + MEAN_GAP, match(celltype, ct_levels)),
    y = factor(method, levels = rev(METHOD_LEVELS)),
    metric_lab = factor(METRICS[metric], levels = unname(METRICS)),
    dataset_lab = factor(unname(DATASET_LABELS[dataset]), levels = unname(DATASET_LABELS[datasets_present])),
    effect = NA_real_, label = "–", face = "plain"
  )
plot_df <- dplyr::bind_rows(plot_df, fill_df)

text_size <- TEXT_PT / ggplot2::.pt

p <- ggplot2::ggplot(plot_df, ggplot2::aes(x = x, y = y)) +
  ggplot2::geom_tile(ggplot2::aes(fill = effect), colour = "white", linewidth = 0.35) +
  ggplot2::geom_vline(xintercept = length(ct_levels) + 0.5 + MEAN_GAP / 2, colour = "grey45", linewidth = 0.4) +
  ggplot2::geom_text(ggplot2::aes(label = label, fontface = face), size = text_size, colour = "black") +
  ggplot2::scale_fill_gradient2(
    low = "#D6604D", mid = "white", high = "#4393C3", midpoint = 0, limits = c(-1, 1),
    na.value = "grey93", breaks = c(-1, 0, 1), labels = c("worse", "no change", "better"),
    name = "Change vs. no domain adaptation",
    guide = ggplot2::guide_colourbar(title.position = "top", title.hjust = 0.5,
                                     barwidth = grid::unit(5, "cm"), barheight = grid::unit(0.3, "cm"))
  ) +
  ggplot2::scale_x_continuous(breaks = x_breaks, labels = x_labels, limits = c(0.5, max(x_breaks) + 0.5),
                              expand = c(0, 0), position = "top") +
  ggplot2::scale_y_discrete(expand = c(0, 0)) +
  ggplot2::facet_grid(dataset_lab ~ metric_lab, switch = "y") +
  ggplot2::labs(x = NULL, y = NULL) +
  ggplot2::theme_minimal(base_size = BASE_PT) +
  ggplot2::theme(
    panel.grid = ggplot2::element_blank(),
    panel.spacing.x = grid::unit(0.25, "cm"),
    panel.spacing.y = grid::unit(0.12, "cm"),
    panel.border = ggplot2::element_rect(colour = "grey60", fill = NA, linewidth = 0.3),
    strip.placement = "outside",
    strip.text.x.top = ggplot2::element_text(face = "bold", size = BASE_PT + 1, margin = ggplot2::margin(b = 2)),
    strip.text.y.left = ggplot2::element_text(angle = 0, hjust = 0.5, vjust = 0.5, face = "bold", size = BASE_PT - 0.5,
                                              lineheight = 0.9, margin = ggplot2::margin(l = 3, r = 3)),
    strip.background.y = ggplot2::element_rect(fill = "grey90", colour = NA),
    strip.switch.pad.grid = grid::unit(0.25, "cm"),
    axis.text.x.top = ggplot2::element_text(size = BASE_PT - 0.5, colour = "black", margin = ggplot2::margin(b = 1)),
    axis.text.y = ggplot2::element_text(size = BASE_PT - 0.5, colour = "black"),
    legend.position = "bottom",
    legend.title = ggplot2::element_text(size = BASE_PT),
    legend.text = ggplot2::element_text(size = BASE_PT - 0.5),
    legend.margin = ggplot2::margin(t = -2),
    plot.margin = ggplot2::margin(4, 6, 2, 4)
  )

colour_dataset_labels <- function(grob) {
  if (inherits(grob, "text") || inherits(grob, "titleGrob")) {
    labels <- as.character(grob$label)
    micro <- labels %in% unname(DATASET_LABELS[MICROARRAY_DATASETS])
    if (length(labels) && any(micro)) {
      colours <- if (is.null(grob$gp$col)) "black" else grob$gp$col
      colours <- rep(colours, length.out = length(labels))
      colours[micro] <- MICROARRAY_LABEL_COLOUR
      grob$gp$col <- colours
    }
  }
  if (!is.null(grob$grobs)) grob$grobs <- lapply(grob$grobs, colour_dataset_labels)
  if (!is.null(grob$children)) grob$children <- do.call(grid::gList, lapply(grob$children, colour_dataset_labels))
  grob
}

draw_to <- function(device_open, grob) {
  device_open()
  grid::grid.newpage()
  grid::grid.draw(grob)
  grDevices::dev.off()
}

save_plot <- function(plot, path_no_ext, width, height) {
  grDevices::pdf(file = NULL, width = width, height = height)
  grob <- tryCatch(ggplot2::ggplotGrob(plot), finally = grDevices::dev.off())
  grob <- colour_dataset_labels(grob)
  pdf_device <- if (isTRUE(capabilities("cairo"))) grDevices::cairo_pdf else grDevices::pdf
  draw_to(function() pdf_device(paste0(path_no_ext, ".pdf"), width = width, height = height), grob)
  if (requireNamespace("ragg", quietly = TRUE)) {
    draw_to(function() ragg::agg_png(paste0(path_no_ext, ".png"), width = width, height = height, units = "in",
                                     res = FIG_DPI, background = "white"), grob)
    draw_to(function() ragg::agg_tiff(paste0(path_no_ext, ".tiff"), width = width, height = height, units = "in",
                                      res = FIG_DPI, compression = "lzw", background = "white"), grob)
  } else {
    draw_to(function() grDevices::png(paste0(path_no_ext, ".png"), width = width, height = height, units = "in",
                                      res = FIG_DPI, type = "cairo"), grob)
    draw_to(function() grDevices::tiff(paste0(path_no_ext, ".tiff"), width = width, height = height, units = "in",
                                       res = FIG_DPI, compression = "lzw", type = "cairo"), grob)
  }
  message("[DONE] ", path_no_ext, ".{pdf,png,tiff}")
}

fig_height <- 1.1 + length(datasets_present) * (length(METHOD_LEVELS) * ROW_HEIGHT_IN + 0.12)

dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)
save_plot(p, file.path(OUT_DIR, OUT_NAME), FIG_WIDTH, fig_height)

export <- long |>
  dplyr::select(dataset, method, celltype, metric, value, rank, gain) |>
  dplyr::arrange(factor(dataset, levels = DATASET_ORDER), factor(metric, levels = names(METRICS)),
                 celltype, factor(method, levels = METHOD_LEVELS))
utils::write.csv(export, file.path(OUT_DIR, paste0(OUT_NAME, "_values.csv")), row.names = FALSE)

win_table <- long |>
  dplyr::filter(adapted, celltype != MEAN_KEY, is.finite(gain)) |>
  dplyr::group_by(method, metric = METRICS[metric]) |>
  dplyr::summarise(better = sum(gain > 0), worse = sum(gain < 0), same = sum(gain == 0), .groups = "drop")
print(as.data.frame(win_table), row.names = FALSE)

mean_table <- long |>
  dplyr::filter(celltype == MEAN_KEY) |>
  dplyr::select(dataset, method, metric, value, rank) |>
  tidyr::pivot_wider(names_from = metric, values_from = c(value, rank)) |>
  dplyr::arrange(factor(dataset, levels = DATASET_ORDER), factor(method, levels = METHOD_LEVELS))
utils::write.csv(mean_table, file.path(OUT_DIR, paste0(OUT_NAME, "_mean_over_celltypes.csv")), row.names = FALSE)
print(as.data.frame(mean_table), digits = 3, row.names = FALSE)
