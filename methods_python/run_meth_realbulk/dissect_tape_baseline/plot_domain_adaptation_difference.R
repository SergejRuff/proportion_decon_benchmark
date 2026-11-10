#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(ggplot2)
  library(dplyr)
  library(patchwork)
  library(tools)
})

quasar_files <- list.files("/home/sergej/Schreibtisch/program/quasar/R/", pattern = "\\.R$", full.names = TRUE)
invisible(lapply(quasar_files, source))
source("/home/sergej/Schreibtisch/program/proportion_decon_benchmark/calculate_metrics/help_met.R")

set.seed(1)

REAL_ROOT <- "/home/sergej/Schreibtisch/program/proportion_decon_benchmark/methods_python/run_meth_realbulk"
GT_DIR <- "/home/sergej/Schreibtisch/program/10_compare_deconvolution_methods/analysis/data_derived/real_bulk_pbmc_8k/bulk/rds_files"
OUT_DIR <- file.path(REAL_ROOT, "dissect_tape_baseline", "output")
OUT_NAME <- "realbulk_domain_adaptation_difference_from_truth"

EPSILON <- 1e-12
FIG_DPI <- 300
DIFF_NCOL <- 2L
DIFF_LIMITS <- c(-1, 1)

DATASET_LABELS <- c(
  gse107011 = "GSE107011 (Monaco I)",
  gse107572 = "GSE107572",
  gse107990 = "GSE107990 (Monaco II)",
  gse120502 = "GSE120502",
  gse193141 = "GSE193141",
  gse65133 = "GSE65133",
  sdy67_scaden = "SDY67 (PBMC1)",
  sdy67 = "SDY67 (expanded)"
)
DATASET_ORDER <- names(DATASET_LABELS)
MICROARRAY_DATASETS <- c("gse107990", "gse65133")
MICROARRAY_LABEL_COLOUR <- "#5B2182"

dataset_label <- function(x) {
  labels <- unname(DATASET_LABELS[tolower(as.character(x))])
  missing <- is.na(labels)
  labels[missing] <- as.character(x)[missing]
  labels
}

shade <- function(colour, amount = 0.45) {
  rgb_val <- grDevices::col2rgb(colour) / 255
  grDevices::rgb(t(rgb_val * (1 - amount)))
}

METHOD_SPEC <- list(
  list(label = "DISSECT", dir = file.path(REAL_ROOT, "output", "dissect"),
       pattern = "_dissect_realdata_proportions\\.txt$", colour = "#66CCEE"),
  list(label = "DISSECT (no adaptation)", dir = file.path(OUT_DIR, "dissect_baseline"),
       pattern = "_dissect_baseline_proportions\\.txt$", colour = shade("#66CCEE")),
  list(label = "OmicsTweezer", dir = file.path(REAL_ROOT, "output", "omicstweezer"),
       pattern = "_omicstweezer_realdata_proportions\\.tsv$", colour = "#CCBB44"),
  list(label = "OmicsTweezer (no adaptation)", dir = file.path(REAL_ROOT, "omics_ot_influence", "output", "ot0"),
       pattern = "_omicstweezer_ot0_proportions\\.tsv$", colour = shade("#CCBB44")),
  list(label = "TAPE (overall)", dir = file.path(REAL_ROOT, "output", "tape_overall"),
       pattern = "_realdata_overall_adapted_proportions\\.tsv$", colour = "#AA3377"),
  list(label = "TAPE (overall, no adaptation)", dir = file.path(OUT_DIR, "tape_baseline"),
       pattern = "_realdata_overall_no_adaptation_proportions\\.tsv$", colour = shade("#AA3377"))
)

METHOD_LEVELS <- vapply(METHOD_SPEC, `[[`, character(1), "label")
PAL <- setNames(vapply(METHOD_SPEC, `[[`, character(1), "colour"), METHOD_LEVELS)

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

evaluate_one <- function(method, dataset, est_path, gt_mat) {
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
  G <- gt_mat[sm, ct, drop = FALSE]
  P <- est[sm, ct, drop = FALSE]
  metrics <- split_quasar_metrics(quasar_prop_metrics(P, G, epsilon = EPSILON))$values
  ct_names <- names(metrics$cell_type_rmse)
  ct_stats <- data.frame(
    method = method,
    dataset = dataset,
    celltype = ct_names,
    rmse = as.numeric(metrics$cell_type_rmse[ct_names]),
    pearson = as.numeric(metrics$pearson_celltype_cor[ct_names]),
    jsd = if (!is.null(metrics$per_celltype_jsd)) as.numeric(metrics$per_celltype_jsd[ct_names]) else NA_real_,
    stringsAsFactors = FALSE
  )
  per_ct <- data.frame(
    method = method,
    dataset = dataset,
    celltype = rep(ct, each = nrow(P)),
    sample = rep(sm, times = length(ct)),
    truth = as.vector(G),
    estimate = as.vector(P),
    stringsAsFactors = FALSE
  )
  per_ct$difference <- per_ct$estimate - per_ct$truth
  list(per_ct = per_ct, ct_stats = ct_stats)
}

gt_files <- list.files(GT_DIR, pattern = "\\.rds$", full.names = TRUE, ignore.case = TRUE)
if (!length(gt_files)) stop("No ground-truth .rds files in: ", GT_DIR)
names(gt_files) <- tolower(tools::file_path_sans_ext(basename(gt_files)))
gt_files <- gt_files[intersect(DATASET_ORDER, names(gt_files))]
gt_list <- lapply(gt_files, function(f) as.matrix(readRDS(f)$ground_truth_proportions))

perct_l <- list()
ctstats_l <- list()

for (spec in METHOD_SPEC) {
  if (!dir.exists(spec$dir)) stop(spec$label, ": folder not found: ", spec$dir)
  files <- list.files(spec$dir, pattern = spec$pattern, full.names = TRUE)
  file_datasets <- tolower(sub(spec$pattern, "", basename(files)))
  for (ds in names(gt_list)) {
    hit <- files[file_datasets == ds]
    if (length(hit) != 1L) {
      message(sprintf("[miss] %s: %d file(s) for %s", spec$label, length(hit), ds))
      next
    }
    res <- evaluate_one(spec$label, ds, hit, gt_list[[ds]])
    if (is.null(res)) next
    perct_l[[length(perct_l) + 1L]] <- res$per_ct
    ctstats_l[[length(ctstats_l) + 1L]] <- res$ct_stats
  }
  message(sprintf("[INFO] %s: %d dataset(s)", spec$label,
                  sum(vapply(ctstats_l, function(x) x$method[1] == spec$label, logical(1)))))
}

per_ct <- do.call(rbind, perct_l)
ct_stats <- do.call(rbind, ctstats_l)
per_ct$method <- factor(per_ct$method, levels = METHOD_LEVELS)
ct_stats$method <- factor(ct_stats$method, levels = METHOD_LEVELS)

dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)
utils::write.csv(ct_stats, file.path(OUT_DIR, paste0(OUT_NAME, "_per_celltype_metrics.csv")), row.names = FALSE)
utils::write.csv(per_ct, file.path(OUT_DIR, paste0(OUT_NAME, "_per_sample_differences.csv")), row.names = FALSE)

rank_emphasis <- function(value, celltype, higher) {
  rank <- rep(0L, length(value))
  for (ct in unique(celltype)) {
    k <- which(celltype == ct & is.finite(value))
    if (!length(k)) next
    ord <- k[order(value[k], decreasing = higher)]
    rank[ord[1]] <- 1L
    if (length(ord) >= 2L) rank[ord[2]] <- 2L
  }
  rank
}

difference_panel <- function(d, s, dataset_id, show_row_labels = TRUE, show_x_axis = TRUE) {
  ct_levels <- sort(unique(d$celltype))
  d$celltype <- factor(d$celltype, levels = ct_levels)
  s$celltype <- factor(s$celltype, levels = ct_levels)
  lev <- rev(intersect(METHOD_LEVELS, as.character(unique(d$method))))
  d$method <- factor(as.character(d$method), levels = lev)
  s$method <- factor(as.character(s$method), levels = lev)

  rng <- d |>
    dplyr::group_by(celltype, method) |>
    dplyr::summarise(lo = min(difference, na.rm = TRUE), hi = max(difference, na.rm = TRUE), .groups = "drop")

  p_dots <- ggplot2::ggplot(d, ggplot2::aes(x = difference, y = method)) +
    ggplot2::geom_vline(xintercept = 0, colour = "grey40", linetype = 2, linewidth = 0.4) +
    ggplot2::geom_segment(data = rng, ggplot2::aes(x = lo, xend = hi, y = method, yend = method, colour = method),
                          linewidth = 0.7, inherit.aes = FALSE) +
    ggplot2::geom_point(ggplot2::aes(colour = method), size = 1.0, alpha = 0.55,
                        position = ggplot2::position_jitter(height = 0.18, width = 0, seed = 1)) +
    ggplot2::scale_colour_manual(values = PAL, drop = FALSE, guide = "none") +
    ggplot2::scale_x_continuous(limits = DIFF_LIMITS, breaks = seq(DIFF_LIMITS[1], DIFF_LIMITS[2], by = 0.1)) +
    ggplot2::facet_grid(celltype ~ ., switch = "y") +
    ggplot2::labs(x = "Difference from true proportion", y = NULL, title = dataset_label(dataset_id)) +
    ggplot2::theme_bw(base_size = 14) +
    ggplot2::theme(
      panel.grid.minor = ggplot2::element_blank(),
      panel.grid.major.y = ggplot2::element_blank(),
      strip.background = ggplot2::element_rect(fill = "grey92", colour = NA),
      strip.placement = "outside",
      strip.switch.pad.grid = grid::unit(0.35, "cm"),
      plot.title = ggplot2::element_text(face = "plain", hjust = 0.5, size = 15)
    )

  if (show_row_labels) {
    p_dots <- p_dots + ggplot2::theme(
      strip.text.y.left = ggplot2::element_text(angle = 0, face = "bold", size = 11, hjust = 1),
      axis.text.y = ggplot2::element_text(size = 11)
    )
  } else {
    p_dots <- p_dots + ggplot2::theme(
      strip.text.y.left = ggplot2::element_blank(),
      axis.text.y = ggplot2::element_blank(),
      axis.ticks.y = ggplot2::element_blank()
    )
  }

  if (!show_x_axis) {
    p_dots <- p_dots + ggplot2::labs(x = NULL) +
      ggplot2::theme(axis.text.x = ggplot2::element_blank(), axis.ticks.x = ggplot2::element_blank())
  }

  has_jsd <- any(is.finite(s$jsd))
  cols <- if (has_jsd) c("pearson", "rmse", "jsd") else c("pearson", "rmse")
  heads <- if (has_jsd) c("r", "RMSE", "JSD") else c("r", "RMSE")
  higher_is_better <- c(pearson = TRUE, rmse = FALSE, jsd = FALSE)

  txt <- do.call(rbind, lapply(seq_along(cols), function(i) {
    v <- s[[cols[i]]]
    rank <- rank_emphasis(v, as.character(s$celltype), higher_is_better[[cols[i]]])
    data.frame(
      celltype = s$celltype,
      method = s$method,
      x = i,
      label = ifelse(is.finite(v), sprintf("%.3f", v), ""),
      fontface = ifelse(rank == 1L, 2L, 1L),
      underline = rank == 2L,
      stringsAsFactors = FALSE
    )
  }))

  ul_half <- 0.23
  underlined <- txt[txt$underline & nzchar(txt$label), , drop = FALSE]

  p_txt <- ggplot2::ggplot(txt, ggplot2::aes(x = x, y = method, label = label)) +
    ggplot2::geom_text(size = 4.7, fontface = txt$fontface) +
    ggplot2::geom_segment(data = underlined,
                          ggplot2::aes(x = x - ul_half, xend = x + ul_half, y = method, yend = method),
                          inherit.aes = FALSE, linewidth = 0.45, colour = "black",
                          position = ggplot2::position_nudge(y = -0.28)) +
    ggplot2::facet_grid(celltype ~ .) +
    ggplot2::scale_x_continuous(breaks = seq_along(cols), labels = heads,
                                limits = c(0.5, length(cols) + 0.5), position = "top") +
    ggplot2::labs(x = NULL, y = NULL) +
    ggplot2::theme_bw(base_size = 14) +
    ggplot2::theme(
      panel.grid = ggplot2::element_blank(),
      panel.border = ggplot2::element_rect(colour = "grey70", fill = NA),
      strip.background = ggplot2::element_blank(),
      strip.text = ggplot2::element_blank(),
      axis.text.y = ggplot2::element_blank(),
      axis.ticks = ggplot2::element_blank(),
      axis.text.x.top = ggplot2::element_text(face = "bold", size = 13),
      plot.title = ggplot2::element_blank()
    )

  p_dots + p_txt + patchwork::plot_layout(widths = c(3, 1))
}

colour_dataset_labels <- function(grob) {
  if (inherits(grob, "text")) {
    labels <- as.character(grob$label)
    micro <- labels %in% dataset_label(MICROARRAY_DATASETS)
    if (any(micro)) {
      colours <- if (is.null(grob$gp$col)) "black" else grob$gp$col
      colours <- rep(colours, length.out = length(labels))
      colours[micro] <- MICROARRAY_LABEL_COLOUR
      grob$gp$col <- colours
      fonts <- if (is.null(grob$gp$font)) 1L else grob$gp$font
      fonts <- rep(fonts, length.out = length(labels))
      fonts[micro] <- 2L
      grob$gp$font <- fonts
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
  grob <- tryCatch(patchwork::patchworkGrob(plot), finally = grDevices::dev.off())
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

diff_datasets <- intersect(DATASET_ORDER, unique(per_ct$dataset))
n_rows_grid <- ceiling(length(diff_datasets) / DIFF_NCOL)
n_ct_all <- length(unique(per_ct$celltype))
panel_h <- max(5, 0.30 * n_ct_all * length(METHOD_LEVELS) + 1.2)

panels <- list()
for (i in seq_along(diff_datasets)) {
  ds <- diff_datasets[i]
  pos <- i - 1L
  panels[[ds]] <- difference_panel(
    per_ct[per_ct$dataset == ds, ],
    ct_stats[ct_stats$dataset == ds, ],
    ds,
    show_row_labels = (pos %% DIFF_NCOL) == 0L,
    show_x_axis = ((pos %/% DIFF_NCOL) + 1L) == n_rows_grid
  )
}

diff_fig <- patchwork::wrap_plots(panels, ncol = DIFF_NCOL)
save_plot(diff_fig, file.path(OUT_DIR, OUT_NAME), 12 * DIFF_NCOL, n_rows_grid * panel_h + 1)

summary_tab <- ct_stats |>
  dplyr::group_by(dataset, method) |>
  dplyr::summarise(rmse = mean(rmse, na.rm = TRUE), pearson = mean(pearson, na.rm = TRUE),
                   jsd = mean(jsd, na.rm = TRUE), .groups = "drop") |>
  dplyr::arrange(factor(dataset, levels = DATASET_ORDER), method)
utils::write.csv(summary_tab, file.path(OUT_DIR, paste0(OUT_NAME, "_mean_over_celltypes.csv")), row.names = FALSE)
print(as.data.frame(summary_tab), digits = 3, row.names = FALSE)
