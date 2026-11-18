#!/usr/bin/env Rscript
rm(list = ls())



library(openxlsx)
library(dplyr)
library(tidyr)
library(ggplot2)
library(stringr)
library(forcats)
library(gt)
library(tools)

quasar <- list.files("/home/sergej/Schreibtisch/program/quasar/R/", full.names = TRUE)
lapply(quasar, source)
source(
  '/home/sergej/Schreibtisch/program/proportion_decon_benchmark/calculate_metrics/help_met.R')

date_str <- format(Sys.Date(), "%d%b%Y")

pretty_method <- function(x) {
  method_display_name(.std_names(x))
}

date_str <- format(Sys.Date(), "%d%b%Y")

PRED_ROOT <- "/home/sergej/Schreibtisch/program/proportion_decon_benchmark/methods_python/covid_healthy_mismatch/output"

GT_DIR <- '/home/sergej/Schreibtisch/program/10_compare_deconvolution_methods/analysis/data_derived/covid_immune_atlas/pseudo_bulk_all/'

OUT_ROOT <- "/home/sergej/Schreibtisch/program/proportion_decon_benchmark/methods_python/covid_healthy_mismatch/output/combined_matrix"


DATASET_NAME <- "covid"

ensure_dir(OUT_ROOT)

PER_METHOD_DIR <- file.path(OUT_ROOT, paste0("per_method_", date_str))
ensure_dir(PER_METHOD_DIR)

PLOT_DIR <- file.path(OUT_ROOT, paste0(DATASET_NAME, "_plots_", date_str))
ensure_dir(PLOT_DIR)

# Points kept per run for the scatter grid. The annotated statistics are taken
# from every sample, so this only thins the plotted cloud.
SCATTER_MAX_PER_RUN <- 150L

SCATTER_POINT_SIZE <- 0.35
SCATTER_POINT_ALPHA <- 0.25

set.seed(1)

# Names are written so that lowercasing and title-casing round-trip to the same
# label, so no method can appear twice in the figures.
METHOD_SPEC <- list(
  Quasar         = list(dir = "quasar/mean",          pattern = "_quasar_mean\\.tsv$|\\.rds$"),
  # QUASAR without domain adaptation (quasar_mismatch_noadapt.R); shown as "QUASAR (no adapt.)"
  # right after QUASAR. Skipped with a message while the folder does not exist.
  Quasar_noadapt = list(dir = "quasar_noadapt/mean",  pattern = "_quasar_mean\\.tsv$"),
  Bayesprism     = list(dir = "bayesprism",      pattern = "_bayesprism\\.tsv$"),
  Dissect        = list(dir = "dissect",         pattern = "_dissect_fractions\\.txt$"),
  Mead           = list(dir = "mead/mean",       pattern = "_mead_mean\\.tsv$"),
  Music          = list(dir = "music",           pattern = "_music\\.tsv$"),
  Omicstweezer   = list(dir = "omicstweezer",    pattern = "_omicstweezer_covid_mismatch_proportions\\.tsv$"),
  Rnasieve       = list(dir = "rna_sieve/mean",  pattern = "_rnasieve_covid_mismatch_proportions\\.tsv$"),
  Scaden         = list(dir = "scaden",          pattern = "_scaden_covid_mismatch_predictions\\.txt$"),
  Tape_overall   = list(dir = "tape_overall",    pattern = "_overall_adapted_proportions\\.tsv$"),
  Tape_persample = list(dir = "tape_persample", pattern = "_per_sample_adapted_proportions\\.tsv$")
)

stopifnot(!anyDuplicated(pretty_method(names(METHOD_SPEC))))

# ---------------------------------------------------------------------------
# Readers
# ---------------------------------------------------------------------------

read_props_any <- function(path) {
  ext <- tolower(tools::file_ext(path))

  if (ext == "rds") {
    obj <- readRDS(path)

    if (is.list(obj) && "cell_proportions" %in% names(obj)) {
      return(as.matrix(obj$cell_proportions))
    }
    if (is.list(obj) && "ground_truth_proportions" %in% names(obj)) {
      return(as.matrix(obj$ground_truth_proportions))
    }
    if (isS4(obj) && "posterior.theta_f" %in% slotNames(obj)) {
      return(as.matrix(obj@posterior.theta_f@theta))
    }
    if (is.matrix(obj) || is.data.frame(obj)) {
      return(as.matrix(obj))
    }

    stop("RDS format not recognised: ", path)
  }

  if (ext %in% c("tsv", "txt", "csv")) {
    sep <- if (ext == "csv") "," else "\t"

    df <- utils::read.delim(path, sep = sep, check.names = FALSE,
                            stringsAsFactors = FALSE)

    rn <- as.character(df[[1]])
    df <- df[, -1, drop = FALSE]

    keep <- vapply(df, is.numeric, logical(1))
    df <- df[, keep, drop = FALSE]

    m <- as.matrix(df)
    rownames(m) <- rn
    storage.mode(m) <- "double"
    return(m)
  }

  stop("Unsupported file type: ", ext, " (", path, ")")
}

# The run index is the first integer in the file name, so covid_10_music.tsv
# and pseudobulk_run_10_scaden_predictions.txt both resolve to 10. Matching on
# this rather than on sort order avoids run_10 being paired with run_1.
run_id_from_file <- function(paths) {
  base <- basename(paths)
  as.integer(stringr::str_extract(base, "\\d+"))
}

normalize_celltype_names <- function(nms) {
  tolower(trimws(gsub("\\.", " ", nms)))
}

# ---------------------------------------------------------------------------
# Per-method evaluation. Writes the workbook layout that
# evaluate_proportion_estimates produced from RDS input, and additionally
# returns the paired ground-truth / estimate values that drive the scatter grid.
# ---------------------------------------------------------------------------

evaluate_method_dir <- function(method,
                                estimates_dir,
                                pattern,
                                gt_files,
                                gt_ids,
                                output_excel_path,
                                epsilon = 1e-12) {

  if (!dir.exists(estimates_dir)) {
    message(sprintf("[SKIP] %s: directory not found (%s)", method, estimates_dir))
    return(NULL)
  }

  est_files <- list.files(estimates_dir, pattern = pattern, full.names = TRUE)
  est_files <- est_files[!grepl("log\\.txt$", est_files, ignore.case = TRUE)]

  if (!length(est_files)) {
    message(sprintf("[SKIP] %s: no files matching %s in %s",
                    method, pattern, estimates_dir))
    return(NULL)
  }

  est_ids <- run_id_from_file(est_files)

  shared <- sort(intersect(gt_ids, est_ids))

  if (!length(shared)) {
    message(sprintf("[SKIP] %s: no run indices shared with the ground truth",
                    method))
    return(NULL)
  }

  if (length(shared) < length(gt_ids)) {
    message(sprintf("[WARN] %s: %d of %d ground-truth runs have estimates (missing: %s)",
                    method, length(shared), length(gt_ids),
                    paste(setdiff(gt_ids, shared), collapse = ", ")))
  }

  message(sprintf("[INFO] %s: %d run(s) from %s",
                  method, length(shared), estimates_dir))

  match_log <- character(length(shared))

  metrics_list <- list(RMSE = list(), MAD = list(), NMAE = list(),
                       MeanGT = list(), Pearson = list(), Spearman = list(),
                       JSDct = list())

  per_sample_jsd_long <- list()
  scatter_parts <- list()
  run_means <- list()

  for (k in seq_along(shared)) {
    id <- shared[k]

    gt_path  <- gt_files[match(id, gt_ids)]
    est_path <- est_files[match(id, est_ids)]

    msg <- sprintf("[%s] run %d | GT: %s <-> Est: %s",
                   method, id, basename(gt_path), basename(est_path))
    message(msg)
    match_log[k] <- msg

    gt_mat  <- read_props_any(gt_path)
    est_mat <- read_props_any(est_path)

    colnames(gt_mat)  <- normalize_celltype_names(colnames(gt_mat))
    colnames(est_mat) <- normalize_celltype_names(colnames(est_mat))

    common_cols <- intersect(colnames(gt_mat), colnames(est_mat))

    if (!length(common_cols)) {
      stop(method, " run ", id, ": no matching cell types.\n",
           "  gt:  ", paste(colnames(gt_mat), collapse = ", "), "\n",
           "  est: ", paste(colnames(est_mat), collapse = ", "))
    }

    if (length(common_cols) < ncol(gt_mat)) {
      message(sprintf("  [note] %d/%d gt cell types matched (missing: %s)",
                      length(common_cols), ncol(gt_mat),
                      paste(setdiff(colnames(gt_mat), common_cols),
                            collapse = ", ")))
    }

    gt_mat  <- gt_mat[, common_cols, drop = FALSE]
    est_mat <- est_mat[, common_cols, drop = FALSE]

    # Sample names are matched when they agree. When a method renamed its rows
    # but kept the order and count, the ground-truth names are imposed instead.
    if (!length(intersect(rownames(gt_mat), rownames(est_mat)))) {
      if (nrow(gt_mat) == nrow(est_mat)) {
        message("  [note] sample names differ, matching by position")
        rownames(est_mat) <- rownames(gt_mat)
      } else {
        stop(method, " run ", id, ": ", nrow(gt_mat), " gt samples vs ",
             nrow(est_mat), " estimate rows and no shared names")
      }
    }

    common_rows <- intersect(rownames(gt_mat), rownames(est_mat))
    gt_mat  <- gt_mat[common_rows, , drop = FALSE]
    est_mat <- est_mat[common_rows, , drop = FALSE]

    # quasar_prop_metrics() appends a "mean" element to every metric vector;
    # per-cell-type tables use the values without it, the means are kept apart.
    metrics_split <- split_quasar_metrics(
      quasar_prop_metrics(est_mat, gt_mat, epsilon = epsilon)
    )
    metrics <- metrics_split$values

    run_name <- paste0("pair_", id)
    run_means[[run_name]] <- metrics_split$mean

    metrics_list$RMSE[[run_name]]     <- metrics$cell_type_rmse
    metrics_list$MAD[[run_name]]      <- metrics$cell_type_mad
    metrics_list$NMAE[[run_name]]     <- metrics$cell_type_nmae
    metrics_list$MeanGT[[run_name]]   <- metrics$mean_ground_truth_for_nmae
    metrics_list$Pearson[[run_name]]  <- metrics$pearson_celltype_cor
    metrics_list$Spearman[[run_name]] <- metrics$spearman_celltype_cor

    if (!is.null(metrics$per_celltype_jsd)) {
      metrics_list$JSDct[[run_name]] <- metrics$per_celltype_jsd
    }

    ps <- metrics$per_sample_jsd

    if (!is.null(ps) && length(ps)) {
      per_sample_jsd_long[[run_name]] <- data.frame(
        pair   = run_name,
        sample = if (!is.null(names(ps))) names(ps) else
                   paste0(run_name, "_s", seq_along(ps)),
        jsd    = as.numeric(ps),
        stringsAsFactors = FALSE
      )
    }

    take <- if (nrow(gt_mat) > SCATTER_MAX_PER_RUN) {
      sort(sample.int(nrow(gt_mat), SCATTER_MAX_PER_RUN))
    } else {
      seq_len(nrow(gt_mat))
    }

    scatter_parts[[run_name]] <- data.frame(
      method    = method,
      cell_type = rep(colnames(gt_mat), each = length(take)),
      truth     = as.vector(gt_mat[take, , drop = FALSE]),
      estimate  = as.vector(est_mat[take, , drop = FALSE]),
      stringsAsFactors = FALSE
    )
  }

  ensure_dir(dirname(output_excel_path))

  writeLines(match_log,
             file.path(dirname(output_excel_path),
                       paste0(method, "_match_log.txt")))

  rmse_df     <- do.call(rbind, metrics_list$RMSE)
  mad_df      <- do.call(rbind, metrics_list$MAD)
  nmae_df     <- do.call(rbind, metrics_list$NMAE)
  mean_gt_df  <- do.call(rbind, metrics_list$MeanGT)
  pearson_df  <- do.call(rbind, metrics_list$Pearson)
  spearman_df <- do.call(rbind, metrics_list$Spearman)

  sd_safe <- function(m) {
    if (nrow(m) < 2L) return(rep(NA_real_, ncol(m)))
    apply(m, 2, stats::sd)
  }

  avg_df <- data.frame(
    metric    = rep(c("RMSE", "MAD", "NMAE", "Pearson", "Spearman"),
                    each = ncol(rmse_df)),
    cell_type = rep(colnames(rmse_df), times = 5),
    mean      = c(colMeans(rmse_df), colMeans(mad_df), colMeans(nmae_df),
                  colMeans(pearson_df), colMeans(spearman_df)),
    sd        = c(sd_safe(rmse_df), sd_safe(mad_df), sd_safe(nmae_df),
                  sd_safe(pearson_df), sd_safe(spearman_df)),
    mean_ground_truth = rep(colMeans(mean_gt_df), times = 5),
    stringsAsFactors = FALSE
  )

  jsd_ct <- if (length(metrics_list$JSDct)) {
    colMeans(do.call(rbind, metrics_list$JSDct), na.rm = TRUE)
  } else {
    stats::setNames(rep(NA_real_, ncol(rmse_df)), colnames(rmse_df))
  }

  # One row per cell type: the numbers annotated on the scatter panels, taken
  # as the mean across runs so they agree with the combined metrics workbook.
  panel_stats <- data.frame(
    method    = method,
    cell_type = colnames(rmse_df),
    pearson   = colMeans(pearson_df),
    rmse      = colMeans(rmse_df),
    jsd       = as.numeric(jsd_ct[colnames(rmse_df)]),
    stringsAsFactors = FALSE
  )

  jsd_sample_long <- if (length(per_sample_jsd_long)) {
    do.call(rbind, per_sample_jsd_long)
  } else {
    data.frame(pair = character(0), sample = character(0), jsd = numeric(0))
  }

  mean_per_run_df <- as.data.frame(do.call(rbind, run_means))

  wb <- openxlsx::createWorkbook()
  openxlsx::addWorksheet(wb, "RMSE");     openxlsx::writeData(wb, "RMSE", rmse_df, rowNames = TRUE)
  openxlsx::addWorksheet(wb, "MAD");      openxlsx::writeData(wb, "MAD", mad_df, rowNames = TRUE)
  openxlsx::addWorksheet(wb, "NMAE");     openxlsx::writeData(wb, "NMAE", nmae_df, rowNames = TRUE)
  openxlsx::addWorksheet(wb, "Mean_GT");  openxlsx::writeData(wb, "Mean_GT", mean_gt_df, rowNames = TRUE)
  openxlsx::addWorksheet(wb, "Pearson");  openxlsx::writeData(wb, "Pearson", pearson_df, rowNames = TRUE)
  openxlsx::addWorksheet(wb, "Spearman"); openxlsx::writeData(wb, "Spearman", spearman_df, rowNames = TRUE)
  openxlsx::addWorksheet(wb, "JSD_PerSample_Long")
  openxlsx::writeData(wb, "JSD_PerSample_Long", jsd_sample_long)
  openxlsx::addWorksheet(wb, "Averages"); openxlsx::writeData(wb, "Averages", avg_df)
  openxlsx::addWorksheet(wb, "Mean_Per_Run")
  openxlsx::writeData(wb, "Mean_Per_Run", mean_per_run_df, rowNames = TRUE)

  openxlsx::saveWorkbook(wb, file = output_excel_path, overwrite = TRUE)

  message(sprintf("[INFO] %s: metrics saved to %s", method, output_excel_path))

  list(
    excel   = output_excel_path,
    scatter = do.call(rbind, scatter_parts),
    stats   = panel_stats,
    # per-run tables for the summary grid (plot_metrics_summary_grid)
    tables  = list(rmse = rmse_df, pearson = pearson_df,
                   means = mean_per_run_df, jsd = jsd_sample_long)
  )
}

# ---------------------------------------------------------------------------
# Driver
# ---------------------------------------------------------------------------

evaluate_all_methods <- function(pred_root,
                                 gt_dir,
                                 method_spec,
                                 per_method_dir,
                                 date_str,
                                 epsilon = 1e-12) {

  gt_files <- list.files(gt_dir, pattern = "\\.rds$", full.names = TRUE)

  if (!length(gt_files)) stop("No ground-truth .rds files in: ", gt_dir)

  gt_ids <- run_id_from_file(gt_files)

  ord <- order(gt_ids)
  gt_files <- gt_files[ord]
  gt_ids <- gt_ids[ord]

  message("[INFO] Ground truth: ", length(gt_files), " run(s), indices ",
          paste(gt_ids, collapse = ", "))

  files <- list()
  scatter <- list()
  stats <- list()
  tables <- list()

  for (method in names(method_spec)) {
    spec <- method_spec[[method]]

    res <- evaluate_method_dir(
      method            = method,
      estimates_dir     = file.path(pred_root, spec$dir),
      pattern           = spec$pattern,
      gt_files          = gt_files,
      gt_ids            = gt_ids,
      output_excel_path = file.path(per_method_dir,
                                    paste0(method, "_metrics_", date_str, ".xlsx")),
      epsilon           = epsilon
    )

    if (is.null(res)) next

    files[[method]]   <- res$excel
    scatter[[method]] <- res$scatter
    stats[[method]]   <- res$stats
    tables[[method]]  <- res$tables

    gc(verbose = FALSE)
  }

  if (!length(files)) stop("No method produced metrics.")

  message("\n[INFO] Methods evaluated: ", paste(names(files), collapse = ", "))
  message("[INFO] Figure labels:      ",
          paste(pretty_method(names(files)), collapse = ", "))

  list(
    files   = files,
    scatter = do.call(rbind, scatter),
    stats   = do.call(rbind, stats),
    tables  = tables
  )
}

# ---------------------------------------------------------------------------
# Scatter grid: one panel per method and cell type, estimate against ground
# truth, with the identity line marking a perfect fit.
# ---------------------------------------------------------------------------

plot_truth_vs_estimate <- function(scatter, stats, dataset_name,
                                   digits = 3) {

  if (is.null(scatter) || !nrow(scatter)) return(NULL)

  scatter$method <- pretty_method(scatter$method)
  stats$method   <- pretty_method(stats$method)

  method_order <- order_methods_common(unique(scatter$method))
  ct_order <- sort(unique(scatter$cell_type))

  scatter$method <- factor(scatter$method, levels = method_order)
  stats$method   <- factor(stats$method, levels = method_order)

  scatter$cell_type <- factor(scatter$cell_type, levels = ct_order)
  stats$cell_type   <- factor(stats$cell_type, levels = ct_order)

  lim <- range(c(scatter$truth, scatter$estimate), finite = TRUE)
  lim[1] <- min(0, lim[1])

  stats$label <- sprintf(
    paste0("r = %.", digits, "f\nRMSE = %.", digits, "f\nJSD = %.", digits, "f"),
    stats$pearson, stats$rmse, stats$jsd
  )

  ggplot2::ggplot(scatter, ggplot2::aes(x = truth, y = estimate)) +
    ggplot2::geom_abline(slope = 1, intercept = 0,
                         colour = "grey30", linewidth = 0.5) +
    ggplot2::geom_point(size = SCATTER_POINT_SIZE,
                        alpha = SCATTER_POINT_ALPHA,
                        colour = "#0072B2") +
    ggplot2::geom_text(
      data = stats,
      ggplot2::aes(x = lim[1], y = lim[2], label = label),
      inherit.aes = FALSE,
      hjust = 0, vjust = 1, size = 4, lineheight = 0.95
    ) +
    ggplot2::facet_grid(method ~ cell_type) +
    ggplot2::coord_fixed(xlim = lim, ylim = lim) +
    ggplot2::labs(
      title = paste("Estimated versus true proportions -", dataset_name),
      x = "Ground-truth proportion",
      y = "Estimated proportion"
    ) +
    ggplot2::theme_bw(base_size = 10) +
    ggplot2::theme(
      panel.grid.minor = ggplot2::element_blank(),
      strip.text.x = ggplot2::element_text(size = 8, face = "bold"),
      strip.text.y = ggplot2::element_text(size = 8, face = "bold", angle = 0),
      strip.background = ggplot2::element_rect(fill = "grey92", colour = NA),
      axis.text = ggplot2::element_text(size = 6),
      plot.title = ggplot2::element_text(face = "bold", hjust = 0.5)
    )
}

file_list <- evaluate_all_methods(
  pred_root      = PRED_ROOT,
  gt_dir         = GT_DIR,
  method_spec    = METHOD_SPEC,
  per_method_dir = PER_METHOD_DIR,
  date_str       = date_str
)

combined <- combine_metrics_files(
  date_str     = date_str,
  file_list    = file_list$files,
  dataset_name = DATASET_NAME,
  output_root  = OUT_ROOT
)

plots <- generate_metrics_plots(
  combined_excel_path = combined,
  dataset_name        = DATASET_NAME,
  date_str            = date_str,
  digits_label        = 4
)

# ---------------------------------------------------------------------------
# The heatmaps place method names on the x axis, which collide once there are
# ten of them. Rotating the labels is a theme change, so the returned plots are
# amended and rewritten rather than regenerated.
# ---------------------------------------------------------------------------

rotate_x_labels <- function(p, angle = 45) {
  if (is.null(p)) return(NULL)
  p + ggplot2::theme(
    axis.text.x = ggplot2::element_text(angle = angle, hjust = 1, vjust = 1)
  )
}

plots$Pearson_heatmap <- rotate_x_labels(plots$Pearson_heatmap)
plots$Summary_heatmap <- rotate_x_labels(plots$Summary_heatmap)

pp <- function(suffix) file.path(PLOT_DIR, paste0(DATASET_NAME, suffix))

if (!is.null(plots$Pearson_heatmap)) {
  ggplot2::ggsave(pp("_Pearson_heatmap.png"), plots$Pearson_heatmap,
                  width = 13, height = 10.6, dpi = 300)
}

if (!is.null(plots$Summary_heatmap)) {
  ggplot2::ggsave(pp("_Summary_heatmap.png"), plots$Summary_heatmap,
                  width = 10, height = 8.6, dpi = 300)
}

scatter_plot <- plot_truth_vs_estimate(
  scatter      = file_list$scatter,
  stats        = file_list$stats,
  dataset_name = DATASET_NAME
)

if (!is.null(scatter_plot)) {
  n_methods <- length(unique(file_list$stats$method))
  n_ct <- length(unique(file_list$stats$cell_type))

  w <- max(12, 2.0 * n_ct + 2)
  h <- max(10, 2.0 * n_methods + 1.5)

  message(sprintf("[INFO] Scatter grid: %d methods x %d cell types (%.0f x %.0f in)",
                  n_methods, n_ct, w, h))

  ggplot2::ggsave(pp("_truth_vs_estimate.png"), scatter_plot,
                  width = w, height = h, dpi = 300, limitsize = FALSE)

  ggplot2::ggsave(pp("_truth_vs_estimate.pdf"), scatter_plot,
                  width = w, height = h, limitsize = FALSE)
  
  ggplot2::ggsave(
    pp("_truth_vs_estimate.tiff"),
    scatter_plot,
    width = w,
    height = h,
    dpi = 600,
    compression = "lzw",
    limitsize = FALSE
  )

  data.table::fwrite(file_list$stats, pp("_scatter_panel_stats.csv"))
}

plots$Truth_vs_estimate <- scatter_plot

# ---------------------------------------------------------------------------
# Summary grid: mean Pearson / RMSE bars, per-cell-type Pearson and RMSE
# tables (mean +/- SD across runs) and the per-sample JSD table. Best method
# per row in bold, second best underlined.
# ---------------------------------------------------------------------------

summary_grid <- plot_metrics_summary_grid(
  tables       = file_list$tables,
  dataset_name = DATASET_NAME,
  path_no_ext  = pp("_summary_grid")
)

plots$Summary_grid <- summary_grid$plot

message("\n[DONE] combined matrix: ", combined)
message("[DONE] per-method workbooks: ", PER_METHOD_DIR)
message("[DONE] plots: ", PLOT_DIR)