#!/usr/bin/env Rscript
rm(list = ls())

suppressPackageStartupMessages({
  library(ggplot2)
  library(patchwork)
  library(tools)
})

# quasar <- list.files("/home/sergej/Schreibtisch/program/quasar/R/",
#                      full.names = TRUE)
# invisible(lapply(quasar, source))

if(.Platform$OS.type == "unix"){
  os_prefix <- "/home/ag_bioinf/"
}else{
  os_prefix <- "G:/tiergenomik/AG_bioinf/"
}


quasar <- list.files(paste0(os_prefix,"research/Ruff_Sergej/13_QUASAR/analysis/code/quasar/quasar_workflow/R"), full.names = TRUE)
lapply(quasar, source)

# source(
#   "/home/sergej/Schreibtisch/program/proportion_decon_benchmark/calculate_metrics/help_met.R"
# )

source(
  "G:/tiergenomik/AG_bioinf/research/Ruff_Sergej/10_compare_deconvolution_methods/analysis/code/calculate_metrics/help_met.R"
)

pretty_method <- function(x) {
  tools::toTitleCase(gsub("_", " ", .std_names(x)))
}

set.seed(1)

# ---------------------------------------------------------------------------
# Paths
# ---------------------------------------------------------------------------

# PRED_ROOT <- "/home/sergej/Schreibtisch/program/proportion_decon_benchmark/methods_python/output/output_cov_pb"

# GT_DIR <- "/home/sergej/Schreibtisch/program/10_compare_deconvolution_methods/analysis/data_derived/covid_immune_atlas/pseudo_bulk_all/"

# FIG_DIR <- "/home/sergej/Schreibtisch/program/proportion_decon_benchmark/methods_python/output/eccb_poster"

PRED_ROOT <- "G:/tiergenomik/AG_bioinf/research/Ruff_Sergej/10_compare_deconvolution_methods/analysis/code/methods_python/output/output_cov_pb"

GT_DIR <- "G:/tiergenomik/AG_bioinf/research/Ruff_Sergej/10_compare_deconvolution_methods/analysis/data_derived/covid_immune_atlas/pseudo_bulk_all"

FIG_DIR <- "G:/tiergenomik/AG_bioinf/research/Ruff_Sergej/10_compare_deconvolution_methods/analysis/code/methods_python/output/eccb_poster"


PANEL_DIR <- file.path(FIG_DIR, "panels")
 
dir.create(FIG_DIR, recursive = TRUE, showWarnings = FALSE)
dir.create(PANEL_DIR, recursive = TRUE, showWarnings = FALSE)
 
EPSILON <- 1e-12
 
FIG_DPI <- 300
 
# Error bars span one standard deviation across the ten simulated datasets.
# Set to "se" for the standard error of that mean instead.
ERROR_STAT <- "sd"
 
# Print the value above each bar as mean +/- spread. The label sits above the
# error bar, so the upper limit of the panel is extended to make room.
SHOW_BAR_LABELS <- TRUE
 
BAR_LABEL_DIGITS <- 3
 
BAR_LABEL_SIZE <- 4.5
 
METHOD_SPEC <- list(
  Quasar         = list(dir = "quasar/mean",      pattern = "_quasar_mean\\.tsv$|\\.rds$"),
  Bayesprism     = list(dir = "bayesprism",       pattern = "_bayesprism\\.tsv$"),
  Dissect        = list(dir = "dissect",          pattern = "_dissect_fractions\\.txt$"),
  Mead           = list(dir = "mead/mean",        pattern = "_mead_mean\\.tsv$"),
  Music          = list(dir = "music",            pattern = "_music\\.tsv$"),
  Omicstweezer   = list(dir = "omicstweezer",     pattern = "_omicstweezer_proportions\\.tsv$"),
  Rnasieve       = list(dir = "rna_sieve/mean",   pattern = "_rnasieve_proportions\\.tsv$"),
  Scaden         = list(dir = "scaden",           pattern = "_scaden_predictions\\.txt$"),
  Tape_overall   = list(dir = "tape_overall",     pattern = "_overall_adapted_proportions\\.tsv$"),
  Tape_persample = list(dir = "tape_per_sample",  pattern = "_per_sample_adapted_proportions\\.tsv$")
)
 
stopifnot(!anyDuplicated(pretty_method(names(METHOD_SPEC))))
 
# ---------------------------------------------------------------------------
# Palette
#
# The first seven values are the fixed colours make_method_palette uses, so a
# method keeps its colour across every figure in the project. The remaining
# four are pinned here rather than left to the fallback, whose assignment
# depends on which methods happen to be present in a given run.
# ---------------------------------------------------------------------------
 
METHOD_COLS <- c(
  "Quasar"         = "#332288",
  "Bayesprism"     = "#4477AA",
  "Dissect"        = "#66CCEE",
  "Music"          = "#228833",
  "Omicstweezer"   = "#CCBB44",
  "Scaden"         = "#EE6677",
  "Tape"           = "#AA3377",
  "Tape Overall"   = "#AA3377",
  "Tape Persample" = "#D081A8",
  "Mead"           = "#44AA99",
  "Rnasieve"       = "#882255"
)
 
method_palette <- function(methods) {
  ord <- order_methods_common(methods)
 
  unknown <- setdiff(ord, names(METHOD_COLS))
 
  if (length(unknown)) {
    stop("No colour defined for: ", paste(unknown, collapse = ", "),
         "\nAdd them to METHOD_COLS so the figures stay consistent.")
  }
 
  METHOD_COLS[ord]
}
 
log_msg <- function(fmt, ...) {
  message("[", format(Sys.time(), "%H:%M:%S"), "] ", sprintf(fmt, ...))
}
 
# ---------------------------------------------------------------------------
# Export
# ---------------------------------------------------------------------------
 
save_plot <- function(plot, name, width, height, dir = FIG_DIR) {
 
  base <- file.path(dir, name)
 
  pdf_path <- paste0(base, ".pdf")
  tif_path <- paste0(base, ".tif")
 
  ggplot2::ggsave(pdf_path, plot, width = width, height = height,
                  limitsize = FALSE)
 
  ok <- FALSE
 
  if (requireNamespace("ragg", quietly = TRUE)) {
    ragg::agg_tiff(tif_path, width = width, height = height, units = "in",
                   res = FIG_DPI, compression = "lzw", background = "white")
    print(plot)
    grDevices::dev.off()
    ok <- file.exists(tif_path) && file.size(tif_path) > 0
  }
 
  if (!ok && isTRUE(capabilities("tiff"))) {
    args <- list(filename = tif_path, width = width, height = height,
                 units = "in", res = FIG_DPI, compression = "lzw")
    if (isTRUE(capabilities("cairo"))) args$type <- "cairo"
    do.call(grDevices::tiff, args)
    print(plot)
    grDevices::dev.off()
    ok <- file.exists(tif_path) && file.size(tif_path) > 0
  }
 
  if (!ok) {
    message("[WARN] no TIFF device available, wrote PDF only: ",
            basename(pdf_path))
  }
 
  log_msg("wrote %s.{pdf,tif}", name)
 
  invisible(base)
}
 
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
  as.integer(stringr::str_extract(basename(paths), "\\d+"))
}
 
normalize_celltype_names <- function(nms) {
  tolower(trimws(gsub("\\.", " ", nms)))
}
 
# ---------------------------------------------------------------------------
# Metrics
#
# Every value comes from quasar_prop_metrics. One row per method and simulated
# dataset: the metrics are averaged over cell types within a run, so the spread
# across the ten runs is what the error bars and the boxplot describe.
# ---------------------------------------------------------------------------
 
evaluate_method_dir <- function(method, estimates_dir, pattern,
                                gt_files, gt_ids, epsilon = EPSILON) {
 
  if (!dir.exists(estimates_dir)) {
    log_msg("[SKIP] %s: directory not found (%s)", method, estimates_dir)
    return(NULL)
  }
 
  est_files <- list.files(estimates_dir, pattern = pattern, full.names = TRUE)
  est_files <- est_files[!grepl("log\\.txt$", est_files, ignore.case = TRUE)]
 
  if (!length(est_files)) {
    log_msg("[SKIP] %s: no files matching %s", method, pattern)
    return(NULL)
  }
 
  est_ids <- run_id_from_file(est_files)
  shared <- sort(intersect(gt_ids, est_ids))
 
  if (!length(shared)) {
    log_msg("[SKIP] %s: no run indices shared with the ground truth", method)
    return(NULL)
  }
 
  if (length(shared) < length(gt_ids)) {
    log_msg("[WARN] %s: %d of %d runs have estimates", method,
            length(shared), length(gt_ids))
  }
 
  parts <- vector("list", length(shared))
  jsd_parts <- vector("list", length(shared))
 
  for (k in seq_along(shared)) {
    id <- shared[k]
 
    gt_mat  <- read_props_any(gt_files[match(id, gt_ids)])
    est_mat <- read_props_any(est_files[match(id, est_ids)])
 
    colnames(gt_mat)  <- normalize_celltype_names(colnames(gt_mat))
    colnames(est_mat) <- normalize_celltype_names(colnames(est_mat))
 
    ct <- intersect(colnames(gt_mat), colnames(est_mat))
 
    if (!length(ct)) {
      stop(method, " run ", id, ": no matching cell types.")
    }
 
    gt_mat  <- gt_mat[, ct, drop = FALSE]
    est_mat <- est_mat[, ct, drop = FALSE]
 
    if (!length(intersect(rownames(gt_mat), rownames(est_mat)))) {
      if (nrow(gt_mat) == nrow(est_mat)) {
        rownames(est_mat) <- rownames(gt_mat)
      } else {
        stop(method, " run ", id, ": sample counts differ and names do not match")
      }
    }
 
    sm <- intersect(rownames(gt_mat), rownames(est_mat))
 
    gt_mat  <- gt_mat[sm, , drop = FALSE]
    est_mat <- est_mat[sm, , drop = FALSE]
 
    # quasar_prop_metrics() appends a "mean" element to every metric vector:
    # the run-level numbers use it, the per-sample values exclude it.
    m_split <- split_quasar_metrics(quasar_prop_metrics(est_mat, gt_mat, epsilon = epsilon))
    m       <- m_split$values

    parts[[k]] <- data.frame(
      method  = method,
      run     = id,
      rmse    = m_split$mean[["cell_type_rmse"]],
      pearson = m_split$mean[["pearson_celltype_cor"]],
      jsd     = m_split$mean[["per_sample_jsd"]],
      stringsAsFactors = FALSE
    )
 
    # The per-sample values are kept as well. Averaged within a run they vary
    # hardly at all across runs, so a spread taken over samples is the one
    # worth reporting.
    ps <- m$per_sample_jsd
 
    if (!is.null(ps) && length(ps)) {
      jsd_parts[[k]] <- data.frame(
        method = method,
        run    = id,
        sample = if (!is.null(names(ps))) names(ps) else
                   paste0("run", id, "_s", seq_along(ps)),
        jsd    = as.numeric(ps),
        stringsAsFactors = FALSE
      )
    }
  }
 
  log_msg("[INFO] %s: %d run(s)", method, length(shared))
 
  list(
    per_run    = do.call(rbind, parts),
    per_sample = do.call(rbind, jsd_parts)
  )
}
 
# ---------------------------------------------------------------------------
# Collect
# ---------------------------------------------------------------------------
 
gt_files <- list.files(GT_DIR, pattern = "\\.rds$", full.names = TRUE)
 
if (!length(gt_files)) stop("No ground-truth .rds files in: ", GT_DIR)
 
gt_ids <- run_id_from_file(gt_files)
 
ord <- order(gt_ids)
gt_files <- gt_files[ord]
gt_ids <- gt_ids[ord]
 
log_msg("Ground truth: %d run(s), indices %s",
        length(gt_files), paste(gt_ids, collapse = ", "))
 
collected <- lapply(names(METHOD_SPEC), function(method) {
  spec <- METHOD_SPEC[[method]]
 
  evaluate_method_dir(
    method        = method,
    estimates_dir = file.path(PRED_ROOT, spec$dir),
    pattern       = spec$pattern,
    gt_files      = gt_files,
    gt_ids        = gt_ids
  )
})
 
collected <- collected[!vapply(collected, is.null, logical(1))]
 
per_run <- do.call(rbind, lapply(collected, `[[`, "per_run"))
per_sample_jsd <- do.call(rbind, lapply(collected, `[[`, "per_sample"))
 
if (is.null(per_run) || !nrow(per_run)) stop("No method produced metrics.")
 
per_run$method <- pretty_method(per_run$method)
 
if (!is.null(per_sample_jsd)) {
  per_sample_jsd$method <- pretty_method(per_sample_jsd$method)
}
 
meths <- order_methods_common(unique(per_run$method))
pal <- method_palette(unique(per_run$method))
 
per_run$method <- factor(per_run$method, levels = meths)
 
if (!is.null(per_sample_jsd)) {
  per_sample_jsd$method <- factor(per_sample_jsd$method, levels = meths)
}
 
log_msg("Methods: %s", paste(meths, collapse = ", "))
 
n_runs <- length(unique(per_run$run))
 
log_msg("Simulated datasets per method: %d", n_runs)
 
# ---------------------------------------------------------------------------
# Summary across the simulated datasets
# ---------------------------------------------------------------------------
 
summarise_metric <- function(d, value) {
  s <- split(d[[value]], d$method, drop = TRUE)
 
  out <- do.call(rbind, lapply(names(s), function(m) {
    x <- s[[m]][is.finite(s[[m]])]
 
    if (!length(x)) return(NULL)
 
    spread <- if (length(x) < 2L) {
      0
    } else if (identical(ERROR_STAT, "se")) {
      stats::sd(x) / sqrt(length(x))
    } else {
      stats::sd(x)
    }
 
    data.frame(
      method = m,
      n      = length(x),
      mean   = mean(x),
      spread = spread,
      stringsAsFactors = FALSE
    )
  }))
 
  out$method <- factor(out$method, levels = meths)
  out
}
 
rmse_summary <- summarise_metric(per_run, "rmse")
r_summary    <- summarise_metric(per_run, "pearson")
 
cat("\n", strrep("=", 70), "\nMEAN ACROSS ", n_runs,
    " SIMULATED DATASETS\n", strrep("=", 70), "\n", sep = "")
 
print(
  data.frame(
    method  = rmse_summary$method,
    rmse    = sprintf("%.4f +/- %.4f", rmse_summary$mean, rmse_summary$spread),
    pearson = sprintf("%.4f +/- %.4f", r_summary$mean, r_summary$spread),
    jsd     = sprintf("%.4f", tapply(per_run$jsd, per_run$method, mean,
                                     na.rm = TRUE)[as.character(rmse_summary$method)])
  ),
  row.names = FALSE
)
 
# ---------------------------------------------------------------------------
# Figures
# ---------------------------------------------------------------------------
 
base_theme <- ggplot2::theme_bw(base_size = 15) +
  ggplot2::theme(
    panel.grid.minor = ggplot2::element_blank(),
    panel.grid.major.x = ggplot2::element_blank(),
    axis.text.x = ggplot2::element_text(angle = 45, hjust = 1, size = 13),
    axis.text.y = ggplot2::element_text(size = 13),
    axis.title = ggplot2::element_text(size = 15),
    legend.position = "none",
    plot.margin = ggplot2::margin(4, 6, 2, 4)
  )
 
bar_panel <- function(d, ylab, show_x = TRUE,
                      show_labels = SHOW_BAR_LABELS,
                      digits = BAR_LABEL_DIGITS) {
 
  # Extra headroom only when a label is drawn, so an unlabelled panel keeps the
  # bars filling the axis.
  top_expand <- if (isTRUE(show_labels)) 0.16 else 0.06
 
  p <- ggplot2::ggplot(d, ggplot2::aes(x = method, y = mean, fill = method)) +
    ggplot2::geom_col(width = 0.75) +
    ggplot2::geom_errorbar(
      ggplot2::aes(ymin = pmax(mean - spread, 0), ymax = mean + spread),
      width = 0.25,
      linewidth = 0.5,
      colour = "grey25"
    ) +
    ggplot2::scale_fill_manual(values = pal, drop = FALSE, guide = "none") +
    ggplot2::scale_y_continuous(
      expand = ggplot2::expansion(mult = c(0, top_expand))
    ) +
    ggplot2::labs(x = NULL, y = ylab) +
    base_theme
 
  if (isTRUE(show_labels)) {
 
    fmt <- paste0("%.", digits, "f")
 
    lab <- data.frame(
      method = d$method,
      y = d$mean + d$spread,
      label = sprintf(
        paste0(fmt, "\n\u00b1 ", fmt),
        d$mean,
        d$spread
      ),
      stringsAsFactors = FALSE
    )
 
    p <- p + ggplot2::geom_text(
      data = lab,
      ggplot2::aes(x = method, y = y, label = label),
      inherit.aes = FALSE,
      vjust = -0.25,
      size = BAR_LABEL_SIZE,
      lineheight = 0.9,
      colour = "grey15"
    )
  }
 
  if (!show_x) {
    p <- p + ggplot2::theme(
      axis.text.x = ggplot2::element_blank(),
      axis.ticks.x = ggplot2::element_blank()
    )
  }
 
  p
}
 
# The JSD spread across runs is far smaller than the differences between
# methods, so a boxplot of ten run means shows almost nothing. Pooling the
# per-sample values instead gives a spread worth quoting, and a table states it
# more directly than a plot would.
jsd_table_data <- function(d) {
 
  s <- split(d$jsd, d$method, drop = TRUE)
 
  out <- do.call(rbind, lapply(names(s), function(m) {
    x <- s[[m]][is.finite(s[[m]])]
 
    if (!length(x)) return(NULL)
 
    data.frame(
      method = m,
      n      = length(x),
      mean   = mean(x),
      sd     = if (length(x) < 2L) NA_real_ else stats::sd(x),
      stringsAsFactors = FALSE
    )
  }))
 
  out$method <- factor(out$method, levels = meths)
  out[order(out$method), , drop = FALSE]
}
 
jsd_table_panel <- function(tab) {
 
  # Drawn as a plot rather than a gt table so it composes with the other
  # panels through patchwork.
  cols <- data.frame(
    x     = c(1, 2, 3),
    label = c("Method", "Mean JSD", "SD"),
    hjust = c(0, 1, 1),
    stringsAsFactors = FALSE
  )
 
  tab$y <- rev(seq_len(nrow(tab)))
 
  ggplot2::ggplot(tab) +
    ggplot2::geom_text(
      ggplot2::aes(x = 1, y = y, label = method, colour = method),
      hjust = 0, size = 4.6, fontface = "bold", show.legend = FALSE
    ) +
    ggplot2::geom_text(
      ggplot2::aes(x = 2, y = y, label = sprintf("%.4f", mean)),
      hjust = 1, size = 4.6
    ) +
    ggplot2::geom_text(
      ggplot2::aes(x = 3, y = y,
                   label = ifelse(is.na(sd), "", sprintf("%.4f", sd))),
      hjust = 1, size = 4.6
    ) +
    ggplot2::geom_text(
      data = cols,
      ggplot2::aes(x = x, y = nrow(tab) + 0.9, label = label, hjust = hjust),
      size = 4.8, fontface = "bold", inherit.aes = FALSE
    ) +
    ggplot2::geom_hline(
      yintercept = nrow(tab) + 0.45,
      colour = "grey40", linewidth = 0.4
    ) +
    ggplot2::scale_colour_manual(values = pal, drop = FALSE, guide = "none") +
    ggplot2::scale_x_continuous(limits = c(0.85, 3.15)) +
    ggplot2::scale_y_continuous(limits = c(0.4, nrow(tab) + 1.4)) +
    ggplot2::labs(x = NULL, y = NULL) +
    ggplot2::theme_void(base_size = 15) +
    ggplot2::theme(
      plot.margin = ggplot2::margin(4, 10, 4, 10)
    )
}
 
jsd_tab <- if (!is.null(per_sample_jsd) && nrow(per_sample_jsd)) {
  jsd_table_data(per_sample_jsd)
} else {
  log_msg("[WARN] no per-sample JSD available, falling back to run means")
  jsd_table_data(per_run)
}
 
cat("\n", strrep("=", 70), "\nJSD PER SAMPLE\n", strrep("=", 70), "\n", sep = "")
print(
  data.frame(
    method = jsd_tab$method,
    n_samples = jsd_tab$n,
    jsd = sprintf("%.4f +/- %.4f", jsd_tab$mean, jsd_tab$sd)
  ),
  row.names = FALSE
)
 
p_r    <- bar_panel(r_summary, "r")
p_rmse <- bar_panel(rmse_summary, "RMSE")
p_jsd  <- jsd_table_panel(jsd_tab)
 
# --- separate panels --------------------------------------------------------
 
save_plot(p_r,    "pearson_bar", width = 9, height = 5.5, dir = PANEL_DIR)
save_plot(p_rmse, "rmse_bar",    width = 9, height = 5.5, dir = PANEL_DIR)
save_plot(p_jsd,  "jsd_table",   width = 7, height = 5.5, dir = PANEL_DIR)
 
# --- combined, one column ---------------------------------------------------
#
# The two bar panels share the method axis, so only the lower of them carries
# the tick labels. The table names the methods itself.
 
combined <- bar_panel(r_summary, "r", show_x = FALSE) +
  bar_panel(rmse_summary, "RMSE", show_x = TRUE) +
  p_jsd +
  patchwork::plot_layout(ncol = 1, heights = c(1, 1, 0.85)) +
  patchwork::plot_annotation(tag_levels = "A") &
  ggplot2::theme(
    plot.tag = ggplot2::element_text(face = "bold", size = 18)
  )
 
save_plot(combined, "summary_metrics", width = 9, height = 13)
 
message("\n[DONE] figures: ", FIG_DIR)
message("[DONE] panels:  ", PANEL_DIR)
