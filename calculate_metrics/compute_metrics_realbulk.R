#!/usr/bin/env Rscript
rm(list = ls())

if (.Platform$OS.type == "unix") {
  os_prefix <- "/home/ag_bioinf/"
} else {
  os_prefix <- "G:/tiergenomik/AG_bioinf/"
}

suppressPackageStartupMessages({
  library(ggplot2)
  library(dplyr)
  library(tidyr)
  library(data.table)
  library(tools)
  library(patchwork)
})

quasar <- list.files("/home/sergej/Schreibtisch/program/quasar/R/", full.names = TRUE)
invisible(lapply(quasar, source))
source(
  '/home/sergej/Schreibtisch/program/proportion_decon_benchmark/calculate_metrics/help_met.R')

.pretty_method <- function(x) {
  tools::toTitleCase(gsub("_", " ", .std_names(x)))
}

set.seed(1)

date_str <- format(Sys.Date(), "%d%b%Y")

# ---------------------------------------------------------------------------
# Paths
# ---------------------------------------------------------------------------

PRED_ROOT <-
  "/home/sergej/Schreibtisch/program/proportion_decon_benchmark/methods_python/run_meth_realbulk/output"

GT_DIR <-
  "/home/sergej/Schreibtisch/program/10_compare_deconvolution_methods/analysis/data_derived/real_bulk_pbmc_8k/bulk/rds_files/"

OUT_ROOT <- paste0(
  "/home/sergej/Schreibtisch/program/proportion_decon_benchmark/methods_python/run_meth_realbulk/output/metrics_", date_str)

FIG_DIR <- file.path(OUT_ROOT, "figures")
TAB_DIR <- file.path(OUT_ROOT, "tables")
SUP_DIR <- file.path(FIG_DIR, "supplementary_scatter")
DIF_DIR <- file.path(FIG_DIR, "difference_from_truth")

for (d in c(OUT_ROOT, FIG_DIR, TAB_DIR, SUP_DIR, DIF_DIR)) {
  dir.create(d, recursive = TRUE, showWarnings = FALSE)
}

EPSILON <- 1e-12

FIG_DPI <- 300

DIFF_NCOL <- 2L
JSD_NCOL <- 4L

# Display names are kept separate from the dataset IDs used to match files
# and identify rows in the exported metric tables.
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
MICROARRAY_DATASETS <- c("gse107990", "gse65133")
MICROARRAY_LABEL_COLOUR <- "#5B2182"
DATASET_CAPTION <- NULL

dataset_label <- function(x) {
  labels <- unname(DATASET_LABELS[tolower(as.character(x))])
  missing <- is.na(labels)
  labels[missing] <- as.character(x)[missing]
  labels
}

METHOD_SPEC <- list(
  Quasar         = list(dir = "quasar/mean",          pattern = "_quasar_mean\\.tsv$"),
  Bayesprism     = list(dir = "bayesprism_real_hpc",      pattern = "_bayesprism\\.tsv$"),
  Dissect        = list(dir = "dissect",         pattern = "_dissect.*\\.(tsv|txt)$"),
  Mead           = list(dir = "mead_hpc/mean",       pattern = "_mead_mean\\.tsv$"),
  Music          = list(dir = "music",           pattern = "_music\\.tsv$"),
  Omicstweezer   = list(dir = "omicstweezer",    pattern = "_omicstweezer.*proportions\\.tsv$"),
  Rnasieve       = list(dir = "rna_sieve/predictions",       pattern = "_rnasieve.*proportions\\.tsv$"),
  Scaden         = list(dir = "scaden",          pattern = "_scaden_realdata_predictions\\.(tsv|txt)$"),
  Tape_overall   = list(dir = "tape_overall",    pattern = "_overall_adapted_proportions\\.tsv$"),
  Tape_persample = list(dir = "tape_persample", pattern = "_per_sample_adapted_proportions\\.tsv$")
)

stopifnot(!anyDuplicated(.pretty_method(names(METHOD_SPEC))))

# ---------------------------------------------------------------------------
# Palette
#
# The first seven values are the fixed colours used by make_method_palette in
# the covid figures, so a method keeps its colour across both sets of plots.
# The remaining four are drawn from the same Tol-style fallback list and are
# pinned here rather than left to make_method_palette, whose fallback order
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

# ---------------------------------------------------------------------------
# Export
# ---------------------------------------------------------------------------

# Colour the rendered text so both facet strips and individual axis labels
# work with ggplot2/patchwork, without requiring a rich-text package.
colour_dataset_labels <- function(grob) {
  if (inherits(grob, "text")) {
    labels <- as.character(grob$label)
    dataset <- labels %in% unname(DATASET_LABELS)
    if (any(dataset)) {
      colours <- if (is.null(grob$gp$col)) "black" else grob$gp$col
      colours <- rep(colours, length.out = length(labels))
      colours[dataset] <- "black"
      colours[labels %in% dataset_label(MICROARRAY_DATASETS)] <-
        MICROARRAY_LABEL_COLOUR
      grob$gp$col <- colours
      fonts <- if (is.null(grob$gp$font)) 1L else grob$gp$font
      fonts <- rep(fonts, length.out = length(labels))
      fonts[labels %in% dataset_label(MICROARRAY_DATASETS)] <- 2L
      grob$gp$font <- fonts
    }
  }
  if (!is.null(grob$grobs)) {
    grob$grobs <- lapply(grob$grobs, colour_dataset_labels)
  }
  if (!is.null(grob$children)) {
    grob$children <- do.call(
      grid::gList, lapply(grob$children, colour_dataset_labels)
    )
  }
  grob
}

save_plot <- function(plot, path_no_ext, width, height) {
  pdf_path <- paste0(path_no_ext, ".pdf")
  tif_path <- paste0(path_no_ext, ".tif")

  # Measure the layout without opening the default Rplots.pdf device.
  grDevices::pdf(file = NULL, width = width, height = height)
  grob <- tryCatch({
    if (inherits(plot, "patchwork")) {
      patchwork::patchworkGrob(plot)
    } else {
      ggplot2::ggplotGrob(plot)
    }
  }, finally = grDevices::dev.off())
  grob <- colour_dataset_labels(grob)

  ggplot2::ggsave(pdf_path, grob, width = width, height = height,
                  limitsize = FALSE)

  ok <- FALSE

  if (requireNamespace("ragg", quietly = TRUE)) {
    ragg::agg_tiff(tif_path, width = width, height = height, units = "in",
                   res = FIG_DPI, compression = "lzw", background = "white")
    grid::grid.newpage()
    grid::grid.draw(grob)
    grDevices::dev.off()
    ok <- file.exists(tif_path) && file.size(tif_path) > 0
  }

  if (!ok && isTRUE(capabilities("tiff"))) {
    args <- list(filename = tif_path, width = width, height = height,
                 units = "in", res = FIG_DPI, compression = "lzw")
    if (isTRUE(capabilities("cairo"))) args$type <- "cairo"
    do.call(grDevices::tiff, args)
    grid::grid.newpage()
    grid::grid.draw(grob)
    grDevices::dev.off()
    ok <- file.exists(tif_path) && file.size(tif_path) > 0
  }

  if (!ok) {
    message("[WARN] no TIFF device available, wrote PDF only: ",
            basename(pdf_path))
  }

  invisible(c(pdf = pdf_path, tif = if (ok) tif_path else NA_character_))
}

# ---------------------------------------------------------------------------
# IO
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
    return(as.matrix(obj))
  }

  df <- utils::read.delim(path, sep = "\t", check.names = FALSE,
                          stringsAsFactors = FALSE)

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

# ---------------------------------------------------------------------------
# Metrics
#
# All numbers come from quasar_prop_metrics. The bar values are the mean across
# cell types of its per-cell-type vectors, matching how the covid workbooks
# summarise a run. The boxplots use its per-sample JSD directly.
# ---------------------------------------------------------------------------

evaluate_one <- function(method, dataset, est_path, gt_mat) {

  est <- read_props_any(est_path)

  colnames(gt_mat) <- normalize_celltype_names(colnames(gt_mat))
  colnames(est)    <- normalize_celltype_names(colnames(est))

  ct <- intersect(colnames(gt_mat), colnames(est))

  if (!length(ct)) {
    warning(method, " / ", dataset, ": no shared cell types")
    return(NULL)
  }

  if (!length(intersect(rownames(gt_mat), rownames(est)))) {
    if (nrow(gt_mat) == nrow(est)) {
      rownames(est) <- rownames(gt_mat)
    } else {
      warning(method, " / ", dataset, ": ", nrow(gt_mat), " gt samples vs ",
              nrow(est), " estimate rows and no shared names")
      return(NULL)
    }
  }

  sm <- intersect(rownames(gt_mat), rownames(est))

  G <- gt_mat[sm, ct, drop = FALSE]
  P <- est[sm, ct, drop = FALSE]

  # Evaluate supplied proportions without rescaling, including unknown when
  # it is present in both truth and predictions.

  if (length(ct) < ncol(gt_mat)) {
    message(sprintf("  [note] %s / %s: %d/%d cell types matched",
                    method, dataset, length(ct), ncol(gt_mat)))
  }

  # quasar_prop_metrics() appends a "mean" element to every metric vector.
  # Per-cell-type / per-sample values exclude it; the overall row uses it.
  metrics_split <- split_quasar_metrics(quasar_prop_metrics(P, G, epsilon = EPSILON))
  metrics       <- metrics_split$values
  metric_means  <- metrics_split$mean

  ct_names <- names(metrics$cell_type_rmse)

  ct_stats <- data.frame(
    method   = method,
    dataset  = dataset,
    celltype = ct_names,
    rmse     = as.numeric(metrics$cell_type_rmse[ct_names]),
    mad      = as.numeric(metrics$cell_type_mad[ct_names]),
    nmae     = as.numeric(metrics$cell_type_nmae[ct_names]),
    pearson  = as.numeric(metrics$pearson_celltype_cor[ct_names]),
    spearman = as.numeric(metrics$spearman_celltype_cor[ct_names]),
    jsd      = if (!is.null(metrics$per_celltype_jsd)) {
      as.numeric(metrics$per_celltype_jsd[ct_names])
    } else {
      NA_real_
    },
    stringsAsFactors = FALSE
  )

  # One value per method per dataset: the mean over cell types (per-sample JSD:
  # mean over samples), as returned by quasar_prop_metrics. Datasets are never
  # combined with one another.
  overall <- data.frame(
    method      = method,
    dataset     = dataset,
    n_samples   = nrow(P),
    n_celltypes = length(ct_names),
    rmse        = metric_means[["cell_type_rmse"]],
    mad         = metric_means[["cell_type_mad"]],
    nmae        = metric_means[["cell_type_nmae"]],
    pearson     = metric_means[["pearson_celltype_cor"]],
    spearman    = metric_means[["spearman_celltype_cor"]],
    jsd         = metric_means[["per_sample_jsd"]],
    stringsAsFactors = FALSE
  )

  ps <- metrics$per_sample_jsd

  jsd <- if (!is.null(ps) && length(ps)) {
    data.frame(
      method  = method,
      dataset = dataset,
      sample  = if (!is.null(names(ps))) names(ps) else sm,
      jsd     = as.numeric(ps),
      stringsAsFactors = FALSE
    )
  } else {
    NULL
  }

  per_ct <- data.frame(
    method   = method,
    dataset  = dataset,
    celltype = rep(ct, each = nrow(P)),
    sample   = rep(sm, times = length(ct)),
    truth    = as.vector(G),
    estimate = as.vector(P),
    stringsAsFactors = FALSE
  )

  per_ct$difference <- per_ct$estimate - per_ct$truth

  list(overall = overall, jsd = jsd, per_ct = per_ct, ct_stats = ct_stats)
}

# ---------------------------------------------------------------------------
# Collect
# ---------------------------------------------------------------------------

gt_files <- list.files(GT_DIR, pattern = "\\.rds$", full.names = TRUE,
                       ignore.case = TRUE)

if (!length(gt_files)) stop("No ground-truth .rds files in: ", GT_DIR)

dataset_names <- tools::file_path_sans_ext(basename(gt_files))
names(gt_files) <- dataset_names

message("[INFO] Datasets: ", paste(dataset_names, collapse = ", "))

gt_list <- lapply(gt_files, function(f) {
  as.matrix(readRDS(f)$ground_truth_proportions)
})

overall_l <- list(); jsd_l <- list(); perct_l <- list(); ctstats_l <- list()

for (method in names(METHOD_SPEC)) {
  spec <- METHOD_SPEC[[method]]
  mdir <- file.path(PRED_ROOT, spec$dir)

  if (!dir.exists(mdir)) {
    message(sprintf("[SKIP] %s: %s not found", method, mdir))
    next
  }

  files <- list.files(mdir, pattern = spec$pattern, full.names = TRUE)
  files <- files[!grepl("log\\.txt$", files, ignore.case = TRUE)]

  if (!length(files)) {
    message(sprintf("[SKIP] %s: nothing matching %s", method, spec$pattern))
    next
  }

  # Remove the method suffix before matching dataset IDs. Substring matching
  # confuses SDY67's Scaden suffix with the distinct SDY67_scaden dataset.
  file_datasets <- sub(spec$pattern, "", basename(files), ignore.case = TRUE)
  file_datasets <- sub("_realdata$", "", file_datasets, ignore.case = TRUE)

  matched <- 0L

  for (ds in dataset_names) {
    hit <- files[tolower(file_datasets) == tolower(ds)]

    if (!length(hit)) {
      message(sprintf("  [miss] %s: no file for %s", method, ds))
      next
    }

    if (length(hit) > 1L) {
      stop("Multiple prediction files for ", method, " / ", ds, ":\n",
           paste(hit, collapse = "\n"))
    }

    res <- evaluate_one(method, ds, hit, gt_list[[ds]])

    if (is.null(res)) next

    overall_l[[length(overall_l) + 1L]] <- res$overall
    perct_l[[length(perct_l) + 1L]]     <- res$per_ct
    ctstats_l[[length(ctstats_l) + 1L]] <- res$ct_stats

    if (!is.null(res$jsd)) {
      jsd_l[[length(jsd_l) + 1L]] <- res$jsd
    }

    matched <- matched + 1L
  }

  message(sprintf("[INFO] %s: %d/%d dataset(s)", method, matched,
                  length(dataset_names)))
}

if (!length(overall_l)) stop("No method produced metrics.")

overall  <- do.call(rbind, overall_l)
per_ct   <- do.call(rbind, perct_l)
ct_stats <- do.call(rbind, ctstats_l)

jsd_df <- if (length(jsd_l)) do.call(rbind, jsd_l) else NULL

if (is.null(jsd_df)) {
  message("[WARN] quasar_prop_metrics returned no per-sample JSD; ",
          "the JSD figure is skipped.")
}

overall$method  <- .pretty_method(overall$method)
per_ct$method   <- .pretty_method(per_ct$method)
ct_stats$method <- .pretty_method(ct_stats$method)
if (!is.null(jsd_df)) jsd_df$method <- .pretty_method(jsd_df$method)

meths <- order_methods_common(unique(overall$method))
pal <- method_palette(unique(overall$method))

message("[INFO] Colours:")
for (m in meths) message(sprintf("         %-16s %s", m, pal[[m]]))

ds_levels <- dataset_names[dataset_names %in% overall$dataset]

overall$method  <- factor(overall$method, levels = meths)
per_ct$method   <- factor(per_ct$method, levels = meths)
ct_stats$method <- factor(ct_stats$method, levels = meths)

overall$dataset  <- factor(overall$dataset, levels = ds_levels)
per_ct$dataset   <- factor(per_ct$dataset, levels = ds_levels)
ct_stats$dataset <- factor(ct_stats$dataset, levels = ds_levels)

if (!is.null(jsd_df)) {
  jsd_df$method  <- factor(jsd_df$method, levels = meths)
  jsd_df$dataset <- factor(jsd_df$dataset, levels = ds_levels)
}

data.table::fwrite(overall,  file.path(TAB_DIR, "overall_metrics.csv"))
data.table::fwrite(ct_stats, file.path(TAB_DIR, "per_celltype_metrics.csv"))
data.table::fwrite(per_ct,   file.path(TAB_DIR, "per_sample_differences.csv"))

if (!is.null(jsd_df)) {
  data.table::fwrite(jsd_df, file.path(TAB_DIR, "per_sample_jsd.csv"))
}

cat("\n", strrep("=", 78), "\nMEAN ACROSS CELL TYPES, PER DATASET\n",
    strrep("=", 78), "\n", sep = "")
print(overall[order(overall$dataset, overall$method),
              c("dataset", "method", "n_samples", "n_celltypes",
                "rmse", "pearson", "jsd")],
      row.names = FALSE, digits = 4)

# ---------------------------------------------------------------------------
# Main figures
#
# Each metric is also written on its own. In the combined figure, JSD wraps
# into four dataset columns, followed by one row each for RMSE and Pearson r.
# Eight datasets therefore occupy four rows in total.
# ---------------------------------------------------------------------------

base_theme <- ggplot2::theme_bw(base_size = 16) +
  ggplot2::theme(
    panel.grid.minor = ggplot2::element_blank(),
    panel.grid.major.x = ggplot2::element_blank(),
    axis.text.x = ggplot2::element_text(angle = 45, hjust = 1, size = 14),
    axis.text.y = ggplot2::element_text(size = 14),
    legend.title = ggplot2::element_blank(),
    legend.text = ggplot2::element_text(size = 14),
    plot.caption = ggplot2::element_text(size = 13, hjust = 0),
    strip.background = ggplot2::element_rect(fill = "grey92", colour = NA),
    strip.text = ggplot2::element_text(face = "plain", size = 15)
  )

# Breaks follow exact metric-specific intervals, including negative correlations.
metric_breaks <- function(step) {
  function(limits) {
    seq(floor(limits[1] / step) * step,
        ceiling(limits[2] / step) * step, by = step)
  }
}

bar_plot <- function(df, value, ylab, show_x = TRUE) {
  p <- ggplot2::ggplot(df, ggplot2::aes(x = dataset, y = .data[[value]],
                                        fill = method)) +
    ggplot2::geom_col(position = ggplot2::position_dodge(width = 0.8),
                      width = 0.75) +
    ggplot2::scale_y_continuous(
      breaks = metric_breaks(if (value == "rmse") 0.05 else 0.1)
    ) +
    ggplot2::scale_x_discrete(labels = dataset_label) +
    ggplot2::scale_fill_manual(values = pal, drop = FALSE, name = NULL) +
    ggplot2::labs(x = NULL, y = ylab) +
    base_theme

  if (!show_x) {
    p <- p + ggplot2::theme(
      axis.text.x = ggplot2::element_blank(),
      axis.ticks.x = ggplot2::element_blank()
    )
  }

  p
}

jsd_box_plot <- function(df, show_x = TRUE) {
  # The methods are already named on this panel's x axis, so its fill scale
  # contributes no legend. Suppressing it on the scale rather than through the
  # theme keeps it suppressed when patchwork applies a shared theme with `&`.
  p <- ggplot2::ggplot(df, ggplot2::aes(x = method, y = jsd, fill = method)) +
    ggplot2::geom_boxplot(outlier.shape = NA, width = 0.65, alpha = 0.85) +
    ggplot2::geom_jitter(width = 0.15, size = 0.5, alpha = 0.35,
                         colour = "grey20") +
    ggplot2::scale_fill_manual(values = pal, drop = FALSE, guide = "none") +
    ggplot2::facet_wrap(
      ~ dataset, scales = "fixed", ncol = JSD_NCOL,
      labeller = ggplot2::as_labeller(dataset_label)
    ) +
    ggplot2::scale_y_continuous(
      limits = c(0, NA), breaks = metric_breaks(0.1)
    ) +
    ggplot2::labs(x = NULL, y = "JSD") +
    base_theme

  if (!show_x) {
    p <- p + ggplot2::theme(
      axis.text.x = ggplot2::element_blank(),
      axis.ticks.x = ggplot2::element_blank()
    )
  }

  p
}

n_ds <- length(ds_levels)
jsd_rows <- if (is.null(jsd_df)) 0L else {
  ceiling(length(unique(jsd_df$dataset)) / JSD_NCOL)
}
bar_w <- max(8, 1.6 * n_ds + 3)

save_plot(bar_plot(overall, "rmse", "RMSE") +
            ggplot2::labs(caption = DATASET_CAPTION),
          file.path(FIG_DIR, "realbulk_rmse_bar"), bar_w, 5.5)

save_plot(bar_plot(overall, "pearson", "r") +
            ggplot2::labs(caption = DATASET_CAPTION),
          file.path(FIG_DIR, "realbulk_pearson_bar"), bar_w, 5.5)

if (!is.null(jsd_df)) {
  save_plot(jsd_box_plot(jsd_df) + ggplot2::labs(caption = DATASET_CAPTION),
            file.path(FIG_DIR, "realbulk_jsd_box"),
            max(12, 4 * min(JSD_NCOL, n_ds) + 2), 5 * jsd_rows)
}

# --- combined single-column summary ----------------------------------------
#
# The JSD panel keeps its own method axis because its boxes are drawn per
# method within a dataset facet; the two bar panels share the dataset axis, so
# only the lower one carries tick labels.

summary_parts <- list()

if (!is.null(jsd_df)) {
  summary_parts[["JSD"]] <- jsd_box_plot(jsd_df)
}

summary_parts[["RMSE"]] <- bar_plot(overall, "rmse", "RMSE", show_x = FALSE)
summary_parts[["r"]]    <- bar_plot(overall, "pearson", "r", show_x = TRUE)

summary_heights <- c(if (jsd_rows > 0L) jsd_rows, 1, 1)
summary_fig <- patchwork::wrap_plots(summary_parts, ncol = 1) +
  patchwork::plot_layout(guides = "collect", heights = summary_heights) +
  patchwork::plot_annotation(tag_levels = "A", caption = DATASET_CAPTION) &
  ggplot2::theme(
    legend.position = "right",
    plot.tag = ggplot2::element_text(face = "bold", size = 18),
    plot.caption = ggplot2::element_text(size = 13, hjust = 0)
  )

sum_w <- max(10, 2.0 * n_ds + 4)
sum_h <- 5 * (jsd_rows + 2L)

save_plot(summary_fig, file.path(FIG_DIR, "realbulk_summary_metrics"),
          sum_w, sum_h)

message(sprintf("[INFO] Combined summary figure: %d metric panels across %d rows (%.0f x %.0f in)",
                length(summary_parts), jsd_rows + 2L, sum_w, sum_h))

message("[INFO] Main figures written to ", FIG_DIR)

# ---------------------------------------------------------------------------
# Difference from the true proportion
#
# One panel per dataset, arranged in a grid. Within a panel each cell-type
# facet holds one row per method, showing every sample's signed error and the
# range it spans, with the statistics in a narrow table on the right.
#
# The table is a second ggplot rather than annotations inside the first, so it
# inherits the same facet rows and its lines stay aligned with the dots. Panels
# away from the left edge drop the method labels and cell-type strips, since
# every panel shares the same rows.
# ---------------------------------------------------------------------------

difference_panel <- function(d, s, dataset_id, x_limits,
                             show_row_labels = TRUE,
                             show_x_axis = TRUE) {

  d$method <- droplevels(d$method)
  s$method <- droplevels(s$method)

  ct_levels <- sort(unique(d$celltype))
  d$celltype <- factor(d$celltype, levels = ct_levels)
  s$celltype <- factor(s$celltype, levels = ct_levels)

  # Reversing the levels puts the first method at the top of each panel, which
  # reads in the same order as the legend.
  lev <- rev(levels(d$method))
  d$method <- factor(as.character(d$method), levels = lev)
  s$method <- factor(as.character(s$method), levels = lev)

  rng <- d |>
    dplyr::group_by(celltype, method) |>
    dplyr::summarise(lo = min(difference, na.rm = TRUE),
                     hi = max(difference, na.rm = TRUE),
                     .groups = "drop")

  p_dots <- ggplot2::ggplot(d, ggplot2::aes(x = difference, y = method)) +
    ggplot2::geom_vline(xintercept = 0, colour = "grey40",
                        linetype = 2, linewidth = 0.4) +
    ggplot2::geom_segment(
      data = rng,
      ggplot2::aes(x = lo, xend = hi, y = method, yend = method,
                   colour = method),
      linewidth = 0.7, inherit.aes = FALSE
    ) +
    ggplot2::geom_point(ggplot2::aes(colour = method),
                        size = 1.0, alpha = 0.55,
                        position = ggplot2::position_jitter(height = 0.18,
                                                            width = 0)) +
    ggplot2::scale_colour_manual(values = pal, drop = FALSE, guide = "none") +
    # ggplot2::scale_x_continuous(limits = x_limits) +
    ggplot2::scale_x_continuous(
      limits = x_limits,
      breaks = seq(
        floor(x_limits[1] * 10) / 10,
        ceiling(x_limits[2] * 10) / 10,
        by = 0.1
      )
    )+
    ggplot2::facet_grid(celltype ~ ., switch = "y") +
    ggplot2::labs(x = "Difference from true proportion", y = NULL,
                  title = dataset_label(dataset_id)) +
    ggplot2::theme_bw(base_size = 14) +
    ggplot2::theme(
      panel.grid.minor = ggplot2::element_blank(),
      panel.grid.major.y = ggplot2::element_blank(),
      strip.background = ggplot2::element_rect(fill = "grey92", colour = NA),
      strip.placement = "outside",
      plot.title = ggplot2::element_text(face = "plain", hjust = 0.5, size = 15)
    )

  if (show_row_labels) {
    p_dots <- p_dots + ggplot2::theme(
      strip.text.y.left = ggplot2::element_text(angle = 0, face = "bold",
                                                size = 11, hjust = 1),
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
      ggplot2::theme(
        axis.text.x = ggplot2::element_blank(),
        axis.ticks.x = ggplot2::element_blank()
      )
  }

  has_jsd <- any(is.finite(s$jsd))

  cols <- if (has_jsd) c("pearson", "rmse", "jsd") else c("pearson", "rmse")
  heads <- if (has_jsd) c("r", "RMSE", "JSD") else c("r", "RMSE")

  # Correlation rewards large values, the two error measures small ones.
  higher_is_better <- c(pearson = TRUE, rmse = FALSE, jsd = FALSE)

  # Within one cell type and one metric the best method is set bold and the
  # runner-up underlined. Ties are broken by the existing method order, so a
  # shared value marks only the first of the tied methods.
  #
  # Plotmath is deliberately avoided here. Its bold() did not render with this
  # device's font, and parse = TRUE turns "0.220" into the number 0.22, which
  # loses the trailing zero and leaves the column ragged. Instead the emphasis
  # is applied directly: bold through the fontface parameter, and the underline
  # drawn as a short segment beneath the label.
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

  txt <- do.call(rbind, lapply(seq_along(cols), function(i) {
    v <- s[[cols[i]]]

    rank <- rank_emphasis(v, as.character(s$celltype),
                          higher_is_better[[cols[i]]])

    data.frame(
      celltype = s$celltype,
      method   = s$method,
      x        = i,
      label    = ifelse(is.finite(v), sprintf("%.3f", v), ""),
      fontface = ifelse(rank == 1L, 2L, 1L),
      underline = rank == 2L,
      stringsAsFactors = FALSE
    )
  }))

  # Half-width of the rule beneath a runner-up, in x units where one metric
  # column spans one unit. Tuned for a five-character label at size 4.3.
  ul_half <- 0.23

  underlined <- txt[txt$underline & nzchar(txt$label), , drop = FALSE]

  p_txt <- ggplot2::ggplot(txt, ggplot2::aes(x = x, y = method,
                                             label = label)) +
    ggplot2::geom_text(size = 4.7, fontface = txt$fontface) +
    ggplot2::geom_segment(
      data = underlined,
      ggplot2::aes(x = x - ul_half, xend = x + ul_half,
                   y = method, yend = method),
      inherit.aes = FALSE, linewidth = 0.45, colour = "black",
      position = ggplot2::position_nudge(y = -0.28)
    ) +
    ggplot2::facet_grid(celltype ~ .) +
    ggplot2::scale_x_continuous(
      breaks = seq_along(cols), labels = heads,
      limits = c(0.5, length(cols) + 0.5), position = "top"
    ) +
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

# A common x range keeps the panels comparable across datasets, and across the
# combined figure and the single-dataset files.
# diff_limits <- range(per_ct$difference, finite = TRUE)
# diff_limits <- diff_limits + c(-1, 1) * 0.04 * diff(diff_limits)
diff_limits <- c(-1, 1)

diff_datasets <- ds_levels[vapply(ds_levels,
                                  function(ds) any(per_ct$dataset == ds),
                                  logical(1))]

n_rows_grid <- ceiling(length(diff_datasets) / DIFF_NCOL)

n_ct_all <- length(unique(per_ct$celltype))
n_m_all <- length(meths)

# Height of one panel, driven by how many rows of dots it holds.
panel_h <- max(5, 0.30 * n_ct_all * n_m_all + 1.2)

# --- combined grid ----------------------------------------------------------
#
# Panels away from the left edge drop the method labels and cell-type strips,
# and panels above the last row drop the x axis, since every panel shares the
# same rows and the same x range.

panels <- list()

for (i in seq_along(diff_datasets)) {
  ds <- diff_datasets[i]

  d <- per_ct[per_ct$dataset == ds, ]
  s <- ct_stats[ct_stats$dataset == ds, ]

  pos <- i - 1L
  row_here <- (pos %/% DIFF_NCOL) + 1L

  panels[[ds]] <- difference_panel(
    d, s, ds, diff_limits,
    show_row_labels = ((pos %% DIFF_NCOL) == 0L),
    show_x_axis     = (row_here == n_rows_grid)
  )
}

if (length(panels)) {

  diff_fig <- patchwork::wrap_plots(panels, ncol = DIFF_NCOL) +
    patchwork::plot_layout(guides = "collect") &
    ggplot2::theme(legend.position = "bottom")
  diff_fig <- diff_fig + patchwork::plot_annotation(
    caption = DATASET_CAPTION,
    theme = ggplot2::theme(plot.caption = ggplot2::element_text(size = 13, hjust = 0))
  )

  w <- 11 * min(DIFF_NCOL, length(panels))
  h <- n_rows_grid * panel_h + 1

  save_plot(diff_fig, file.path(FIG_DIR, "realbulk_difference_from_truth"),
            w, h)

  message(sprintf("[INFO] Difference figure: %d dataset(s) in a %dx%d grid (%.0f x %.0f in)",
                  length(panels), n_rows_grid, DIFF_NCOL, w, h))
}

# --- one file per dataset ---------------------------------------------------
#
# Standing alone, each panel carries its own row labels and x axis, so these are
# rebuilt rather than reusing the panels from the grid above.

for (ds in diff_datasets) {

  d <- per_ct[per_ct$dataset == ds, ]
  s <- ct_stats[ct_stats$dataset == ds, ]

  single <- difference_panel(
    d, s, ds, diff_limits,
    show_row_labels = TRUE,
    show_x_axis     = TRUE
  ) +
    patchwork::plot_layout(guides = "collect") &
    ggplot2::theme(legend.position = "bottom")
  single <- single + patchwork::plot_annotation(
    caption = DATASET_CAPTION,
    theme = ggplot2::theme(plot.caption = ggplot2::element_text(size = 13, hjust = 0))
  )

  save_plot(single, file.path(DIF_DIR, paste0("difference_", ds)),
            11, panel_h + 1)

  message(sprintf("[INFO] Difference plot for %s (%.0f x %.0f in)",
                  ds, 11, panel_h + 1))
}

# ---------------------------------------------------------------------------
# Supplementary scatter: one file per dataset, methods as rows, cell types as
# columns, with the identity line and the per-cell-type statistics annotated.
# ---------------------------------------------------------------------------

for (ds in ds_levels) {

  d <- per_ct[per_ct$dataset == ds, ]
  s <- ct_stats[ct_stats$dataset == ds, ]

  if (!nrow(d)) next

  d$method <- droplevels(d$method)
  s$method <- droplevels(s$method)

  ct_levels <- sort(unique(d$celltype))
  d$celltype <- factor(d$celltype, levels = ct_levels)
  s$celltype <- factor(s$celltype, levels = ct_levels)

  lim <- range(c(d$truth, d$estimate), finite = TRUE)
  lim[1] <- min(0, lim[1])

  s$label <- ifelse(
    is.finite(s$jsd),
    sprintf("r = %.2f\nRMSE = %.3f\nJSD = %.3f", s$pearson, s$rmse, s$jsd),
    sprintf("r = %.2f\nRMSE = %.3f", s$pearson, s$rmse)
  )

  p <- ggplot2::ggplot(d, ggplot2::aes(x = truth, y = estimate)) +
    ggplot2::geom_abline(slope = 1, intercept = 0,
                         colour = "grey30", linewidth = 0.4) +
    ggplot2::geom_point(ggplot2::aes(colour = method),
                        size = 0.7, alpha = 0.6) +
    ggplot2::geom_text(
      data = s,
      ggplot2::aes(x = lim[1], y = lim[2], label = label),
      inherit.aes = FALSE, hjust = 0, vjust = 1,
      size = 3.0, lineheight = 0.95
    ) +
    ggplot2::scale_colour_manual(values = pal, drop = FALSE, guide = "none") +
    ggplot2::facet_grid(method ~ celltype) +
    ggplot2::coord_fixed(xlim = lim, ylim = lim) +
    ggplot2::labs(
      title = dataset_label(ds),
      x = "Ground-truth proportion",
      y = "Estimated proportion",
      caption = DATASET_CAPTION
    ) +
    ggplot2::theme_bw(base_size = 13) +
    ggplot2::theme(
      panel.grid.minor = ggplot2::element_blank(),
      strip.background = ggplot2::element_rect(fill = "grey92", colour = NA),
      strip.text.y = ggplot2::element_text(angle = 0, face = "bold", size = 10),
      strip.text.x = ggplot2::element_text(face = "bold", size = 10),
      axis.text = ggplot2::element_text(size = 10),
      plot.title = ggplot2::element_text(face = "plain", hjust = 0.5),
      plot.caption = ggplot2::element_text(size = 10, hjust = 0)
    )

  n_m_here <- nlevels(d$method)
  n_ct <- length(ct_levels)

  w <- max(8, 1.9 * n_ct + 2)
  h <- max(6, 1.9 * n_m_here + 1.5)

  save_plot(p, file.path(SUP_DIR, paste0("scatter_", ds)), w, h)

  message(sprintf("[INFO] Scatter for %s: %d methods x %d cell types (%.0f x %.0f in)",
                  ds, n_m_here, n_ct, w, h))
}

message("\n[DONE] tables:     ", TAB_DIR)
message("[DONE] figures:    ", FIG_DIR)
message("[DONE] differences: ", DIF_DIR)
message("[DONE] supplement: ", SUP_DIR)
