#!/usr/bin/env Rscript
# =============================================================================
# calc_picp_realbulk.R
#
# Prediction-interval calibration (PICP curve) and mean interval width of
# QUASAR, MEAD and RNA-Sieve on the 8 real bulk datasets, pooled over cell
# types per dataset. Companion of calc_picp_covid_pb.R.
#
# Intervals
#   QUASAR     Monte Carlo predictive draws from the saved fit objects
#              (QUASAR_FIT_DIR), as in the covid script; each fit is checked
#              against the exported mean TSV used by compute_metrics_realbulk.R
#   MEAD       mean +/- z * standard error
#   RNA-Sieve  sd derived from its 80/90/95 % CI files (as in the covid script)
#
# Scored like compute_metrics_realbulk.R: raw proportions, no rescaling, all
# shared cell types including Unknown. Microarray datasets (GSE107990,
# GSE65133) have purple, bold panel labels as in the metrics figures.
#
# Output (calculate_metrics/output/picp_realbulk):
#   picp_width_realbulk_main.{pdf,png,tiff}           2x3: GSE107011 (Monaco I),
#       GSE65133 (Newman/CIBERSORT), SDY67 (PBMC1; Scaden/DISSECT benchmark)
#   picp_width_realbulk_supplementary.{pdf,png,tiff}  2x5: the remaining datasets
#   Columns = datasets; row 1 = PICP curve, row 2 = mean interval width.
# =============================================================================

suppressPackageStartupMessages({
  library(ggplot2)
  library(dplyr)
  library(patchwork)
})

quasar_files <- list.files("/home/sergej/Schreibtisch/program/quasar/R", pattern = "\\.R$", full.names = TRUE)
invisible(lapply(quasar_files, source))

PRED_ROOT <- "/home/sergej/Schreibtisch/program/proportion_decon_benchmark/methods_python/run_meth_realbulk/output"
GT_DIR <- "/home/sergej/Schreibtisch/program/10_compare_deconvolution_methods/analysis/data_derived/real_bulk_pbmc_8k/bulk/rds_files"
OUT_DIR <- Sys.getenv("PICP_OUT_DIR", "/home/sergej/Schreibtisch/program/proportion_decon_benchmark/calculate_metrics/output/picp_realbulk")
QUASAR_FIT_DIR <- Sys.getenv("QUASAR_FIT_DIR", "/home/sergej/Schreibtisch/real_bulk/quasar_predictions")

LEVELS <- seq(0, 1, by = 0.01)
WIDTH_STEP <- 0.05
RNASIEVE_CI_LEVELS <- c(80, 90, 95)

METHOD_COLS <- c("QUASAR" = "#332288", "MEAD" = "#44AA99", "RNA-Sieve" = "#882255")
METHOD_ORDER <- names(METHOD_COLS)
BASE_PT <- 9
FIG_DPI <- 300
AXIS_BREAKS <- seq(0, 1, by = 0.1)

# Same labels and order as compute_metrics_realbulk.R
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
# Same marking as compute_metrics_realbulk.R
MICROARRAY_DATASETS <- c("gse107990", "gse65133")
MICROARRAY_LABEL_COLOUR <- "#5B2182"

# ---------------------------------------------------------------------------
# IO
# ---------------------------------------------------------------------------

read_mat <- function(path) {
  df <- utils::read.delim(path, check.names = FALSE, stringsAsFactors = FALSE)
  m <- as.matrix(df[, -1, drop = FALSE])
  rownames(m) <- as.character(df[[1]])
  storage.mode(m) <- "double"
  m
}

# Dataset IDs are matched case-insensitively on the exact file prefix, so that
# sdy67 and SDY67_scaden never pick up each other's files.
find_file <- function(dir, ds, suffix) {
  files <- list.files(file.path(PRED_ROOT, dir), full.names = TRUE)
  hit <- files[tolower(basename(files)) == tolower(paste0(ds, suffix))]
  if (length(hit) != 1L) stop("Expected one file ", ds, suffix, " in ", dir, ", found ", length(hit))
  hit
}

read_truth <- function(ds) {
  f <- list.files(GT_DIR, full.names = TRUE)
  f <- f[tolower(basename(f)) == tolower(paste0(ds, ".rds"))]
  as.matrix(readRDS(f)$ground_truth_proportions)
}

# The fit object carries the ensemble members needed for QUASAR's Monte Carlo
# predictive draws. It must reproduce the mean TSV the accuracy metrics use.
read_quasar_fit <- function(ds) {
  f <- list.files(QUASAR_FIT_DIR, full.names = TRUE)
  f <- f[tolower(basename(f)) == tolower(paste0(ds, "_quasar.rds"))]
  if (length(f) != 1L) stop("QUASAR fit for ", ds, " not found in ", QUASAR_FIT_DIR)
  fit <- readRDS(f)
  tsv <- read_mat(find_file("quasar/mean", ds, "_quasar_mean.tsv"))
  m <- as.matrix(fit$cell_proportions)
  s <- intersect(rownames(m), rownames(tsv)); ct <- intersect(colnames(m), colnames(tsv))
  diff <- if (length(s) && length(ct)) max(abs(m[s, ct] - tsv[s, ct])) else NA_real_
  if (!is.finite(diff) || diff > 1e-5 || length(s) != nrow(tsv) || length(ct) != ncol(tsv)) {
    stop(ds, ": QUASAR fit does not match quasar/mean (max difference ", signif(diff, 3), ")")
  }
  fit
}

read_mead <- function(ds) {
  list(mean = read_mat(find_file("mead_hpc/mean", ds, "_mead_mean.tsv")),
       sd   = read_mat(find_file("mead_hpc/standard_error", ds, "_mead_se.tsv")))
}

rnasieve_sd_from_ci <- function(mean, ci_files, eps = 1e-9) {
  sd <- matrix(NA_real_, nrow(mean), ncol(mean), dimnames = dimnames(mean))
  bound <- matrix(0, nrow(mean), ncol(mean), dimnames = dimnames(mean))
  for (lv in names(ci_files)) {
    ci <- utils::read.delim(ci_files[[lv]], check.names = FALSE, stringsAsFactors = FALSE)
    ci <- ci[ci$sample %in% rownames(mean) & ci$celltype %in% colnames(mean), ]
    idx <- cbind(match(ci$sample, rownames(mean)), match(ci$celltype, colnames(mean)))
    p <- mean[idx]
    z <- stats::qnorm(1 - ci$sig / 2)
    half <- ifelse(ci$upper < 1 - eps, ci$upper - p, ifelse(ci$lower > eps, p - ci$lower, NA_real_))
    est <- half / z
    fill <- is.na(sd[idx]) & is.finite(est)
    sd[idx[fill, , drop = FALSE]] <- est[fill]
    bound[idx] <- pmax(bound[idx], pmax(p, 1 - p) / z)
  }
  clipped <- is.na(sd) & is.finite(mean)
  sd[clipped] <- bound[clipped]
  list(sd = sd, n_clipped = sum(clipped))
}

read_rnasieve <- function(ds) {
  mean <- read_mat(find_file("rna_sieve/predictions", ds, "_rnasieve_realdata_proportions.tsv"))
  files <- setNames(vapply(RNASIEVE_CI_LEVELS, function(l)
    find_file("rna_sieve/confidence_intervals", ds, sprintf("_rnasieve_realdata_ci_%d.tsv", l)), ""),
    RNASIEVE_CI_LEVELS)
  s <- rnasieve_sd_from_ci(mean, files)
  list(mean = mean, sd = s$sd, n_clipped = s$n_clipped)
}

# ---------------------------------------------------------------------------
# Scoring
# ---------------------------------------------------------------------------

# Restrict every matrix to the samples and cell types shared by the truth and
# all three methods, in the truth's order.
align_all <- function(gt, mats) {
  rn <- Reduce(intersect, c(list(rownames(gt)), lapply(mats, rownames)))
  cn <- Reduce(intersect, c(list(colnames(gt)), lapply(mats, colnames)))
  if (!length(rn) || !length(cn)) stop("No shared samples or cell types")
  rn <- rownames(gt)[rownames(gt) %in% rn]
  cn <- colnames(gt)[colnames(gt) %in% cn]
  list(rows = rn, cols = cn)
}

score_dataset <- function(ds) {
  gt  <- read_truth(ds)
  fit <- read_quasar_fit(ds)
  md  <- read_mead(ds)
  rs  <- read_rnasieve(ds)

  q_mean <- as.matrix(fit$cell_proportions)
  a <- align_all(gt, list(q_mean, md$mean, md$sd, rs$mean, rs$sd))
  # The predictive draws cover every sample and cell type of the fit, so the
  # scored set must be exactly the fit's; all other matrices follow its order.
  if (!setequal(a$rows, rownames(q_mean)) || !setequal(a$cols, colnames(q_mean)))
    stop(ds, ": truth / MEAD / RNA-Sieve do not cover the same samples and cell types as the QUASAR fit")
  rows <- rownames(q_mean); cols <- colnames(q_mean)
  sb <- function(m) m[rows, cols, drop = FALSE]

  res <- quasar_picp_curve(
    quasar = fit, gt = sb(gt),
    methods = list("MEAD" = list(mean = sb(md$mean), sd = sb(md$sd)),
                   "RNA-Sieve" = list(mean = sb(rs$mean), sd = sb(rs$sd))),
    cell_type = "all", interval = "pi", levels = LEVELS,
    width = TRUE, width_step = WIDTH_STEP, return_data = TRUE, progress = FALSE, na_quiet = TRUE)
  rm(fit)
  invisible(gc(verbose = FALSE))

  list(
    curve = res$curve |> dplyr::mutate(dataset = ds),
    width = res$width_table |> dplyr::mutate(dataset = ds),
    na = res$na |> dplyr::mutate(dataset = ds),
    rnasieve_clipped = data.frame(dataset = ds, n_clipped = rs$n_clipped,
                                  n_total = sum(is.finite(rs$mean)))
  )
}


# ---------------------------------------------------------------------------
# Run all datasets
# ---------------------------------------------------------------------------

gt_files <- list.files(GT_DIR, pattern = "\\.rds$", ignore.case = TRUE)
datasets <- tools::file_path_sans_ext(gt_files)
datasets <- datasets[order(match(tolower(datasets), names(DATASET_LABELS)))]
results <- lapply(datasets, function(ds) {
  message("[PICP] ", ds)
  score_dataset(ds)
})
curve <- dplyr::bind_rows(lapply(results, `[[`, "curve"))
width <- dplyr::bind_rows(lapply(results, `[[`, "width"))

method_name <- function(x) ifelse(grepl("^QUASAR", as.character(x)), "QUASAR", as.character(x))
ds_factor <- function(x) {
  key <- tolower(x)
  lab <- ifelse(key %in% names(DATASET_LABELS), DATASET_LABELS[key], x)
  factor(lab, levels = unname(DATASET_LABELS))
}

curve <- curve |> dplyr::mutate(method = factor(method_name(method), levels = METHOD_ORDER),
                                ds = ds_factor(dataset))
width <- width |> dplyr::filter(cell_type == "All") |>
  dplyr::mutate(method = factor(method_name(method), levels = METHOD_ORDER), ds = ds_factor(dataset))

# ---------------------------------------------------------------------------
# Figures (no titles or captions)
#   main:          the three most widely used benchmarks (2x3)
#   supplementary: the remaining five datasets (2x5)
# Columns = datasets (named once, above the top row); row 1 = PICP curve,
# row 2 = mean interval width; each row shares its y axis.
# ---------------------------------------------------------------------------

MAIN_DATASETS <- c("gse107011", "gse65133", "sdy67_scaden")
SUPP_DATASETS <- setdiff(names(DATASET_LABELS), MAIN_DATASETS)

theme_fig <- ggplot2::theme_bw(base_size = BASE_PT) +
  ggplot2::theme(
    aspect.ratio = 1,
    panel.grid.minor = ggplot2::element_blank(),
    panel.grid.major = ggplot2::element_line(colour = "grey92", linewidth = 0.3),
    axis.text = ggplot2::element_text(colour = "black", size = BASE_PT - 2),
    axis.text.x = ggplot2::element_text(angle = 90, vjust = 0.5, hjust = 1),
    strip.background = ggplot2::element_rect(fill = "grey92", colour = NA),
    strip.text = ggplot2::element_text(face = "bold"),
    legend.position = "bottom",
    legend.title = ggplot2::element_blank(),
    legend.key.width = grid::unit(1.2, "lines")
  )

pct <- function(f) f(labels = scales::percent, breaks = AXIS_BREAKS, limits = c(0, 1), expand = c(0.01, 0.01))

# Top row: dataset names as strips, no x axis (shared with the row below).
picp_row <- function(d) {
  ggplot2::ggplot(d, ggplot2::aes(level, picp, colour = method)) +
    ggplot2::geom_abline(slope = 1, intercept = 0, linetype = 2, colour = "grey45", linewidth = 0.4) +
    ggplot2::geom_line(linewidth = 0.6) +
    ggplot2::scale_colour_manual(values = METHOD_COLS, drop = FALSE) +
    pct(ggplot2::scale_x_continuous) + pct(ggplot2::scale_y_continuous) +
    ggplot2::facet_wrap(~ds, nrow = 1) +
    ggplot2::labs(x = NULL, y = "Observed coverage (PICP)") +
    theme_fig +
    ggplot2::theme(axis.text.x = ggplot2::element_blank(), axis.ticks.x = ggplot2::element_blank())
}

# Bottom row: no strips (the column is named above), x axis shown.
width_row <- function(d) {
  ggplot2::ggplot(d, ggplot2::aes(level, mean, colour = method)) +
    ggplot2::geom_line(linewidth = 0.6) +
    ggplot2::geom_point(size = 0.9, show.legend = FALSE) +
    ggplot2::scale_colour_manual(values = METHOD_COLS, drop = FALSE) +
    pct(ggplot2::scale_x_continuous) +
    ggplot2::scale_y_continuous(limits = c(0, 1), breaks = AXIS_BREAKS, expand = c(0.01, 0.01)) +
    ggplot2::facet_wrap(~ds, nrow = 1) +
    ggplot2::labs(x = "Nominal coverage", y = "Mean interval width") +
    theme_fig +
    ggplot2::theme(strip.text = ggplot2::element_blank(), strip.background = ggplot2::element_blank())
}

grid_figure <- function(keys) {
  keep <- unname(DATASET_LABELS[keys])
  cu <- curve |> dplyr::filter(ds %in% keep) |> dplyr::mutate(ds = factor(ds, levels = keep))
  wi <- width |> dplyr::filter(ds %in% keep) |> dplyr::mutate(ds = factor(ds, levels = keep))
  (picp_row(cu) / width_row(wi)) +
    patchwork::plot_layout(guides = "collect") &
    ggplot2::theme(legend.position = "bottom")
}

# Colour the microarray panel labels purple and bold on the rendered grob, as
# colour_dataset_labels() in compute_metrics_realbulk.R does.
microarray_labels <- unname(DATASET_LABELS[MICROARRAY_DATASETS])
colour_dataset_labels <- function(grob) {
  if (inherits(grob, "text")) {
    labels <- as.character(grob$label)
    hit <- labels %in% microarray_labels
    if (any(hit)) {
      cols <- rep(if (is.null(grob$gp$col)) "black" else grob$gp$col, length.out = length(labels))
      cols[hit] <- MICROARRAY_LABEL_COLOUR
      grob$gp$col <- cols
      fonts <- rep(if (is.null(grob$gp$font)) 1L else grob$gp$font, length.out = length(labels))
      fonts[hit] <- 2L
      grob$gp$font <- fonts
    }
  }
  if (!is.null(grob$grobs)) grob$grobs <- lapply(grob$grobs, colour_dataset_labels)
  if (!is.null(grob$children)) grob$children <- do.call(grid::gList, lapply(grob$children, colour_dataset_labels))
  grob
}

save_figure <- function(plot, name, width, height) {
  dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)
  grDevices::pdf(file = NULL, width = width, height = height)
  grob <- tryCatch(patchwork::patchworkGrob(plot), finally = grDevices::dev.off())
  grob <- colour_dataset_labels(grob)
  pdf_device <- if (isTRUE(capabilities("cairo"))) grDevices::cairo_pdf else grDevices::pdf
  ggplot2::ggsave(file.path(OUT_DIR, paste0(name, ".pdf")), grob, width = width, height = height, device = pdf_device, bg = "white")
  ggplot2::ggsave(file.path(OUT_DIR, paste0(name, ".png")), grob, width = width, height = height, dpi = FIG_DPI, bg = "white")
  ggplot2::ggsave(file.path(OUT_DIR, paste0(name, ".tiff")), grob, width = width, height = height, dpi = FIG_DPI,
                  compression = "lzw", bg = "white")
  message("[DONE] ", file.path(OUT_DIR, name), ".{pdf,png,tiff}")
}

save_figure(grid_figure(MAIN_DATASETS), "picp_width_realbulk_main", 8.0, 5.9)
save_figure(grid_figure(SUPP_DATASETS), "picp_width_realbulk_supplementary", 12.4, 5.6)

at95 <- curve |> dplyr::filter(abs(level - 0.95) < 1e-9) |> dplyr::select(dataset, method, picp)
w95 <- width |> dplyr::filter(abs(level - 0.95) < 1e-9) |> dplyr::select(dataset, method, width = mean)
print(as.data.frame(dplyr::left_join(at95, w95, by = c("dataset", "method"))), digits = 3, row.names = FALSE)
