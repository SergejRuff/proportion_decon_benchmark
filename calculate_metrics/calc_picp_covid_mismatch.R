#!/usr/bin/env Rscript
# Mismatch version of calc_picp_covid_pb.R: COVID pseudobulks deconvolved with
# the healthy-only reference (methods_python/covid_healthy_mismatch). Identical
# scoring and figures; only inputs, RNA-Sieve file names and outputs differ.
# Scores QUASAR with domain adaptation (default) and QUASAR without domain adaptation
# (quasar_mismatch_noadapt.R: no MixUp consistency, no OT alignment) next to MEAD and RNA-Sieve.

suppressPackageStartupMessages({
  library(torch)
  library(ggplot2)
  library(dplyr)
  library(patchwork)
})

quasar_files <- list.files("/home/sergej/Schreibtisch/program/quasar/R", pattern = "\\.R$", full.names = TRUE)
invisible(lapply(quasar_files, source))

PRED_ROOT <- "/home/sergej/Schreibtisch/program/proportion_decon_benchmark/methods_python/covid_healthy_mismatch/output"
QUASAR_FIT_DIR <- Sys.getenv("QUASAR_FIT_DIR", "/home/sergej/Schreibtisch/quasar_mismatch/quasar_predictions")
QUASAR_NOADAPT_FIT_DIR <- Sys.getenv("QUASAR_NOADAPT_FIT_DIR", "/home/sergej/Schreibtisch/quasar_mismatch/quasar_predictions_noadapt")
NOADAPT_NAME <- "QUASAR (no adapt.)"
GT_DIR <- "/home/sergej/Schreibtisch/program/10_compare_deconvolution_methods/analysis/data_derived/covid_immune_atlas/pseudo_bulk_all"
OUT_DIR <- Sys.getenv("PICP_OUT_DIR", "/home/sergej/Schreibtisch/program/proportion_decon_benchmark/calculate_metrics/output/picp_covid_mismatch")
DATASETS <- strsplit(Sys.getenv("PICP_DATASETS", paste0("pseudobulk_run_", 1:10, collapse = ",")), ",")[[1]]

LEVELS <- seq(0, 1, by = 0.01)
WIDTH_STEP <- 0.05
RNASIEVE_CI_LEVELS <- c(80, 90, 95)

METHOD_COLS <- c("QUASAR" = "#332288", "QUASAR (no adapt.)" = "#9C93D6", "MEAD" = "#44AA99", "RNA-Sieve" = "#882255")
METHOD_ORDER <- names(METHOD_COLS)
BASE_PT <- 9
FIG_DPI <- 300
AXIS_BREAKS <- seq(0, 1, by = 0.05)

CELLTYPE_LABELS <- c(
  "B cell" = "B cell", "CD4 T cell" = "CD4 T cell", "CD8 T cell" = "CD8 T cell",
  "natural killer cell" = "NK cell", "classical monocyte" = "Classical monocyte",
  "non-classical monocyte" = "Non-classical monocyte", "conventional dendritic cell" = "Conventional DC",
  "plasmablast" = "Plasmablast", "platelet" = "Platelet", "neutrophil" = "Neutrophil"
)

read_mat <- function(path) {
  df <- utils::read.delim(path, check.names = FALSE, stringsAsFactors = FALSE)
  m <- as.matrix(df[, -1, drop = FALSE])
  rownames(m) <- as.character(df[[1]])
  storage.mode(m) <- "double"
  m
}

read_truth <- function(ds) {
  as.matrix(readRDS(file.path(GT_DIR, paste0(ds, ".rds")))$ground_truth_proportions)
}

read_quasar_fit <- function(ds, fit_dir = QUASAR_FIT_DIR, tsv_dir = "quasar") {
  fit <- readRDS(file.path(fit_dir, paste0(ds, "_quasar.rds")))
  tsv <- read_mat(file.path(PRED_ROOT, tsv_dir, "mean", paste0(ds, "_quasar_mean.tsv")))
  m <- as.matrix(fit$cell_proportions)
  s <- intersect(rownames(m), rownames(tsv))
  ct <- intersect(colnames(m), colnames(tsv))
  diff <- if (length(s) && length(ct)) max(abs(m[s, ct] - tsv[s, ct])) else NA_real_
  if (!is.finite(diff) || diff > 1e-5) {
    stop(ds, ": QUASAR fit in ", fit_dir, " does not match ", basename(PRED_ROOT), "/", tsv_dir,
         "/mean (max difference ", signif(diff, 3), ")")
  }
  fit
}

read_mead <- function(ds) {
  mean <- read_mat(file.path(PRED_ROOT, "mead", "mean", paste0(ds, "_mead_mean.tsv")))
  se <- read_mat(file.path(PRED_ROOT, "mead", "standard_error", paste0(ds, "_mead_se.tsv")))
  list(mean = mean, sd = se[rownames(mean), colnames(mean), drop = FALSE])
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
  mean <- read_mat(file.path(PRED_ROOT, "rna_sieve", "mean", paste0(ds, "_rnasieve_covid_mismatch_proportions.tsv")))
  files <- setNames(file.path(PRED_ROOT, "rna_sieve", "confidence_intervals",
                              sprintf("%s_rnasieve_covid_mismatch_ci_%d.tsv", ds, RNASIEVE_CI_LEVELS)), RNASIEVE_CI_LEVELS)
  s <- rnasieve_sd_from_ci(mean, files)
  list(mean = mean, sd = s$sd, n_clipped = s$n_clipped)
}

score_dataset <- function(ds) {
  gt <- read_truth(ds)
  fit <- read_quasar_fit(ds)
  rs <- read_rnasieve(ds)
  methods <- list("MEAD" = read_mead(ds), "RNA-Sieve" = rs[c("mean", "sd")])
  res <- quasar_picp_curve(fit, gt = gt, methods = methods, cell_type = "both", interval = "pi", levels = LEVELS,
                           width = TRUE, width_step = WIDTH_STEP, return_data = TRUE, progress = FALSE,
                           na_quiet = TRUE)
  rm(fit)
  invisible(gc(verbose = FALSE))
  fit_na <- read_quasar_fit(ds, QUASAR_NOADAPT_FIT_DIR, "quasar_noadapt")
  res_na <- quasar_picp_curve(fit_na, gt = gt, cell_type = "both", interval = "pi", levels = LEVELS,
                              width = TRUE, width_step = WIDTH_STEP, return_data = TRUE, progress = FALSE,
                              na_quiet = TRUE, quasar_name = NOADAPT_NAME)
  rm(fit_na)
  invisible(gc(verbose = FALSE))
  list(
    curve = dplyr::bind_rows(res$all$curve, res$each$curve, res_na$all$curve, res_na$each$curve) |>
      dplyr::mutate(dataset = ds),
    width = dplyr::bind_rows(res$all$width_table, res_na$all$width_table) |> dplyr::mutate(dataset = ds),
    na = dplyr::bind_rows(res$all$na, res_na$all$na) |> dplyr::mutate(dataset = ds),
    rnasieve_clipped = data.frame(dataset = ds, n_clipped = rs$n_clipped, n_total = sum(is.finite(rs$mean)))
  )
}

FROM_CSV <- identical(toupper(Sys.getenv("PICP_FROM_CSV", "FALSE")), "TRUE")

if (FROM_CSV) {
  curve <- utils::read.csv(file.path(OUT_DIR, "picp_covid_mismatch_curves_per_dataset.csv"), stringsAsFactors = FALSE)
  width <- utils::read.csv(file.path(OUT_DIR, "width_covid_mismatch_per_dataset.csv"), stringsAsFactors = FALSE)
  na_report <- utils::read.csv(file.path(OUT_DIR, "picp_covid_mismatch_missing_values.csv"), stringsAsFactors = FALSE)
  clip_report <- utils::read.csv(file.path(OUT_DIR, "rnasieve_sd_clipped_entries.csv"), stringsAsFactors = FALSE)
} else {
  for (d in c(QUASAR_FIT_DIR, QUASAR_NOADAPT_FIT_DIR)) {
    missing_fits <- DATASETS[!file.exists(file.path(d, paste0(DATASETS, "_quasar.rds")))]
    if (length(missing_fits)) stop("QUASAR fit(s) not found in ", d, ": ", paste(missing_fits, collapse = ", "))
  }

  results <- lapply(DATASETS, function(ds) {
    message("[PICP] ", ds)
    score_dataset(ds)
  })

  curve <- dplyr::bind_rows(lapply(results, `[[`, "curve")) |> dplyr::distinct()
  width <- dplyr::bind_rows(lapply(results, `[[`, "width")) |> dplyr::distinct()
  na_report <- dplyr::bind_rows(lapply(results, `[[`, "na"))
  clip_report <- dplyr::bind_rows(lapply(results, `[[`, "rnasieve_clipped"))
}

method_name <- function(x) {
  x <- as.character(x)
  ifelse(grepl("no adapt", x, fixed = TRUE), NOADAPT_NAME, ifelse(grepl("^QUASAR", x), "QUASAR", x))
}
curve$method <- factor(method_name(curve$method), levels = METHOD_ORDER)
width$method <- factor(method_name(width$method), levels = METHOD_ORDER)

ct_order <- function(x) {
  present <- intersect(names(CELLTYPE_LABELS), unique(x))
  factor(unname(CELLTYPE_LABELS[x]), levels = unname(CELLTYPE_LABELS[present]))
}

band <- curve |>
  dplyr::group_by(method, cell_type, level) |>
  dplyr::summarise(median = stats::median(picp, na.rm = TRUE), q25 = stats::quantile(picp, 0.25, na.rm = TRUE),
                   q75 = stats::quantile(picp, 0.75, na.rm = TRUE), n_datasets = sum(is.finite(picp)),
                   .groups = "drop")

theme_fig <- ggplot2::theme_bw(base_size = BASE_PT) +
  ggplot2::theme(
    panel.grid.minor = ggplot2::element_blank(),
    panel.grid.major = ggplot2::element_line(colour = "grey92", linewidth = 0.3),
    axis.text = ggplot2::element_text(colour = "black", size = BASE_PT - 2.5),
    axis.text.x = ggplot2::element_text(angle = 90, vjust = 0.5, hjust = 1),
    strip.background = ggplot2::element_rect(fill = "grey92", colour = NA),
    strip.text = ggplot2::element_text(face = "bold"),
    legend.position = "bottom",
    legend.title = ggplot2::element_blank(),
    legend.key.width = grid::unit(1.2, "lines")
  )

pct_axis <- function(axis = c("x", "y")) {
  axis <- match.arg(axis)
  f <- if (axis == "x") ggplot2::scale_x_continuous else ggplot2::scale_y_continuous
  f(labels = scales::percent, breaks = AXIS_BREAKS, limits = c(0, 1), expand = c(0.01, 0.01))
}

picp_panel <- function(df, per_dataset) {
  ggplot2::ggplot(df, ggplot2::aes(x = level, y = median, colour = method, fill = method)) +
    ggplot2::geom_abline(slope = 1, intercept = 0, linetype = 2, colour = "grey45", linewidth = 0.4) +
    ggplot2::geom_line(data = per_dataset, ggplot2::aes(y = picp, group = interaction(method, dataset)),
                       linewidth = 0.25, alpha = 0.35, show.legend = FALSE) +
    ggplot2::geom_ribbon(ggplot2::aes(ymin = q25, ymax = q75), alpha = 0.22, colour = NA, show.legend = FALSE) +
    ggplot2::geom_line(linewidth = 0.6) +
    ggplot2::scale_colour_manual(values = METHOD_COLS, drop = FALSE) +
    ggplot2::scale_fill_manual(values = METHOD_COLS, drop = FALSE) +
    pct_axis("x") + pct_axis("y") +
    ggplot2::coord_equal() +
    ggplot2::labs(x = "Nominal coverage", y = "Observed coverage (PICP)") +
    theme_fig
}

width_panel <- function(df) {
  dodge <- WIDTH_STEP * 0.62
  med <- df |>
    dplyr::group_by(dplyr::across(dplyr::any_of(c("method", "level", "ct")))) |>
    dplyr::summarise(median = stats::median(mean, na.rm = TRUE), .groups = "drop")
  ggplot2::ggplot(df, ggplot2::aes(x = level, y = mean, colour = method)) +
    ggplot2::geom_line(data = med, ggplot2::aes(y = median), linewidth = 0.7) +
    ggplot2::geom_boxplot(ggplot2::aes(group = interaction(method, level), fill = method),
                          position = ggplot2::position_dodge(width = dodge), width = dodge * 0.9,
                          alpha = 0.25, linewidth = 0.3, outlier.size = 0.5, outlier.stroke = 0, show.legend = FALSE) +
    ggplot2::scale_colour_manual(values = METHOD_COLS, drop = FALSE) +
    ggplot2::scale_fill_manual(values = METHOD_COLS, drop = FALSE) +
    ggplot2::scale_x_continuous(labels = scales::percent, breaks = AXIS_BREAKS,
                                limits = c(-WIDTH_STEP / 2, 1 + WIDTH_STEP / 2), expand = c(0, 0)) +
    ggplot2::scale_y_continuous(limits = c(0, 1), breaks = AXIS_BREAKS, expand = c(0.01, 0.01)) +
    ggplot2::labs(x = "Nominal coverage", y = "Mean interval width per dataset") +
    theme_fig
}

p_all_picp <- picp_panel(dplyr::filter(band, cell_type == "All"), dplyr::filter(curve, cell_type == "All"))
p_all_width <- width_panel(dplyr::filter(width, cell_type == "All")) +
  ggplot2::guides(colour = "none", fill = "none")
fig_overall <- (p_all_picp | p_all_width) +
  patchwork::plot_layout(widths = c(1, 1.15), guides = "collect") +
  patchwork::plot_annotation(tag_levels = "A") &
  ggplot2::theme(legend.position = "bottom", plot.tag = ggplot2::element_text(face = "bold", size = BASE_PT + 2))

ct_band <- dplyr::filter(band, cell_type != "All") |> dplyr::mutate(ct = ct_order(cell_type))
ct_curve <- dplyr::filter(curve, cell_type != "All") |> dplyr::mutate(ct = ct_order(cell_type))
fig_ct_picp <- picp_panel(ct_band, ct_curve) +
  ggplot2::facet_wrap(~ct, ncol = 5) +
  ggplot2::theme()

ct_width <- dplyr::filter(width, cell_type != "All") |> dplyr::mutate(ct = ct_order(cell_type))
fig_ct_width <- width_panel(ct_width) +
  ggplot2::facet_wrap(~ct, ncol = 5) +
  ggplot2::theme()

save_figure <- function(plot, name, width, height) {
  dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)
  pdf_device <- if (isTRUE(capabilities("cairo"))) grDevices::cairo_pdf else grDevices::pdf
  ggplot2::ggsave(file.path(OUT_DIR, paste0(name, ".pdf")), plot, width = width, height = height, device = pdf_device, bg = "white")
  ggplot2::ggsave(file.path(OUT_DIR, paste0(name, ".png")), plot, width = width, height = height, dpi = FIG_DPI, bg = "white")
  ggplot2::ggsave(file.path(OUT_DIR, paste0(name, ".tiff")), plot, width = width, height = height, dpi = FIG_DPI,
                  compression = "lzw", bg = "white")
  message("[DONE] ", file.path(OUT_DIR, name), ".{pdf,png,tiff}")
}

save_figure(fig_overall, "picp_covid_mismatch_overall", 10, 4.8)
save_figure(fig_ct_picp, "picp_covid_mismatch_per_celltype", 10, 5.6)
save_figure(fig_ct_width, "width_covid_mismatch_per_celltype", 11, 5.6)

if (!FROM_CSV) {
  utils::write.csv(curve, file.path(OUT_DIR, "picp_covid_mismatch_curves_per_dataset.csv"), row.names = FALSE)
  utils::write.csv(band, file.path(OUT_DIR, "picp_covid_mismatch_median_iqr.csv"), row.names = FALSE)
  utils::write.csv(width, file.path(OUT_DIR, "width_covid_mismatch_per_dataset.csv"), row.names = FALSE)
  utils::write.csv(na_report, file.path(OUT_DIR, "picp_covid_mismatch_missing_values.csv"), row.names = FALSE)
  utils::write.csv(clip_report, file.path(OUT_DIR, "rnasieve_sd_clipped_entries.csv"), row.names = FALSE)
}

at95_ct <- band[abs(band$level - 0.95) < 1e-9 & grepl("^QUASAR", band$method), c("method", "cell_type", "median")]
print(as.data.frame(tidyr::pivot_wider(at95_ct, names_from = method, values_from = median)), digits = 3, row.names = FALSE)
at95 <- band[abs(band$level - 0.95) < 1e-9 & band$cell_type == "All", ]
w95 <- width[abs(width$level - 0.95) < 1e-9 & width$cell_type == "All", ] |>
  dplyr::group_by(method) |>
  dplyr::summarise(median_width = stats::median(mean), .groups = "drop")
print(as.data.frame(dplyr::left_join(at95, w95, by = "method")), digits = 3, row.names = FALSE)
print(as.data.frame(clip_report), row.names = FALSE)
