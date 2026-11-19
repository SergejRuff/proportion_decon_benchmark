#!/usr/bin/env Rscript
## =====================================================================
## Does QUASAR separate epistemic and aleatoric uncertainty?
## Change one source of uncertainty at a time and check that only the matching
## component responds.
##
##   A  label noise kappa (20, 50, 100; all training mixtures):
##        aleatoric should fall like f0 (1 - f0) / (kappa + 1), epistemic stay flat
##   B  training size n (kappa = 50):
##        epistemic should fall (roughly 1/n), aleatoric stay flat
##   C  cohort shift (same test pseudobulks; healthy-only vs full reference):
##        epistemic should grow, aleatoric stay roughly the same
##   D  95% coverage: CI against the true composition f0, PI against a fresh label y
##
## Inputs
##   results_comp_k<kappa>[_n<N>]/summary.csv  from plot_ci_benchmark.R (CI_KAPPA / CI_N_TRAIN)
##   quasar variance TSVs of the matched and mismatch pseudobulk benchmarks (panel C)
## Output: <CI_DIR>/results_separation/ (figure as pdf/png/tiff, tables as csv)
## Usage:  CI_DIR=/home/sergej/Schreibtisch/benchmark_ci Rscript summarize_uncertainty_separation.R
## Panels whose inputs are missing are left out.
## =====================================================================
options(stringsAsFactors = FALSE)
suppressPackageStartupMessages({
  library(ggplot2)
  library(patchwork)
})

PROJ    <- Sys.getenv("CI_PROJ", "/mnt/ceph-hdd/cold/nhr_ni_starter_26854/bulk_deconvolution")
CI_DIR  <- Sys.getenv("CI_DIR", file.path(PROJ, "data/data_derived/benchmark_ci"))
OUT_DIR <- Sys.getenv("SEPARATION_OUT_DIR", file.path(CI_DIR, "results_separation"))
KAPPAS  <- as.numeric(strsplit(Sys.getenv("SEPARATION_KAPPAS", "20,50,100"), ",")[[1]])
N_KAPPA <- as.numeric(Sys.getenv("SEPARATION_N_KAPPA", "50"))
BENCH   <- "/home/sergej/Schreibtisch/program/proportion_decon_benchmark/methods_python"
SHIFT_DIRS <- c(
  matched            = Sys.getenv("SHIFT_MATCHED_DIR",  file.path(BENCH, "output/output_cov_pb/quasar/variance")),
  mismatch           = Sys.getenv("SHIFT_MISMATCH_DIR", file.path(BENCH, "covid_healthy_mismatch/output/quasar/variance")),
  mismatch_noadapt   = Sys.getenv("SHIFT_NOADAPT_DIR",  file.path(BENCH, "covid_healthy_mismatch/output/quasar_noadapt/variance"))
)
dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)

COMP_COLS <- c(Epistemic = "#1b6ca8", Aleatoric = "#c0392b")
SRC_LT    <- c(QUASAR = "solid", Truth = "22")
base <- theme_classic(base_size = 11) +
  theme(legend.position = "bottom", strip.background = element_blank(), strip.text = element_text(face = "bold"))
plain <- function(x) format(x, trim = TRUE, drop0trailing = TRUE, scientific = FALSE, big.mark = ",")

## ---------------------------------------------------------------------
## Collect the per-run summaries
## ---------------------------------------------------------------------
read_summary <- function(dir) {
  f <- file.path(CI_DIR, dir, "summary.csv")
  if (!file.exists(f)) return(NULL)
  s <- utils::read.csv(f)
  need <- c("kappa", "n_train", "median_epistemic_var", "median_aleatoric_var")
  if (!all(need %in% names(s))) {
    warning(f, " predates the separation columns; rerun plot_ci_benchmark.R for it")
    return(NULL)
  }
  cbind(run = dir, s)
}
dirs <- list.files(CI_DIR, pattern = "^results_comp_k[0-9.]+(_n[0-9]+)?$")
runs <- do.call(rbind, lapply(dirs, read_summary))
if (is.null(runs)) runs <- data.frame()
if (nrow(runs)) {
  runs$sweep_n <- grepl("_n[0-9]+$", runs$run)
  utils::write.csv(runs, file.path(OUT_DIR, "separation_runs.csv"), row.names = FALSE)
  message("Runs found: ", paste(runs$run, collapse = ", "))
} else message("No results_comp_k* summaries found under ", CI_DIR)

full_n <- if (nrow(runs)) max(runs$n_train) else NA
kappa_runs <- if (nrow(runs)) runs[runs$n_train == full_n & runs$kappa %in% KAPPAS, ] else runs
n_runs     <- if (nrow(runs)) runs[runs$kappa == N_KAPPA, ] else runs

long_components <- function(d, x) {
  if (!nrow(d)) return(NULL)
  rbind(
    data.frame(x = d[[x]], component = "Epistemic", source = "QUASAR", value = d$median_epistemic_var),
    data.frame(x = d[[x]], component = "Epistemic", source = "Truth",  value = d$median_empirical_var),
    data.frame(x = d[[x]], component = "Aleatoric", source = "QUASAR", value = d$median_aleatoric_var),
    data.frame(x = d[[x]], component = "Aleatoric", source = "Truth",  value = d$median_true_aleatoric_var))
}

panel_sweep <- function(d, xlab) {
  d$component <- factor(d$component, levels = names(COMP_COLS))
  ggplot(d, aes(x, value, colour = component, linetype = source, shape = source)) +
    geom_line(linewidth = 0.8) + geom_point(size = 2.2) +
    scale_x_log10(breaks = sort(unique(d$x)), labels = plain) +
    scale_y_log10(labels = function(v) format(v, scientific = TRUE, digits = 2)) +
    scale_colour_manual(values = COMP_COLS, name = NULL) +
    scale_linetype_manual(values = SRC_LT, name = NULL,
                          labels = c(QUASAR = "QUASAR estimate", Truth = "True value")) +
    scale_shape_manual(values = c(QUASAR = 16, Truth = 1), name = NULL,
                       labels = c(QUASAR = "QUASAR estimate", Truth = "True value")) +
    labs(x = xlab, y = "Median variance (log scale)") + base
}

## elasticities: slope of log(variance) on log(kappa + 1) and on log(n)
slope <- function(y, x) if (length(unique(x)) >= 2) unname(stats::coef(stats::lm(log(y) ~ log(x)))[2]) else NA_real_
sens <- data.frame(
  factor = c("label noise: log(kappa + 1)", "label noise: log(kappa + 1)", "training size: log(n)", "training size: log(n)"),
  component = c("Epistemic", "Aleatoric", "Epistemic", "Aleatoric"),
  expected_slope = c(0, -1, -1, 0),
  quasar_slope = c(
    if (nrow(kappa_runs)) slope(kappa_runs$median_epistemic_var, kappa_runs$kappa + 1) else NA,
    if (nrow(kappa_runs)) slope(kappa_runs$median_aleatoric_var, kappa_runs$kappa + 1) else NA,
    if (nrow(n_runs)) slope(n_runs$median_epistemic_var, n_runs$n_train) else NA,
    if (nrow(n_runs)) slope(n_runs$median_aleatoric_var, n_runs$n_train) else NA),
  true_slope = c(
    if (nrow(kappa_runs)) slope(kappa_runs$median_empirical_var, kappa_runs$kappa + 1) else NA,
    if (nrow(kappa_runs)) slope(kappa_runs$median_true_aleatoric_var, kappa_runs$kappa + 1) else NA,
    if (nrow(n_runs)) slope(n_runs$median_empirical_var, n_runs$n_train) else NA,
    if (nrow(n_runs)) slope(n_runs$median_true_aleatoric_var, n_runs$n_train) else NA))
utils::write.csv(sens, file.path(OUT_DIR, "separation_sensitivity_slopes.csv"), row.names = FALSE)

## ---------------------------------------------------------------------
## Cohort shift: paired per (sample, cell type) on the same test pseudobulks
## ---------------------------------------------------------------------
read_var <- function(dir, ds, comp) {
  f <- file.path(dir, paste0(ds, "_quasar_", comp, "_variance.tsv"))
  if (!file.exists(f)) return(NULL)
  t <- utils::read.delim(f, check.names = FALSE)
  m <- as.matrix(t[, -1, drop = FALSE]); rownames(m) <- t[[1]]; m
}
shift_rows <- list()
if (all(dir.exists(SHIFT_DIRS[c("matched", "mismatch")]))) {
  datasets <- sub("_quasar_epistemic_variance\\.tsv$", "",
                  list.files(SHIFT_DIRS[["matched"]], pattern = "_quasar_epistemic_variance\\.tsv$"))
  for (ds in datasets) for (comp in c("epistemic", "dirichlet")) {
    ref <- read_var(SHIFT_DIRS[["matched"]], ds, comp)
    for (cond in setdiff(names(SHIFT_DIRS), "matched")) {
      if (!dir.exists(SHIFT_DIRS[[cond]])) next
      alt <- read_var(SHIFT_DIRS[[cond]], ds, comp)
      if (is.null(ref) || is.null(alt)) next
      s <- intersect(rownames(ref), rownames(alt)); ct <- intersect(colnames(ref), colnames(alt))
      r <- alt[s, ct, drop = FALSE] / pmax(ref[s, ct, drop = FALSE], 1e-12)
      shift_rows[[length(shift_rows) + 1L]] <- data.frame(
        dataset = ds, condition = cond, component = if (comp == "epistemic") "Epistemic" else "Aleatoric",
        cell_type = rep(ct, each = length(s)), log2_ratio = log2(as.vector(r)))
    }
  }
}
shift <- do.call(rbind, shift_rows)
if (!is.null(shift)) {
  shift <- shift[is.finite(shift$log2_ratio), ]
  shift_sum <- stats::aggregate(log2_ratio ~ condition + component + cell_type, shift,
                                function(v) c(median = stats::median(v), q25 = stats::quantile(v, 0.25, names = FALSE),
                                              q75 = stats::quantile(v, 0.75, names = FALSE)))
  shift_sum <- do.call(data.frame, shift_sum)
  names(shift_sum) <- sub("^log2_ratio\\.", "log2_ratio_", names(shift_sum))
  utils::write.csv(shift_sum, file.path(OUT_DIR, "separation_shift_ratios.csv"), row.names = FALSE)
} else message("Shift inputs not found; panel C is left out")

panel_shift <- function(d) {
  d$component <- factor(d$component, levels = names(COMP_COLS))
  d$condition <- factor(d$condition, levels = c("mismatch", "mismatch_noadapt"),
                        labels = c("With adaptation", "Without adaptation"))
  ggplot(d, aes(component, log2_ratio, fill = component)) +
    geom_hline(yintercept = 0, linetype = 2, colour = "grey40") +
    geom_boxplot(outlier.shape = NA, width = 0.6, alpha = 0.75) +
    facet_wrap(~condition, nrow = 1) +
    scale_fill_manual(values = COMP_COLS, guide = "none") +
    scale_y_continuous(breaks = seq(-4, 8, 1), labels = function(v) plain(2^v)) +
    coord_cartesian(ylim = stats::quantile(d$log2_ratio, c(0.02, 0.98))) +
    labs(x = NULL, y = "Variance, shifted / matched cohort (log scale)") + base
}

## ---------------------------------------------------------------------
## Coverage at 95%
## ---------------------------------------------------------------------
panel_coverage <- function(runs) {
  d <- rbind(
    data.frame(sweep = "Label noise", x = runs$kappa, n = runs$n_train, sweep_n = runs$sweep_n,
               interval = "CI vs true composition", coverage = runs$coverage_CI_f0_nonzero),
    data.frame(sweep = "Label noise", x = runs$kappa, n = runs$n_train, sweep_n = runs$sweep_n,
               interval = "PI vs new label", coverage = runs$coverage_PI_y_nonzero))
  kd <- d[d$n == max(d$n) & d$x %in% KAPPAS, ]
  kd$sweep <- "Label-noise precision κ"
  kd$xlab <- plain(kd$x)
  nd <- d[d$x == N_KAPPA, ]; nd$sweep <- paste0("Training mixtures n (κ = ", N_KAPPA, ")"); nd$xlab <- plain(nd$n)
  d <- rbind(kd, nd)
  d$sweep <- factor(d$sweep, levels = unique(c(kd$sweep, nd$sweep)))
  d$xlab <- factor(d$xlab, levels = unique(c(plain(sort(unique(kd$x))), plain(sort(unique(nd$n))))))
  ggplot(d, aes(xlab, coverage, colour = interval, group = interval)) +
    geom_hline(yintercept = 0.95, linetype = 2, colour = "grey40") +
    geom_line(linewidth = 0.7) + geom_point(size = 2.4) +
    facet_grid(~sweep, scales = "free_x", space = "free_x") +
    scale_colour_manual(values = c("CI vs true composition" = "#1b6ca8", "PI vs new label" = "#c0392b"), name = NULL) +
    scale_y_continuous(limits = c(0, 1), breaks = seq(0, 1, 0.1), labels = scales::percent) +
    labs(x = NULL, y = "Coverage at the 95% level") + base
}

## ---------------------------------------------------------------------
## Assemble
## ---------------------------------------------------------------------
panels <- list()
kd <- long_components(kappa_runs, "kappa")
if (!is.null(kd) && length(unique(kd$x)) >= 2) panels$A <- panel_sweep(kd, "Label-noise precision κ (log scale)")
nd <- long_components(n_runs, "n_train")
if (!is.null(nd) && length(unique(nd$x)) >= 2) panels$B <- panel_sweep(nd, paste0("Training mixtures n, κ = ", N_KAPPA, " (log scale)"))
if (!is.null(shift)) panels$C <- panel_shift(shift)
if (nrow(runs)) panels$D <- panel_coverage(runs)
if (!length(panels)) stop("Nothing to plot: no CI-benchmark summaries and no shift inputs found")

layout <- if (length(panels) >= 3) wrap_plots(panels, ncol = 2) else wrap_plots(panels, nrow = 1)
fig <- layout + plot_layout(guides = "collect") + plot_annotation(tag_levels = "A") &
  theme(legend.position = "bottom", plot.tag = element_text(face = "bold", size = 13))
h <- if (length(panels) >= 3) 9 else 4.8
pdf_device <- if (isTRUE(capabilities("cairo"))) grDevices::cairo_pdf else grDevices::pdf
ggsave(file.path(OUT_DIR, "uncertainty_separation.pdf"), fig, width = 11, height = h, device = pdf_device, bg = "white")
ggsave(file.path(OUT_DIR, "uncertainty_separation.png"), fig, width = 11, height = h, dpi = 300, bg = "white")
ggsave(file.path(OUT_DIR, "uncertainty_separation.tiff"), fig, width = 11, height = h, dpi = 300, compression = "lzw", bg = "white")

print(sens, digits = 3, row.names = FALSE)
message("Panels: ", paste(names(panels), collapse = ", "), "\nSaved to ", OUT_DIR)
