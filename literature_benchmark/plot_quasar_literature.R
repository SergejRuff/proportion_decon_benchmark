#!/usr/bin/env Rscript
## Figures for the literature validation of QUASAR (run run_quasar_literature.R first).
##   Figure 1 (literature_validation_grid):
##     A  HIV: per-sample CD4/CD8 ratio vs the reported group medians (IQR), one-sample
##        Wilcoxon signed-rank test of log ratio against the log reported median
##     B  HIV estimation plot: per-sample CD4 and CD8 estimates with 95% CI (coloured below / overlapping /
##        above the control median), and the HIV-minus-control difference of medians as a bootstrap
##        distribution with 95% interval (donors resampled, samples drawn from their CI)
##     C  COVID-19, two PBMC bulk cohorts (GSE152418, GSE161918): NK cells and lymphocytes
##        (CD4 + CD8 + NK + B; lymphopenia) as log2 ratio to the healthy median of the same cohort, by
##        severity (healthy, moderate, severe, critical = ICU); all pairwise comparisons, one-sided van
##        Elteren tests (Wilcoxon stratified by cohort x sequencing batch) in the reported direction
##        (lower with higher severity) on donor means; * p < 0.05, ** p < 0.01, *** p < 0.001 (bold:
##        p < 0.05); Holm-adjusted p-values in the table
##     D  COVID-19 estimation plot in percentage points relative to each cohort's healthy median: NK cells and
##        lymphocytes per sample with 95% CI by severity, and the moderate / severe / critical minus
##        healthy differences of medians as bootstrap distributions with 95% intervals. Lymphocyte CIs
##        combine the CD4, CD8, NK and B intervals (normal approximation, cell types treated as independent)
##   Figure 2 (literature_shap_beeswarm): SHAP beeswarm, top genes, with member SD,
##     for CD4 and CD8 (HIV) and NK cells (first COVID-19 cohort with SHAP)
## Usage: Rscript plot_quasar_literature.R
## Output: <LIT_OUT_DIR>/figures/*.pdf|png|tiff and <LIT_OUT_DIR>/tables/*.csv

options(stringsAsFactors = FALSE)
suppressPackageStartupMessages({
  library(ggplot2)
  library(patchwork)
})

PROJ     <- Sys.getenv("LIT_PROJ", "/mnt/ceph-hdd/cold/nhr_ni_starter_26854/bulk_deconvolution")
OUT_DIR  <- Sys.getenv("LIT_OUT_DIR", file.path(PROJ, "output/quasar_literature"))
CODE_DIR <- Sys.getenv("QUASAR_CODE_DIR", file.path(PROJ, "code/quasar_method/quasar_workflow/R"))
TOP_GENES <- as.integer(Sys.getenv("TOP_GENES", "20"))
SHOW_P    <- !identical(toupper(Sys.getenv("SHOW_P", "TRUE")), "FALSE")
SEED      <- 20261119L

FIG_DIR <- file.path(OUT_DIR, "figures")
TAB_DIR <- file.path(OUT_DIR, "tables")
dir.create(FIG_DIR, recursive = TRUE, showWarnings = FALSE)
dir.create(TAB_DIR, recursive = TRUE, showWarnings = FALSE)

## QUASAR helpers: sourced one by one so that a file needing an unavailable package
## does not stop the plotting
for (f in sort(list.files(CODE_DIR, pattern = "\\.[Rr]$", full.names = TRUE))) {
  ok <- tryCatch({ suppressPackageStartupMessages(suppressWarnings(source(f))); TRUE }, error = function(e) FALSE)
  if (!ok) message("Skipped ", basename(f), " (could not be sourced here)")
}
for (fn in c("quasar_coverage_plot", "quasar_prop_metrics"))
  if (!exists(fn, mode = "function")) stop(fn, "() not found in ", CODE_DIR)
if (!exists("quasar_palette")) quasar_palette <- c(positive = "#0072B2", negative = "#D55E00", spread = "#009E73",
                                                   accent = "#CC79A7", neutral = "#F2F2F2", grid = "#DCDCDC", ink = "#1A1A1A")
if (!exists("quasar_plot_theme", mode = "function")) {
  quasar_plot_theme <- function(base_size = 11, base_family = "") {
    theme_bw(base_size = base_size, base_family = base_family) +
      theme(panel.grid.minor = element_blank(), strip.background = element_rect(fill = "grey96"))
  }
}

CELL_LABELS <- c(CD4 = "CD4 T cells", CD8 = "CD8 T cells", NK = "NK cells", Mono_Classical = "Classical monocytes",
                 Lymphocytes = "Lymphocytes", MLR = "Monocyte/lymphocyte ratio")
MARKERS <- list(
  CD4 = c("CD4", "IL7R", "MAL", "CD40LG", "LEF1", "TCF7", "CCR7", "CD28", "CD3D", "CD3E", "CD3G", "TRAC"),
  CD8 = c("CD8A", "CD8B", "LINC02446", "GZMK", "CD3D", "CD3E", "CD3G", "TRAC"),
  NK = c("NKG7", "GNLY", "KLRD1", "KLRF1", "NCAM1", "PRF1", "GZMB", "FCER1G", "TYROBP"),
  Mono_Classical = c("CD14", "LYZ", "S100A8", "S100A9", "S100A12", "VCAN", "FCN1", "CSF1R")
)
GROUP_COLOURS  <- c(Control = "#4477AA", HIV = "#CC6677", Healthy = "#4477AA", COVID = "#CC6677")
SOURCE_COLOURS <- c(QUASAR = "#332288", Literature = "#BBBBBB")

## ---------------------------------------------------------------------
## Helpers
## ---------------------------------------------------------------------
save_figure <- function(plot, name, width, height, dpi = 300) {
  pdf_device <- if (isTRUE(capabilities("cairo"))) grDevices::cairo_pdf else grDevices::pdf
  ggsave(file.path(FIG_DIR, paste0(name, ".pdf")), plot, width = width, height = height, device = pdf_device, bg = "white")
  ggsave(file.path(FIG_DIR, paste0(name, ".png")), plot, width = width, height = height, dpi = dpi, bg = "white")
  ggsave(file.path(FIG_DIR, paste0(name, ".tiff")), plot, width = width, height = height, dpi = dpi,
         compression = "lzw", bg = "white")
  message("Saved ", file.path(FIG_DIR, name), ".{pdf,png,tiff}")
}

save_table <- function(df, name) utils::write.csv(df, file.path(TAB_DIR, paste0(name, ".csv")), row.names = FALSE)

fmt_p <- function(p) ifelse(is.na(p), "p = NA", ifelse(p < 0.001, "p < 0.001", sprintf("p = %.3f", p)))

plain_axis <- function(x) format(x, trim = TRUE, drop0trailing = TRUE, scientific = FALSE)

base_theme <- function(size = 10) {
  quasar_plot_theme(base_size = size) +
    theme(strip.background = element_rect(fill = "grey95", colour = NA),
          strip.text = element_text(face = "bold"),
          legend.position = "bottom")
}

read_result <- function(ds) {
  path <- file.path(OUT_DIR, ds, "quasar_result.rds")
  if (!file.exists(path)) { message("Missing ", path, "; its panels are skipped"); return(NULL) }
  res <- readRDS(path)
  if (length(res$non_default_settings))
    warning(ds, " was fitted with non-default smoke-test settings: ",
            paste(names(res$non_default_settings), res$non_default_settings, sep = "=", collapse = ", "))
  res
}

interval_long <- function(res, cts) {
  do.call(rbind, lapply(cts, function(ct) data.frame(
    sample = rownames(res$cell_proportions), cell_type = ct,
    estimate = res$cell_proportions[, ct],
    ci_lower = res$ci_lower[, ct], ci_upper = res$ci_upper[, ct],
    pi_lower = res$pi_lower[, ct], pi_upper = res$pi_upper[, ct])))
}

## ---------------------------------------------------------------------
## HIV: CD4/CD8 ratio
## ---------------------------------------------------------------------
hiv_ratio <- function(res) {
  p <- res$cell_proportions
  md <- res$sample_metadata
  group <- ifelse(md$group == "hiv", "HIV", "Control")
  ratio <- p[, "CD4"] / p[, "CD8"]
  d <- data.frame(sample = rownames(p), group = factor(group, levels = c("Control", "HIV")),
                  CD4 = p[, "CD4"], CD8 = p[, "CD8"], ratio = ratio)
  lit <- res$literature$ratio
  lit$group <- factor(ifelse(lit$group == "hiv", "HIV", "Control"), levels = c("Control", "HIV"))
  set.seed(SEED)
  tests <- do.call(rbind, lapply(levels(d$group), function(g) {
    x <- d$ratio[d$group == g & is.finite(d$ratio) & d$ratio > 0]
    ref <- lit[lit$group == g, ]
    wt <- stats::wilcox.test(log(x), mu = log(ref$median), exact = FALSE, conf.int = TRUE)
    boot <- replicate(5000, stats::median(sample(x, replace = TRUE)))
    data.frame(group = g, n = length(x), estimated_median = stats::median(x),
               estimated_q25 = unname(stats::quantile(x, 0.25)), estimated_q75 = unname(stats::quantile(x, 0.75)),
               median_boot_lower = unname(stats::quantile(boot, 0.025)), median_boot_upper = unname(stats::quantile(boot, 0.975)),
               reported_median = ref$median, reported_q25 = ref$q25, reported_q75 = ref$q75,
               ratio_of_medians = stats::median(x) / ref$median,
               within_reported_iqr = mean(x >= ref$q25 & x <= ref$q75),
               hodges_lehmann_fold = exp(unname(wt$estimate)),
               wilcoxon_p_vs_reported_median = wt$p.value)
  }))
  between <- stats::wilcox.test(ratio ~ group, data = d, exact = FALSE)
  tests$wilcoxon_p_between_groups <- between$p.value
  tests$n_zero_or_undefined_CD8 <- sum(!is.finite(d$ratio))
  list(data = d, literature = lit, tests = tests)
}

panel_hiv_ratio <- function(h) {
  d <- h$data[is.finite(h$data$ratio) & h$data$ratio > 0, ]
  lit <- h$literature
  pos <- c(QUASAR = -0.2, Literature = 0.2)
  d$x <- as.numeric(d$group) + pos[["QUASAR"]]
  lit$x <- as.numeric(lit$group) + pos[["Literature"]]
  ymax <- max(c(d$ratio, lit$q75)) * 1.6
  p <- ggplot() +
    geom_boxplot(data = d, aes(x = x, y = ratio, group = group, fill = "QUASAR"), width = 0.32,
                 outlier.shape = NA, alpha = 0.35, colour = SOURCE_COLOURS[["QUASAR"]]) +
    geom_point(data = d, aes(x = x, y = ratio, colour = group),
               position = position_jitter(width = 0.07, height = 0, seed = SEED), size = 1.4, alpha = 0.8) +
    geom_crossbar(data = lit, aes(x = x, y = median, ymin = q25, ymax = q75, fill = "Literature"),
                  width = 0.32, colour = "grey25", linewidth = 0.4) +
    scale_x_continuous(breaks = 1:2, labels = levels(d$group), expand = expansion(add = 0.5)) +
    scale_y_log10(breaks = c(0.1, 0.2, 0.5, 1, 2, 5, 10), labels = plain_axis) +
    scale_fill_manual(values = SOURCE_COLOURS[c("QUASAR", "Literature")],
                      labels = c(QUASAR = "QUASAR estimate", Literature = "Reported median (IQR)"),
                      breaks = c("QUASAR", "Literature"), name = NULL) +
    scale_colour_manual(values = GROUP_COLOURS[c("Control", "HIV")], guide = "none") +
    labs(x = NULL, y = "CD4/CD8 ratio (log scale)") +
    base_theme()
  if (SHOW_P) {
    lab <- data.frame(x = 1:2, y = ymax, label = fmt_p(h$tests$wilcoxon_p_vs_reported_median))
    p <- p + geom_text(data = lab, aes(x = x, y = y, label = label), size = 3.2)
  }
  p
}

## A level absent from the data gets no legend key in ggplot2 >= 4; one placeholder row
## without y values per missing level keeps every key drawn.
with_all_levels <- function(d, col, cols_na) {
  miss <- setdiff(levels(d[[col]]), unique(as.character(d[[col]])))
  if (!length(miss)) return(d)
  extra <- d[rep(1L, length(miss)), , drop = FALSE]
  extra[[col]] <- factor(miss, levels = levels(d[[col]]))
  for (f in cols_na) extra[[f]] <- NA_real_
  rbind(d, extra)
}

## Per sample: does the whole interval lie on the HIV side of the control median
## (below it for CD4, above it for CD8)? Controls are classified the same way as the baseline rate.
hiv_signature <- function(res) {
  d <- interval_long(res, c("CD4", "CD8"))
  md <- res$sample_metadata
  d$group <- factor(ifelse(md$group[match(d$sample, rownames(md))] == "hiv", "HIV", "Control"), levels = c("Control", "HIV"))
  ref <- tapply(d$estimate[d$group == "Control"], d$cell_type[d$group == "Control"], stats::median)
  d$control_median <- unname(ref[d$cell_type])
  beyond <- function(lo, hi) ifelse(d$cell_type == "CD4", hi < d$control_median, lo > d$control_median)
  d$ci_beyond <- beyond(d$ci_lower, d$ci_upper)
  d$pi_beyond <- beyond(d$pi_lower, d$pi_upper)
  rates <- stats::aggregate(cbind(ci_beyond, pi_beyond) ~ cell_type + group, d, mean)
  names(rates)[3:4] <- c("share_ci_beyond_control_median", "share_pi_beyond_control_median")
  rates$n <- as.vector(table(d$cell_type, d$group)[cbind(rates$cell_type, as.character(rates$group))])
  rates$control_median <- unname(ref[rates$cell_type])
  list(data = d, rates = rates)
}

## Estimation plot (B, D). Left: every sample with its 95% CI, groups side by side on a shared axis,
## samples ordered by estimate within a group; the CI is coloured by its position relative to the
## reference (below / overlaps / above). Right: the group difference to the reference group as a
## bootstrap distribution with median and 95% interval. Each bootstrap replicate resamples donors within
## each group and draws every sample from N(estimate, SE of its 95% CI), so the effect carries both the
## spread between donors and the per-sample model uncertainty.
CALL_LEVELS <- c("CI below reference", "CI overlaps reference", "CI above reference")
CALL_COLOURS <- c("CI below reference" = "#2166AC", "CI overlaps reference" = "grey78", "CI above reference" = "#B2182B")

estimation_panel <- function(d, group_levels, ref_group, fill_values, y_label, effect_label, n_boot = 4000L) {
  z <- stats::qnorm(0.975)
  d$group <- factor(d$group, levels = group_levels)
  d$se <- (d$hi - d$lo) / (2 * z)
  d$call <- factor(ifelse(d$hi < d$ref, CALL_LEVELS[1], ifelse(d$lo > d$ref, CALL_LEVELS[3], CALL_LEVELS[2])), levels = CALL_LEVELS)
  d <- do.call(rbind, lapply(split(d, list(d$panel, d$group), drop = TRUE), function(x) {
    x$x <- as.numeric(x$group[1]) + (rank(x$estimate, ties.method = "first") - (nrow(x) + 1) / 2) / nrow(x) * 0.72
    x
  }))
  d <- with_all_levels(d, "call", c("lo", "hi", "estimate"))
  ref <- unique(d[!is.na(d$ref), c("panel", "ref")])
  left <- ggplot(d, aes(x = x)) +
    geom_hline(data = ref, aes(yintercept = ref, linetype = "Reference median"), colour = "grey20", linewidth = 0.5) +
    geom_linerange(aes(ymin = lo, ymax = hi, colour = call), linewidth = 0.6, na.rm = TRUE) +
    geom_point(aes(y = estimate, fill = group), shape = 21, size = 1.3, stroke = 0.2, colour = "black", na.rm = TRUE) +
    facet_wrap(~panel, nrow = 1, scales = "free_y") +
    scale_x_continuous(breaks = seq_along(group_levels), labels = group_levels, expand = expansion(add = 0.45)) +
    scale_colour_manual(values = CALL_COLOURS, breaks = CALL_LEVELS, name = "95% CI", drop = FALSE) +
    scale_fill_manual(values = fill_values, guide = "none") +
    scale_linetype_manual(values = c("Reference median" = "22"), labels = paste0(ref_group, " median"), name = NULL) +
    scale_y_continuous(breaks = scales::breaks_extended(n = 6), labels = plain_axis) +
    labs(x = NULL, y = y_label) +
    guides(colour = guide_legend(order = 1, nrow = 1), linetype = guide_legend(order = 2)) +
    base_theme() +
    theme(panel.grid.major.x = element_blank(), panel.grid.minor.x = element_blank(), axis.ticks.x = element_blank())
  d <- d[!is.na(d$estimate), , drop = FALSE]
  set.seed(SEED)
  boot <- do.call(rbind, lapply(split(d, d$panel, drop = TRUE), function(x) {
    ## n_boot replicates of the group median: sample-level draws from N(estimate, se), averaged per
    ## donor, donors resampled with replacement
    draw <- function(g) {
      xg <- x[x$group == g, , drop = FALSE]
      donor <- as.integer(factor(xg$donor))
      w <- outer(donor, seq_len(max(donor)), "==") * 1
      w <- sweep(w, 2, colSums(w), "/")
      noise <- matrix(stats::rnorm(n_boot * nrow(xg), rep(xg$estimate, each = n_boot), rep(xg$se, each = n_boot)), n_boot)
      means <- noise %*% w
      pick <- matrix(sample.int(ncol(means), n_boot * ncol(means), replace = TRUE), n_boot)
      apply(matrix(means[cbind(rep(seq_len(n_boot), ncol(pick)), c(pick))], n_boot), 1, stats::median)
    }
    others <- setdiff(group_levels, ref_group)
    do.call(rbind, lapply(others, function(g) {
      v <- draw(g) - draw(ref_group)
      data.frame(panel = x$panel[1], comparison = paste(g, "vs", ref_group), diff = v)
    }))
  }))
  boot$comparison <- factor(boot$comparison, levels = rev(paste(setdiff(group_levels, ref_group), "vs", ref_group)))
  summ <- do.call(rbind, lapply(split(boot, list(boot$panel, boot$comparison), drop = TRUE), function(b)
    data.frame(panel = b$panel[1], comparison = b$comparison[1], median = stats::median(b$diff),
               lower = unname(stats::quantile(b$diff, 0.025)), upper = unname(stats::quantile(b$diff, 0.975)),
               share_same_sign = mean(sign(b$diff) == sign(stats::median(b$diff))))))
  summ$excludes_zero <- factor(summ$lower > 0 | summ$upper < 0, levels = c(TRUE, FALSE))
  summ_plot <- with_all_levels(summ, "excludes_zero", c("median", "lower", "upper"))
  right <- ggplot(boot, aes(x = diff, y = comparison)) +
    geom_vline(xintercept = 0, linetype = 2, colour = "grey30") +
    geom_violin(aes(fill = comparison), scale = "width", width = 0.85, colour = NA, alpha = 0.35, orientation = "y") +
    geom_errorbar(data = summ, aes(xmin = lower, xmax = upper, y = comparison), inherit.aes = FALSE,
                  width = 0, linewidth = 1.1, orientation = "y") +
    geom_point(data = summ_plot, aes(x = median, y = comparison, shape = excludes_zero), inherit.aes = FALSE, size = 2.4, na.rm = TRUE) +
    facet_wrap(~panel, ncol = 1, scales = "free_x") +
    scale_fill_manual(values = stats::setNames(rep_len(fill_values[setdiff(group_levels, ref_group)], nlevels(boot$comparison)),
                                               paste(setdiff(group_levels, ref_group), "vs", ref_group)), guide = "none") +
    scale_shape_manual(values = c(`TRUE` = 16, `FALSE` = 1), breaks = c("TRUE", "FALSE"),
                       labels = c("excludes 0", "includes 0"), name = "Effect 95%\ninterval", drop = FALSE) +
    scale_x_continuous(breaks = scales::breaks_extended(n = 5), labels = plain_axis) +
    labs(x = effect_label, y = NULL) +
    base_theme() +
    theme(panel.grid.major.y = element_blank())
  list(plot = wrap_elements(full = left + right + plot_layout(widths = c(2.2, 1))), effects = summ)
}

panel_hiv_intervals <- function(sig) {
  x <- sig$data
  d <- data.frame(panel = factor(CELL_LABELS[x$cell_type], levels = CELL_LABELS[c("CD4", "CD8")]),
                  group = as.character(x$group), donor = x$sample,
                  estimate = 100 * x$estimate, lo = 100 * x$ci_lower, hi = 100 * x$ci_upper, ref = 100 * x$control_median)
  estimation_panel(d, c("Control", "HIV"), "Control", GROUP_COLOURS[c("Control", "HIV")],
                   y_label = "Estimated proportion (%)", effect_label = "HIV minus control\n(percentage points)")
}

## ---------------------------------------------------------------------
## COVID-19 (GSE152418, GSE161918): reported composition changes
## ---------------------------------------------------------------------
COHORTS <- c(covid = "GSE152418", covid_gse161918 = "GSE161918")
COVID_CTS <- c("CD4", "CD8", "NK", "Mono_Classical")
## Clinical composites: lymphopenia and the monocyte/lymphocyte ratio (both reported in severe COVID-19)
LYMPHOCYTES <- c("CD4", "CD8", "NK", "B")
MONOCYTES   <- c("Mono_Classical", "Mono_Nonclassical")
COMPOSITE_DIRECTION <- c(Lymphocytes = -1, MLR = 1)
COVID_ALL <- c(COVID_CTS, names(COMPOSITE_DIRECTION))
## Endpoints shown in the figure and tested (the reported changes supported in both cohorts)
COVID_SHOW <- c("Lymphocytes", "NK")
## ICU (GSE152418) and Critical (GSE161918) are the same WHO category
SEVERITY_LEVELS <- c("Healthy", "Moderate", "Severe", "Critical")
SEVERE <- c("Severe", "Critical")
SEVERITY_COLOURS <- c(Healthy = "#4477AA", Moderate = "#E7B4BC", Severe = "#CC6677", Critical = "#882255")
COHORT_SHAPES <- c(GSE152418 = 16, GSE161918 = 17)

covid_expected <- function(res) {
  ec <- res$literature$expected_changes
  c(stats::setNames(ifelse(ec$expected_direction == "increase", 1, -1), ec$cell_type)[COVID_CTS], COMPOSITE_DIRECTION)
}

## Long table of the four cell types and the two composites for healthy and active COVID-19 samples
## (convalescent excluded) of one cohort; healthy medians and CI calls are within the cohort
covid_long <- function(res, cohort) {
  md <- res$sample_metadata
  sev <- as.character(md$severity)
  sev[sev == "ICU"] <- "Critical"
  keep <- rownames(md)[sev %in% SEVERITY_LEVELS]
  d <- interval_long(res, COVID_CTS)
  p <- res$cell_proportions
  lymph <- rowSums(p[, LYMPHOCYTES, drop = FALSE]); mono <- rowSums(p[, MONOCYTES, drop = FALSE])
  ## interval of the lymphocyte sum: per-type half-widths -> standard errors, added in quadrature
  z <- stats::qnorm(0.975)
  sum_se <- function(lo, hi) sqrt(rowSums(((res[[hi]][, LYMPHOCYTES, drop = FALSE] - res[[lo]][, LYMPHOCYTES, drop = FALSE]) / (2 * z))^2))
  ci_se <- sum_se("ci_lower", "ci_upper"); pi_se <- sum_se("pi_lower", "pi_upper")
  comp <- function(ct, v, cse = NA_real_, pse = NA_real_)
    data.frame(sample = rownames(p), cell_type = ct, estimate = v,
               ci_lower = pmax(v - z * cse, 0), ci_upper = pmin(v + z * cse, 1),
               pi_lower = pmax(v - z * pse, 0), pi_upper = pmin(v + z * pse, 1))
  d <- rbind(d, comp("Lymphocytes", lymph, ci_se, pi_se), comp("MLR", mono / lymph))
  d <- d[d$sample %in% keep, , drop = FALSE]
  i <- match(d$sample, rownames(md))
  d$cohort <- cohort
  ## test strata: cohort, split by sequencing batch where the cohort has several
  d$stratum <- if (!is.null(md$batch)) paste(cohort, md$batch[i], sep = ":") else cohort
  d$donor <- paste(cohort, md$donor_id[i], sep = ":")
  d$severity <- factor(sev[i], levels = SEVERITY_LEVELS)
  d$group <- factor(ifelse(d$severity == "Healthy", "Healthy", "COVID"), levels = c("Healthy", "COVID"))
  d$cell_label <- factor(CELL_LABELS[d$cell_type], levels = CELL_LABELS[COVID_ALL])
  ref <- tapply(d$estimate[d$group == "Healthy"], d$cell_type[d$group == "Healthy"], stats::median)
  d$healthy_median <- unname(ref[d$cell_type])
  d$log2_vs_healthy <- log2(d$estimate / d$healthy_median)
  dir <- covid_expected(res)[d$cell_type]
  beyond <- function(lo, hi) ifelse(dir < 0, hi < d$healthy_median, lo > d$healthy_median)
  d$ci_beyond <- beyond(d$ci_lower, d$ci_upper)
  d$pi_beyond <- beyond(d$pi_lower, d$pi_upper)
  d
}

## Van Elteren test: Wilcoxon rank-sum within each stratum (cohort x sequencing batch), combined with
## weights 1/(N_s + 1); one-sided in the reported direction (normal approximation). Ranks are only
## compared within a stratum, so level differences between studies or batches cannot create an effect.
van_elteren <- function(value, case, stratum, alternative) {
  num <- 0; v <- 0
  for (s in unique(stratum)) {
    k <- stratum == s
    x <- value[k]; y <- case[k]
    n1 <- sum(y); n0 <- sum(!y); N <- n1 + n0
    if (n1 == 0L || n0 == 0L) next
    r <- rank(x)
    w <- 1 / (N + 1)
    num <- num + w * (sum(r[y]) - n1 * (N + 1) / 2)
    v <- v + w^2 * n1 * n0 * (N + 1) / 12
  }
  z <- num / sqrt(v)
  if (alternative == "greater") stats::pnorm(z, lower.tail = FALSE) else stats::pnorm(z)
}

## Donor-level tests (donors with several samples are averaged within the compared group), per cohort
## and pooled across cohorts. Main test: healthy vs severe + critical (the reported changes concern
## severe disease), one-sided in the reported direction; healthy vs all COVID-19 kept in the table.
covid_tests <- function(d, exp_dir) {
  sev_rank <- c(Healthy = 0, Moderate = 1, Severe = 2, Critical = 3)
  share <- function(v) if (all(is.na(v))) NA_real_ else mean(v)
  donor_tab <- function(x) stats::aggregate(estimate ~ donor + cohort + stratum, x, mean)
  rows <- list()
  for (ct in COVID_SHOW) {
    alt <- if (exp_dir[[ct]] > 0) "greater" else "less"
    x <- d[d$cell_type == ct, ]
    for (co in c(unique(x$cohort), "Pooled")) {
      xc <- if (co == "Pooled") x else x[x$cohort == co, ]
      h <- donor_tab(xc[xc$group == "Healthy", ]); sv <- donor_tab(xc[xc$severity %in% SEVERE, ])
      cv <- donor_tab(xc[xc$group == "COVID", ])
      rel <- function(t) { m <- tapply(h$estimate, h$cohort, stats::median); log2(t$estimate / m[t$cohort]) }
      p_sv <- van_elteren(c(h$estimate, sv$estimate), c(rep(FALSE, nrow(h)), rep(TRUE, nrow(sv))), c(h$stratum, sv$stratum), alt)
      p_cv <- van_elteren(c(h$estimate, cv$estimate), c(rep(FALSE, nrow(h)), rep(TRUE, nrow(cv))), c(h$stratum, cv$stratum), alt)
      sp <- suppressWarnings(stats::cor.test(xc$log2_vs_healthy, sev_rank[as.character(xc$severity)], method = "spearman", exact = FALSE))
      rows[[length(rows) + 1L]] <- data.frame(
        cohort = co, cell_type = ct, label = unname(CELL_LABELS[ct]),
        reported_direction = ifelse(exp_dir[[ct]] > 0, "increase", "decrease"),
        n_strata = length(unique(xc$stratum)),
        n_healthy_donors = nrow(h), n_severe_critical_donors = nrow(sv), n_covid_donors = nrow(cv),
        median_log2_vs_healthy_severe_critical = stats::median(rel(sv)),
        same_direction_severe_critical = sign(stats::median(rel(sv))) == exp_dir[[ct]],
        p_severe_critical = p_sv,
        median_log2_vs_healthy_all_covid = stats::median(rel(cv)),
        p_all_covid = p_cv,
        test = paste0("one-sided van Elteren, strata = cohort x batch (", alt, ")"),
        spearman_rho_severity = unname(sp$estimate), spearman_p_severity = sp$p.value,
        share_ci_beyond_healthy_median_severe_critical = share(xc$ci_beyond[xc$severity %in% SEVERE]),
        share_ci_beyond_healthy_median_healthy = share(xc$ci_beyond[xc$group == "Healthy"]))
    }
  }
  do.call(rbind, rows)
}

## All pairwise comparisons of the severity groups, pooled over cohorts: one-sided van Elteren test on
## donor means (strata = cohort x batch), in the reported direction for the more severe group of each
## pair; Holm adjustment within each endpoint
covid_pairwise <- function(d, exp_dir) {
  pairs <- utils::combn(SEVERITY_LEVELS, 2, simplify = FALSE)
  do.call(rbind, lapply(COVID_SHOW, function(ct) {
    x <- d[d$cell_type == ct, ]
    dm <- stats::aggregate(estimate ~ donor + stratum + severity, x, mean)
    alt <- if (exp_dir[[ct]] > 0) "greater" else "less"
    out <- do.call(rbind, lapply(pairs, function(pr) {
      a <- dm[dm$severity == pr[1], ]; b <- dm[dm$severity == pr[2], ]
      data.frame(cell_type = ct, label = unname(CELL_LABELS[ct]), group_1 = pr[1], group_2 = pr[2],
                 n_donors_1 = nrow(a), n_donors_2 = nrow(b),
                 p = van_elteren(c(a$estimate, b$estimate), c(rep(FALSE, nrow(a)), rep(TRUE, nrow(b))),
                                 c(a$stratum, b$stratum), alt),
                 test = paste0("one-sided van Elteren, strata = cohort x batch (", pr[2], " ", alt, " than ", pr[1], ")"))
    }))
    out$p_holm <- stats::p.adjust(out$p, "holm")
    out
  }))
}

panel_covid_severity <- function(d, pw) {
  d <- droplevels(d[d$cell_type %in% COVID_SHOW, , drop = FALSE])
  d$cell_label <- factor(d$cell_label, levels = CELL_LABELS[COVID_SHOW])
  p <- ggplot(d, aes(x = severity, y = log2_vs_healthy)) +
    geom_hline(aes(yintercept = 0, linetype = "Healthy median of the cohort"), colour = "grey20", linewidth = 0.5) +
    geom_boxplot(aes(fill = severity), width = 0.6, outlier.shape = NA, alpha = 0.45, colour = "grey25") +
    geom_point(aes(colour = severity, shape = cohort), position = position_jitter(width = 0.14, height = 0, seed = SEED),
               size = 1.4, alpha = 0.85) +
    facet_wrap(~cell_label, nrow = 1, scales = "free_y") +
    scale_x_discrete(labels = c(Healthy = "Healthy", Moderate = "Moderate", Severe = "Severe", Critical = "Critical")) +
    scale_fill_manual(values = SEVERITY_COLOURS, guide = "none") +
    scale_colour_manual(values = SEVERITY_COLOURS, guide = "none") +
    scale_shape_manual(values = COHORT_SHAPES, name = NULL) +
    scale_linetype_manual(values = c("Healthy median of the cohort" = "22"), name = NULL) +
    scale_y_continuous(breaks = scales::breaks_extended(n = 6), labels = plain_axis,
                       expand = expansion(mult = c(0.04, 0.04))) +
    labs(x = NULL, y = "log2 ratio to the healthy median of the cohort") +
    base_theme() +
    theme(legend.box = "horizontal")
  if (SHOW_P) {
    rng <- stats::aggregate(log2_vs_healthy ~ cell_label, d, function(v) c(max = max(v), span = diff(range(v))))
    rng <- data.frame(cell_label = rng$cell_label, top = rng$log2_vs_healthy[, "max"], span = rng$log2_vs_healthy[, "span"])
    pw$cell_label <- factor(pw$label, levels = levels(d$cell_label))
    pw <- merge(pw, rng)
    pw$x1 <- match(pw$group_1, SEVERITY_LEVELS); pw$x2 <- match(pw$group_2, SEVERITY_LEVELS)
    pw <- pw[order(pw$cell_label, pw$x2 - pw$x1, pw$x1), ]
    pw$level <- stats::ave(seq_len(nrow(pw)), pw$cell_label, FUN = seq_along)
    pw$y <- pw$top + pw$span * (0.06 + 0.085 * (pw$level - 1))
    pw$tick <- pw$span * 0.015
    pw$label_p <- paste0(fmt_p(pw$p), ifelse(pw$p < 0.001, " ***", ifelse(pw$p < 0.01, " **", ifelse(pw$p < 0.05, " *", ""))))
    pw$face <- ifelse(pw$p < 0.05, "bold", "plain")
    p <- p +
      geom_segment(data = pw, aes(x = x1, xend = x2, y = y, yend = y), linewidth = 0.3, colour = "grey30", inherit.aes = FALSE) +
      geom_segment(data = pw, aes(x = x1, xend = x1, y = y, yend = y - tick), linewidth = 0.3, colour = "grey30", inherit.aes = FALSE) +
      geom_segment(data = pw, aes(x = x2, xend = x2, y = y, yend = y - tick), linewidth = 0.3, colour = "grey30", inherit.aes = FALSE) +
      geom_text(data = pw, aes(x = (x1 + x2) / 2, y = y + span * 0.03, label = label_p, fontface = face),
                size = 2.7, inherit.aes = FALSE)
  }
  p
}

## COVID-19 relative to the healthy median of each cohort in percentage points (pools both cohorts;
## the CI is shifted with the estimate, so its width is unchanged)
panel_covid_intervals <- function(d) {
  x <- d[d$cell_type %in% COVID_SHOW, , drop = FALSE]
  pp <- function(v) 100 * (v - x$healthy_median)
  dd <- data.frame(panel = factor(CELL_LABELS[x$cell_type], levels = CELL_LABELS[COVID_SHOW]),
                   group = as.character(x$severity), donor = x$donor,
                   estimate = pp(x$estimate), lo = pp(x$ci_lower), hi = pp(x$ci_upper), ref = 0)
  estimation_panel(dd, SEVERITY_LEVELS, "Healthy", SEVERITY_COLOURS,
                   y_label = "Difference to the healthy median of the cohort (percentage points)",
                   effect_label = "Difference to healthy\n(percentage points)")
}

## ---------------------------------------------------------------------
## SHAP beeswarm with member SD
## ---------------------------------------------------------------------
marker_labels <- function(ct) {
  function(x) {
    x <- as.character(x)
    own <- x %in% MARKERS[[ct]]
    parse(text = ifelse(own, sprintf('bolditalic("%s")', x), sprintf('italic("%s")', x)))
  }
}

expression_rank <- function(v) {
  if (length(unique(v)) < 2L) return(rep(0.5, length(v)))
  (rank(v) - 1) / (length(v) - 1)
}

van_der_corput <- function(n) vapply(seq_len(n), function(i) {
  b <- 0; f <- 0.5
  while (i > 0) { b <- b + f * (i %% 2); i <- i %/% 2; f <- f / 2 }
  b
}, numeric(1))

swarm_offset <- function(x, width = 0.38) {
  if (length(x) < 3L || stats::sd(x) == 0) return(rep(0, length(x)))
  d <- stats::density(x, n = 512)
  dens <- stats::approx(d$x, d$y, xout = x, rule = 2)$y
  (van_der_corput(length(x))[rank(x, ties.method = "first")] - 0.5) * 2 * width * dens / max(dens)
}

beeswarm_data <- function(shap, ct, top) {
  k <- match(ct, shap$cell_types)
  if (is.na(k)) stop("Cell type ", ct, " not in the SHAP result")
  rk <- shap$ranking[shap$ranking$cell_type == ct & shap$ranking$gene %in% shap$phi_genes, , drop = FALSE]
  genes <- head(rk$gene[order(-rk$mean_abs_shap)], top)
  phi <- shap$phi_mean
  do.call(rbind, lapply(seq_along(genes), function(r) {
    j <- match(genes[r], shap$phi_genes)
    m <- matrix(phi[, j, k, , drop = FALSE], nrow = dim(phi)[1]) * 100
    s <- rowMeans(m)
    data.frame(gene = genes[r], row = r, shap = s, sd = apply(m, 1, stats::sd),
               y = r + swarm_offset(s), expression = expression_rank(shap$expression[, j]))
  }))
}

beeswarm_pair <- function(shap, ct, title) {
  d <- beeswarm_data(shap, ct, TOP_GENES)
  genes <- unique(d$gene[order(d$row)])
  sd_sum <- do.call(rbind, lapply(split(d, d$row), function(x) data.frame(
    row = x$row[1], median = stats::median(x$sd),
    q25 = stats::quantile(x$sd, 0.25), q75 = stats::quantile(x$sd, 0.75),
    q05 = stats::quantile(x$sd, 0.05), q95 = stats::quantile(x$sd, 0.95))))
  d$header <- title
  sd_sum$header <- "Member SD"
  th <- base_theme(10) +
    theme(panel.grid.major.y = element_blank(),
          panel.grid.minor.x = element_line(colour = "grey94", linewidth = 0.2),
          axis.text.y = element_text(size = 8.5), plot.margin = margin(2, 10, 2, 2))
  n <- nrow(d) / length(genes)
  left <- ggplot(d, aes(x = shap, y = y, colour = expression)) +
    geom_vline(xintercept = 0, colour = quasar_palette[["ink"]], linewidth = 0.35) +
    geom_point(size = if (n > 50) 0.9 else 1.5, alpha = 0.85, stroke = 0) +
    facet_grid(. ~ header) +
    scale_x_continuous(breaks = scales::breaks_extended(n = 7), labels = plain_axis) +
    scale_y_reverse(breaks = seq_along(genes), labels = marker_labels(ct)(genes), expand = expansion(add = 0.6)) +
    scale_colour_viridis_c(option = "viridis", limits = c(0, 1), breaks = c(0, 0.5, 1),
                           labels = c("Low", "Median", "High"), name = "Expression\n(rank within gene)",
                           guide = guide_colourbar(barwidth = grid::unit(6, "cm"), title.position = "top")) +
    labs(x = "SHAP value\n(percentage points)", y = NULL) +
    th
  right <- ggplot(sd_sum, aes(y = row)) +
    geom_linerange(aes(xmin = q05, xmax = q95, colour = "5-95% of samples"), linewidth = 0.5) +
    geom_linerange(aes(xmin = q25, xmax = q75, colour = "Interquartile range"), linewidth = 2.4) +
    geom_point(aes(x = median, fill = "Median"), shape = 21, size = 2, colour = quasar_palette[["ink"]], stroke = 0.4) +
    facet_grid(. ~ header) +
    scale_colour_manual(values = c("5-95% of samples" = "grey45", "Interquartile range" = quasar_palette[["spread"]]),
                        breaks = c("Interquartile range", "5-95% of samples"), name = "SD across members") +
    scale_fill_manual(values = c(Median = "white"), name = NULL) +
    scale_x_continuous(limits = c(0, NA), expand = expansion(mult = c(0, 0.06)),
                       breaks = scales::breaks_extended(n = 4), labels = plain_axis) +
    scale_y_reverse(breaks = seq_along(genes), expand = expansion(add = 0.6)) +
    labs(x = "Member SD\n(percentage points)", y = NULL) +
    th +
    theme(axis.text.y = element_blank(), axis.ticks.y = element_blank())
  list(plot = left + right + plot_layout(widths = c(2.3, 1)),
       table = data.frame(cell_type = ct, rank = sd_sum$row, gene = genes, marker = genes %in% MARKERS[[ct]],
                          median_shap_pp = tapply(d$shap, d$row, stats::median)[as.character(sd_sum$row)],
                          median_member_sd_pp = sd_sum$median))
}

## ---------------------------------------------------------------------
## Build the figures
## ---------------------------------------------------------------------
hiv <- read_result("hiv")
panels <- list()

if (!is.null(hiv)) {
  h <- hiv_ratio(hiv)
  save_table(h$tests, "hiv_cd4_cd8_ratio_tests")
  save_table(h$data, "hiv_cd4_cd8_ratio_per_sample")
  save_table(interval_long(hiv, c("CD4", "CD8")), "hiv_cd4_cd8_intervals")
  panels$A <- panel_hiv_ratio(h)
  sig <- hiv_signature(hiv)
  save_table(sig$rates, "hiv_ci_beyond_control_median")
  save_table(sig$data, "hiv_ci_beyond_control_median_per_sample")
  print(sig$rates, digits = 3, row.names = FALSE)
  hiv_est <- panel_hiv_intervals(sig)
  save_table(hiv_est$effects, "hiv_effect_bootstrap")
  print(hiv_est$effects, digits = 3, row.names = FALSE)
  panels$B <- hiv_est$plot
  print(h$tests)
}

covid_res <- Filter(Negate(is.null), lapply(names(COHORTS), read_result))
names(covid_res) <- unname(COHORTS[names(COHORTS)])[vapply(names(COHORTS), function(k) file.exists(file.path(OUT_DIR, k, "quasar_result.rds")), logical(1))]
if (length(covid_res)) {
  for (co in names(covid_res)) {
    r <- covid_res[[co]]
    if (is.null(r$literature$expected_changes)) stop(co, " result carries no expected_changes; rerun run_quasar_literature.R")
    miss <- setdiff(unique(c(COVID_CTS, LYMPHOCYTES, MONOCYTES)), colnames(r$cell_proportions))
    if (length(miss)) stop(co, " result lacks cell types: ", paste(miss, collapse = ", "))
  }
  cd <- do.call(rbind, Map(covid_long, covid_res, names(covid_res)))
  ct_tests <- covid_tests(cd, covid_expected(covid_res[[1]]))
  save_table(ct_tests, "covid_reported_changes_tests")
  pw <- covid_pairwise(cd, covid_expected(covid_res[[1]]))
  save_table(pw, "covid_pairwise_severity_tests")
  print(pw[, c("label", "group_1", "group_2", "n_donors_1", "n_donors_2", "p", "p_holm")], digits = 3, row.names = FALSE)
  save_table(cd[cd$cell_type %in% COVID_SHOW, ], "covid_intervals_per_sample")
  save_table(covid_res[[1]]$literature$expected_changes, "covid_reported_changes_sources")
  print(ct_tests[, c("cohort", "cell_type", "n_healthy_donors", "n_severe_critical_donors",
                     "median_log2_vs_healthy_severe_critical", "p_severe_critical", "p_all_covid")], digits = 3, row.names = FALSE)
  panels$C <- panel_covid_severity(cd, pw)
  covid_est <- panel_covid_intervals(cd)
  save_table(covid_est$effects, "covid_effect_bootstrap")
  print(covid_est$effects, digits = 3, row.names = FALSE)
  panels$D <- covid_est$plot
}

if (length(panels)) {
  layout <- list()
  if (!is.null(panels$A)) layout$hiv <- panels$A + panels$B + plot_layout(widths = c(1, 2))
  if (!is.null(panels$C)) layout$covid <- panels$C + panels$D + plot_layout(widths = c(1, 1.5))
  fig <- wrap_plots(layout, ncol = 1, heights = if (length(layout) == 2) c(1, 1) else 1) +
    plot_annotation(tag_levels = "A") &
    theme(plot.tag = element_text(face = "bold", size = 13))
  save_figure(fig, "literature_validation_grid", width = 16, height = if (length(layout) == 2) 13 else 6.5)
}

shap_cells <- list()
if (!is.null(hiv$shap)) for (ct in c("CD4", "CD8"))
  shap_cells[[paste0("hiv_", ct)]] <- beeswarm_pair(hiv$shap, ct, paste("HIV cohort:", CELL_LABELS[[ct]]))
covid_shap <- Filter(function(r) !is.null(r$shap), covid_res)
if (length(covid_shap)) for (ct in "NK")
  shap_cells[[paste0("covid_", ct)]] <- beeswarm_pair(covid_shap[[1]]$shap, ct,
                                                       paste0("COVID-19 cohort (", names(covid_shap)[1], "): ", CELL_LABELS[[ct]]))
if (length(shap_cells)) {
  tab <- do.call(rbind, Map(function(k, x) cbind(cohort = sub("_.*$", "", k), x$table), names(shap_cells), shap_cells))
  save_table(tab, "shap_top_genes")
  fig2 <- wrap_plots(lapply(shap_cells, `[[`, "plot"), ncol = 2) +
    plot_layout(guides = "collect") &
    theme(legend.position = "bottom", legend.direction = "horizontal", legend.box = "horizontal")
  save_figure(fig2, "literature_shap_beeswarm", width = 15, height = 6 * ceiling(length(shap_cells) / 2) + 1.2)
}

message("Done: ", OUT_DIR)
