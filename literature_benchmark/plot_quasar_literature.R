#!/usr/bin/env Rscript
## Figures for the literature validation of QUASAR (run run_quasar_literature.R first).
##   Figure 1 (literature_validation_grid):
##     A  HIV: per-sample CD4/CD8 ratio vs the reported group medians (IQR), one-sample
##        Wilcoxon signed-rank test of log ratio against the log reported median
##     B  HIV: per-sample CD4 and CD8 estimates with 95% CI and 95% PI
##     C  COVID: myeloid/lymphoid ratio (classical + non-classical monocytes over CD4 + CD8 +
##        B + NK) per sample, healthy vs COVID; QUASAR with 95% CI and 95% PI next to flow.
##        The ratio's intervals combine the cell-type intervals on the log scale (delta
##        method, cell types treated as independent; the bounds are converted to SEs)
##     D  COVID: classical monocytes over days since symptom onset, split into DSM-low and
##        DSM-high patients as in the paper's Figure 5A; QUASAR with 95% CI and 95% PI next
##        to flow; dashed lines = healthy medians
##   Supplementary figure (literature_covid_coverage): per flow-measured cell type, the share
##     of flow values inside QUASAR's 95% CI and 95% PI, and the median interval widths
##   Supplementary figure (literature_covid_effects): COVID-vs-healthy effect (log2 fold change
##     of donor means) for the ten flow-measured cell types, QUASAR against flow, donor bootstrap
##   Supplementary figure (literature_covid_composition_check):
##     A  mean composition, flow vs QUASAR, healthy vs COVID; QUASAR's extra reference classes
##        (Other_T, Ungated, rest) and flow's share outside its ten gates shown separately
##     B  mean level per cell type, QUASAR vs flow, raw and renormalised to the ten shared types
##   Supplementary figure (literature_covid_rare_celltypes): the paper's two named findings,
##     pDC and non-classical monocytes (healthy vs COVID boxplots with RMSE / Pearson / JSD
##     boxes, and quasar_coverage_plot with CI and PI against flow)
##   Figure 2 (literature_shap_beeswarm): SHAP beeswarm, top genes, with member SD,
##     for CD4 and CD8 (HIV) and pDC and non-classical monocytes (COVID)
## Usage: Rscript plot_quasar_literature.R
##        COVID_RUN=covid_atlas Rscript plot_quasar_literature.R   (COVID panels from the run trained on
##        the benchmark's COVID atlas; written to figures_covid_atlas/ and tables_covid_atlas/)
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

COVID_RUN <- Sys.getenv("COVID_RUN", "covid")
RUN_TAG <- if (COVID_RUN == "covid") "" else paste0("_", COVID_RUN)
FIG_DIR <- file.path(OUT_DIR, paste0("figures", RUN_TAG))
TAB_DIR <- file.path(OUT_DIR, paste0("tables", RUN_TAG))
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

CELL_LABELS <- c(CD4 = "CD4 T cells", CD8 = "CD8 T cells", pDC = "pDC", Mono_Nonclassical = "Non-classical monocytes")
MARKERS <- list(
  CD4 = c("CD4", "IL7R", "MAL", "CD40LG", "LEF1", "TCF7", "CCR7", "CD28", "CD3D", "CD3E", "CD3G", "TRAC"),
  CD8 = c("CD8A", "CD8B", "LINC02446", "GZMK", "CD3D", "CD3E", "CD3G", "TRAC"),
  pDC = c("LILRA4", "CLEC4C", "IL3RA", "IRF7", "TCF4", "PTCRA", "SERPINF1", "ITM2C", "PLD4", "GZMB"),
  Mono_Nonclassical = c("FCGR3A", "CDKN1C", "MS4A7", "CX3CR1", "HES4", "RHOC", "LST1", "SIGLEC10")
)
GROUP_COLOURS  <- c(Control = "#4477AA", HIV = "#CC6677", Healthy = "#4477AA", COVID = "#CC6677")
SOURCE_COLOURS <- c(QUASAR = "#332288", Literature = "#BBBBBB", `Flow cytometry` = "#DDCC77")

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

panel_hiv_intervals <- function(sig) {
  d <- sig$data
  d$cell_label <- factor(CELL_LABELS[d$cell_type], levels = CELL_LABELS[c("CD4", "CD8")])
  d <- do.call(rbind, lapply(split(d, list(d$cell_type, d$group), drop = TRUE), function(x) {
    x <- x[order(x$estimate), ]
    x$rank <- seq_len(nrow(x))
    x
  }))
  ci_levels <- c("Entirely on the HIV side of the control median", "Overlaps the control median")
  d$ci_class <- factor(ifelse(d$ci_beyond, ci_levels[1], ci_levels[2]), levels = ci_levels)
  d <- with_all_levels(d, "ci_class", c("ci_lower", "ci_upper"))
  ref <- unique(d[, c("cell_label", "control_median")])
  ggplot(d, aes(x = rank)) +
    geom_linerange(aes(ymin = pi_lower * 100, ymax = pi_upper * 100), colour = "grey82", linewidth = 0.6) +
    geom_hline(data = ref, aes(yintercept = control_median * 100, linetype = "Control median"),
               colour = "grey20", linewidth = 0.5) +
    geom_linerange(aes(ymin = ci_lower * 100, ymax = ci_upper * 100, colour = ci_class), linewidth = 1.6, na.rm = TRUE) +
    geom_point(aes(y = estimate * 100, fill = group), shape = 21, size = 1.6, colour = "black", stroke = 0.3) +
    facet_grid(cell_label ~ group, scales = "free", space = "free_x") +
    scale_colour_manual(values = setNames(c("#B2182B", "#C9C2E3"), ci_levels), name = "95% CI", drop = FALSE) +
    scale_linetype_manual(values = c("Control median" = "22"), name = NULL) +
    scale_fill_manual(values = GROUP_COLOURS[c("Control", "HIV")], name = NULL) +
    scale_y_continuous(breaks = scales::breaks_extended(n = 6), labels = plain_axis) +
    labs(x = "Samples (ordered by estimate; grey bars: 95% prediction interval)", y = "Estimated proportion (%)") +
    base_theme() +
    theme(axis.text.x = element_blank(), axis.ticks.x = element_blank(), panel.grid.major.x = element_blank(),
          legend.box = "vertical")
}

## ---------------------------------------------------------------------
## COVID: healthy vs COVID, coverage, metrics
## ---------------------------------------------------------------------
covid_groups <- function(res, cts) {
  md <- res$sample_metadata
  long <- do.call(rbind, lapply(cts, function(ct) rbind(
    data.frame(sample = rownames(res$cell_proportions), cell_type = ct, source = "QUASAR",
               value = res$cell_proportions[, ct]),
    data.frame(sample = rownames(res$ground_truth), cell_type = ct, source = "Flow cytometry",
               value = res$ground_truth[, ct]))))
  idx <- match(long$sample, rownames(md))
  long$donor <- md$donor_id[idx]
  long$group <- ifelse(md$group[idx] == "HC", "Healthy", "COVID")
  long$timepoint <- md$timepoint[idx]
  long$DSM <- md$DSM[idx]
  donor <- stats::aggregate(value ~ donor + group + cell_type + source, long, mean)
  donor$group <- factor(donor$group, levels = c("Healthy", "COVID"))
  donor$source <- factor(donor$source, levels = c("QUASAR", "Flow cytometry"))
  tests <- do.call(rbind, lapply(cts, function(ct) do.call(rbind, lapply(levels(donor$source), function(s) {
    x <- donor[donor$cell_type == ct & donor$source == s, ]
    t0 <- long[long$cell_type == ct & long$source == s & long$timepoint %in% c("HC", "T0"), ]
    cv <- long[long$cell_type == ct & long$source == s & long$group == "COVID" & is.finite(long$DSM), ]
    data.frame(cell_type = ct, source = s,
               n_healthy_donors = sum(x$group == "Healthy"), n_covid_donors = sum(x$group == "COVID"),
               median_healthy = stats::median(x$value[x$group == "Healthy"]),
               median_covid = stats::median(x$value[x$group == "COVID"]),
               direction = ifelse(stats::median(x$value[x$group == "COVID"]) < stats::median(x$value[x$group == "Healthy"]), "lower in COVID", "higher in COVID"),
               wilcoxon_p_donor_means = stats::wilcox.test(value ~ group, data = x, exact = FALSE)$p.value,
               wilcoxon_p_T0_only = tryCatch(stats::wilcox.test(value ~ group, data = t0, exact = FALSE)$p.value, error = function(e) NA_real_),
               spearman_rho_DSM = suppressWarnings(stats::cor(cv$value, cv$DSM, method = "spearman")),
               spearman_p_DSM = suppressWarnings(stats::cor.test(cv$value, cv$DSM, method = "spearman", exact = FALSE)$p.value))
  }))))
  list(donor = donor, samples = long, tests = tests)
}

metrics_box <- function(mt, ct) {
  r <- mt[mt$cell_type == ct, ]
  label <- sprintf("RMSE = %s pp\nPearson r = %.2f\nJSD = %.2f",
                   format(signif(r$RMSE * 100, 2), drop0trailing = TRUE), r[["Pearson r"]], r$JSD)
  ggplot() +
    annotate("label", x = 0.5, y = 0.5, label = label, size = 3.2, fill = "grey96", lineheight = 1.1,
             label.padding = grid::unit(0.45, "lines")) +
    scale_x_continuous(limits = c(0, 1), expand = c(0, 0)) +
    scale_y_continuous(limits = c(0, 1), expand = c(0, 0)) +
    theme_void()
}

panel_covid_groups <- function(cg, mt) {
  dodge <- position_dodge(width = 0.75)
  shown <- intersect(c("pDC", "Mono_Nonclassical"), unique(cg$donor$cell_type))
  cols <- lapply(shown, function(ct) {
    d <- cg$donor[cg$donor$cell_type == ct, ]
    d$value <- d$value * 100
    d$cell_label <- CELL_LABELS[[ct]]
    p <- ggplot(d, aes(x = group, y = value, fill = source)) +
      geom_boxplot(position = dodge, width = 0.6, outlier.shape = NA, alpha = 0.55) +
      geom_point(aes(colour = source), position = position_jitterdodge(jitter.width = 0.12, dodge.width = 0.75, seed = SEED),
                 size = 1.5, alpha = 0.9, show.legend = FALSE) +
      facet_wrap(~cell_label) +
      scale_fill_manual(values = SOURCE_COLOURS[c("QUASAR", "Flow cytometry")], name = NULL) +
      scale_colour_manual(values = c(QUASAR = "#1B1150", `Flow cytometry` = "#8A7A2A")) +
      scale_y_continuous(breaks = scales::breaks_extended(n = 6), labels = plain_axis, expand = expansion(mult = c(0.05, 0.18))) +
      labs(x = NULL, y = if (ct == shown[1]) "Proportion of PBMCs (%), donor mean" else NULL) +
      base_theme()
    if (SHOW_P) {
      t <- cg$tests[cg$tests$cell_type == ct, ]
      top <- max(d$value)
      t$y <- top * ifelse(t$source == "QUASAR", 1.15, 1.06)
      t$label <- paste0(ifelse(t$source == "QUASAR", "QUASAR ", "Flow "), fmt_p(t$wilcoxon_p_donor_means))
      p <- p + geom_text(data = t, aes(x = 1.5, y = y, label = label, colour = source), inherit.aes = FALSE,
                         size = 3, show.legend = FALSE)
    }
    p / metrics_box(mt, ct) + plot_layout(heights = c(1, 0.17))
  })
  wrap_plots(cols, nrow = 1) + plot_layout(guides = "collect") & theme(legend.position = "bottom")
}

covid_subset <- function(res, cts) {
  pct <- function(m) { m <- m[, cts, drop = FALSE] * 100; colnames(m) <- unname(CELL_LABELS[cts]); m }
  list(cell_proportions = pct(res$cell_proportions), ci_lower = pct(res$ci_lower), ci_upper = pct(res$ci_upper),
       pi_lower = pct(res$pi_lower), pi_upper = pct(res$pi_upper),
       ground_truth_proportions = pct(res$ground_truth))
}

covid_metrics <- function(res, cts) {
  est <- res$cell_proportions[, cts, drop = FALSE]
  gt <- res$ground_truth[rownames(est), cts, drop = FALSE]
  m <- suppressMessages(quasar_prop_metrics(est, gt))
  cov <- function(lo, hi) colMeans(gt >= lo[rownames(gt), cts, drop = FALSE] & gt <= hi[rownames(gt), cts, drop = FALSE])
  data.frame(cell_type = cts,
             RMSE = unname(m$cell_type_rmse[cts]),
             `Pearson r` = unname(m$pearson_celltype_cor[cts]),
             JSD = unname(m$per_celltype_jsd[cts]),
             `95% CI coverage` = unname(cov(res$ci_lower, res$ci_upper)),
             `95% PI coverage` = unname(cov(res$pi_lower, res$pi_upper)),
             mean_estimate = colMeans(est), mean_flow = colMeans(gt),
             check.names = FALSE)
}

## ---------------------------------------------------------------------
## COVID: disease effect for every flow-measured cell type, and monocyte time course
## ---------------------------------------------------------------------
FLOW_LABELS <- c(B = "B cells", CD4 = "CD4 T cells", CD8 = "CD8 T cells", NK = "NK cells",
                 Mono_Classical = "Classical monocytes", Mono_Nonclassical = "Non-classical monocytes",
                 mDC = "Myeloid DC", pDC = "Plasmacytoid DC", Gr = "Granulocytes", Baso = "Basophils")
FLOW_COLOURS <- c("#0072B2", "#E69F00", "#009E73", "#CC79A7", "#D55E00", "#56B4E9",
                  "#882255", "#332288", "#999933", "#661100")
LFC_PSEUDO <- 1e-4

covid_sample_frame <- function(res) {
  md <- res$sample_metadata
  s <- rownames(res$ground_truth)
  i <- match(s, rownames(md))
  data.frame(sample = s, donor = md$donor_id[i],
             group = ifelse(md$group[i] == "HC", "Healthy", "COVID"),
             days = suppressWarnings(as.numeric(md$days_since_symptom_onset[i])),
             timepoint = md$timepoint[i],
             severity = ifelse(md$group[i] == "HC", "Healthy",
                               ifelse(md$DSM_group[i] == "PC1_high", "DSM high",
                                      ifelse(md$DSM_group[i] == "PC1_low", "DSM low", NA_character_))))
}

MYELOID  <- c("Mono_Classical", "Mono_Nonclassical")
LYMPHOID <- c("CD4", "CD8", "B", "NK")

## Myeloid/lymphoid ratio per sample. QUASAR's interval for the ratio: each cell type's
## bound is turned into a standard error, the sums' SEs add in quadrature, and the ratio's
## interval is formed on the log scale (delta method; cell types treated as independent).
covid_ratio <- function(res) {
  sf <- covid_sample_frame(res)
  s <- sf$sample
  sum_ct <- function(m, cts) rowSums(m[s, cts, drop = FALSE])
  se_from <- function(lo, hi, cts, z) sqrt(rowSums(((res[[hi]][s, cts, drop = FALSE] - res[[lo]][s, cts, drop = FALSE]) / (2 * z))^2))
  z <- stats::qnorm(0.975)
  M <- sum_ct(res$cell_proportions, MYELOID); L <- sum_ct(res$cell_proportions, LYMPHOID)
  r <- M / L
  ci_se <- sqrt((se_from("ci_lower", "ci_upper", MYELOID, z) / M)^2 + (se_from("ci_lower", "ci_upper", LYMPHOID, z) / L)^2)
  pi_se <- sqrt((se_from("pi_lower", "pi_upper", MYELOID, z) / M)^2 + (se_from("pi_lower", "pi_upper", LYMPHOID, z) / L)^2)
  flow <- sum_ct(res$ground_truth, MYELOID) / sum_ct(res$ground_truth, LYMPHOID)
  d <- cbind(sf, ratio_quasar = r, ci_lower = r * exp(-z * ci_se), ci_upper = r * exp(z * ci_se),
             pi_lower = r * exp(-z * pi_se), pi_upper = r * exp(z * pi_se), ratio_flow = flow)
  d$flow_in_ci <- d$ratio_flow >= d$ci_lower & d$ratio_flow <= d$ci_upper
  d$flow_in_pi <- d$ratio_flow >= d$pi_lower & d$ratio_flow <= d$pi_upper
  dm <- stats::aggregate(cbind(ratio_quasar, ratio_flow) ~ donor + group, d, mean)
  wp <- function(v) stats::wilcox.test(v[dm$group == "COVID"], v[dm$group == "Healthy"], exact = FALSE)$p.value
  med <- function(v, g) stats::median(v[dm$group == g])
  summ <- data.frame(
    source = c("QUASAR", "Flow cytometry"),
    median_healthy_donors = c(med(dm$ratio_quasar, "Healthy"), med(dm$ratio_flow, "Healthy")),
    median_covid_donors = c(med(dm$ratio_quasar, "COVID"), med(dm$ratio_flow, "COVID")),
    wilcoxon_p_donor_means = c(wp(dm$ratio_quasar), wp(dm$ratio_flow)))
  summ$log2_fold_change <- log2(summ$median_covid_donors / summ$median_healthy_donors)
  summ$flow_in_ci <- c(mean(d$flow_in_ci), NA); summ$flow_in_pi <- c(mean(d$flow_in_pi), NA)
  summ$spearman_quasar_vs_flow <- c(stats::cor(d$ratio_quasar, d$ratio_flow, method = "spearman"), NA)
  ref <- stats::median(d$ratio_quasar[d$group == "Healthy"])
  d$ci_beyond_healthy_median <- d$ci_lower > ref
  summ$share_ci_beyond_healthy_median_covid <- c(mean(d$ci_beyond_healthy_median[d$group == "COVID"]), NA)
  summ$share_ci_beyond_healthy_median_healthy <- c(mean(d$ci_beyond_healthy_median[d$group == "Healthy"]), NA)
  list(data = d, summary = summ)
}

panel_ratio <- function(cr) {
  d <- cr$data
  d$group <- factor(d$group, levels = c("Healthy", "COVID"))
  ref <- stats::median(d$ratio_quasar[d$group == "Healthy"])
  d <- do.call(rbind, lapply(split(d, d$group), function(x) { x <- x[order(x$ratio_quasar), ]; x$rank <- seq_len(nrow(x)); x }))
  ci_levels <- c("Entirely on the COVID side of the healthy median", "Overlaps the healthy median")
  d$ci_class <- factor(ifelse(d$ci_lower > ref, ci_levels[1], ci_levels[2]), levels = ci_levels)
  d <- with_all_levels(d, "ci_class", c("ci_lower", "ci_upper"))
  ggplot(d, aes(x = rank)) +
    geom_linerange(aes(ymin = pi_lower, ymax = pi_upper), colour = "grey82", linewidth = 0.6) +
    geom_hline(aes(yintercept = ref, linetype = "Healthy median"), colour = "grey20", linewidth = 0.5) +
    geom_linerange(aes(ymin = ci_lower, ymax = ci_upper, colour = ci_class), linewidth = 1.6, na.rm = TRUE) +
    geom_point(aes(y = ratio_flow, shape = "Flow cytometry"), colour = SOURCE_COLOURS[["Flow cytometry"]], size = 2.6,
               position = position_nudge(x = 0.32)) +
    geom_point(aes(y = ratio_quasar, fill = group), shape = 21, size = 1.8, colour = "black", stroke = 0.3) +
    facet_grid(. ~ group, scales = "free_x", space = "free_x") +
    scale_colour_manual(values = setNames(c("#B2182B", "#C9C2E3"), ci_levels), name = "95% CI", drop = FALSE) +
    scale_linetype_manual(values = c("Healthy median" = "22"), name = NULL) +
    scale_shape_manual(values = c("Flow cytometry" = 18), name = NULL) +
    scale_fill_manual(values = GROUP_COLOURS[c("Healthy", "COVID")], name = NULL) +
    scale_y_log10(breaks = c(0.01, 0.02, 0.05, 0.1, 0.2, 0.5, 1, 2, 5), labels = plain_axis) +
    labs(x = "Samples (ordered by estimate; grey bars: 95% prediction interval)",
         y = "Monocytes / lymphocytes (log scale)") +
    base_theme() +
    theme(axis.text.x = element_blank(), axis.ticks.x = element_blank(), panel.grid.major.x = element_blank(),
          legend.box = "vertical")
}

donor_means <- function(m, donor) {
  sums <- rowsum(m, donor)
  sums / as.vector(table(donor)[rownames(sums)])
}

covid_effects <- function(res, n_boot = 2000L) {
  sf <- covid_sample_frame(res)
  cts <- intersect(names(FLOW_LABELS), colnames(res$ground_truth))
  flow <- donor_means(res$ground_truth[sf$sample, cts, drop = FALSE], sf$donor)
  est  <- donor_means(res$cell_proportions[sf$sample, cts, drop = FALSE], sf$donor)
  grp  <- sf$group[match(rownames(flow), sf$donor)]
  lfc  <- function(M, h, c) log2(colMeans(M[c, , drop = FALSE]) + LFC_PSEUDO) - log2(colMeans(M[h, , drop = FALSE]) + LFC_PSEUDO)
  h <- which(grp == "Healthy"); c <- which(grp == "COVID")
  set.seed(SEED)
  boot <- replicate(n_boot, {
    hb <- sample(h, replace = TRUE); cb <- sample(c, replace = TRUE)
    c(lfc(est, hb, cb), lfc(flow, hb, cb))
  })
  k <- length(cts)
  q <- function(rows, pr) apply(boot[rows, , drop = FALSE], 1, stats::quantile, pr, na.rm = TRUE)
  wp <- function(M) vapply(cts, function(ct) stats::wilcox.test(M[c, ct], M[h, ct], exact = FALSE)$p.value, numeric(1))
  tab <- data.frame(cell_type = cts, label = unname(FLOW_LABELS[cts]),
                    n_healthy_donors = length(h), n_covid_donors = length(c),
                    mean_healthy_flow = colMeans(flow[h, , drop = FALSE]), mean_covid_flow = colMeans(flow[c, , drop = FALSE]),
                    mean_healthy_quasar = colMeans(est[h, , drop = FALSE]), mean_covid_quasar = colMeans(est[c, , drop = FALSE]),
                    lfc_flow = lfc(flow, h, c), lfc_flow_lower = q(k + seq_len(k), 0.025), lfc_flow_upper = q(k + seq_len(k), 0.975),
                    lfc_quasar = lfc(est, h, c), lfc_quasar_lower = q(seq_len(k), 0.025), lfc_quasar_upper = q(seq_len(k), 0.975),
                    wilcoxon_p_flow = wp(flow), wilcoxon_p_quasar = wp(est))
  tab$same_direction <- sign(tab$lfc_flow) == sign(tab$lfc_quasar)
  summ <- data.frame(n_cell_types = k, same_direction = sum(tab$same_direction),
                     pearson_lfc = stats::cor(tab$lfc_flow, tab$lfc_quasar),
                     spearman_lfc = stats::cor(tab$lfc_flow, tab$lfc_quasar, method = "spearman"),
                     spearman_p = stats::cor.test(tab$lfc_flow, tab$lfc_quasar, method = "spearman", exact = FALSE)$p.value,
                     n_significant_flow = sum(tab$wilcoxon_p_flow < 0.05),
                     n_significant_flow_recovered = sum(tab$wilcoxon_p_flow < 0.05 & tab$wilcoxon_p_quasar < 0.05 & tab$same_direction))
  list(table = tab, summary = summ)
}

panel_covid_effects <- function(ef) {
  d <- ef$table
  d$label <- factor(d$label, levels = unname(FLOW_LABELS[names(FLOW_LABELS) %in% d$cell_type]))
  lim <- max(abs(unlist(d[, c("lfc_flow_lower", "lfc_flow_upper", "lfc_quasar_lower", "lfc_quasar_upper")])), na.rm = TRUE) * 1.05
  ggplot(d, aes(lfc_flow, lfc_quasar, colour = label)) +
    geom_hline(yintercept = 0, colour = "grey75", linewidth = 0.3) +
    geom_vline(xintercept = 0, colour = "grey75", linewidth = 0.3) +
    geom_abline(slope = 1, intercept = 0, linetype = 2, colour = "grey40") +
    geom_errorbar(aes(ymin = lfc_quasar_lower, ymax = lfc_quasar_upper), width = 0, linewidth = 0.45, alpha = 0.7) +
    geom_errorbar(aes(xmin = lfc_flow_lower, xmax = lfc_flow_upper), width = 0, linewidth = 0.45, alpha = 0.7,
                  orientation = "y") +
    geom_point(size = 3) +
    scale_colour_manual(values = setNames(FLOW_COLOURS[seq_along(levels(d$label))], levels(d$label)), name = NULL) +
    scale_x_continuous(limits = c(-lim, lim), breaks = scales::breaks_extended(n = 7), labels = plain_axis) +
    scale_y_continuous(limits = c(-lim, lim), breaks = scales::breaks_extended(n = 7), labels = plain_axis) +
    coord_equal() +
    guides(colour = guide_legend(ncol = 1)) +
    labs(x = "COVID vs healthy, flow cytometry (log2 fold change)",
         y = "COVID vs healthy, QUASAR (log2 fold change)") +
    base_theme() +
    theme(legend.position = "right")
}

covid_monocyte_course <- function(res, ct = "Mono_Classical") {
  sf <- covid_sample_frame(res)
  iv <- function(f) res[[f]][sf$sample, ct]
  na <- rep(NA_real_, nrow(sf))
  d <- rbind(cbind(sf, source = "QUASAR", value = res$cell_proportions[sf$sample, ct],
                   ci_lower = iv("ci_lower"), ci_upper = iv("ci_upper"), pi_lower = iv("pi_lower"), pi_upper = iv("pi_upper")),
             cbind(sf, source = "Flow cytometry", value = res$ground_truth[sf$sample, ct],
                   ci_lower = na, ci_upper = na, pi_lower = na, pi_upper = na))
  cv <- d[d$group == "COVID" & is.finite(d$days), ]
  sp <- function(s) { x <- cv[cv$source == s, ]
    suppressWarnings(stats::cor.test(x$value, x$days, method = "spearman", exact = FALSE)) }
  q <- cv[cv$source == "QUASAR", ]; f <- cv[cv$source == "Flow cytometry", ]
  f <- f[match(q$sample, f$sample), ]
  tab <- data.frame(cell_type = ct, n_covid_samples = nrow(q), n_covid_donors = length(unique(q$donor)),
                    spearman_days_quasar = unname(sp("QUASAR")$estimate), p_days_quasar = sp("QUASAR")$p.value,
                    spearman_days_flow = unname(sp("Flow cytometry")$estimate), p_days_flow = sp("Flow cytometry")$p.value,
                    pearson_quasar_vs_flow_covid = stats::cor(q$value, f$value),
                    healthy_median_quasar = stats::median(d$value[d$group == "Healthy" & d$source == "QUASAR"]),
                    healthy_median_flow = stats::median(d$value[d$group == "Healthy" & d$source == "Flow cytometry"]))
  qa <- d[d$source == "QUASAR", ]; fl <- d$value[d$source == "Flow cytometry"][match(qa$sample, d$sample[d$source == "Flow cytometry"])]
  tab$flow_in_ci_all <- mean(fl >= qa$ci_lower & fl <= qa$ci_upper)
  tab$flow_in_pi_all <- mean(fl >= qa$pi_lower & fl <= qa$pi_upper)
  tab$median_ci_width_pp <- 100 * stats::median(qa$ci_upper - qa$ci_lower)
  tab$median_pi_width_pp <- 100 * stats::median(qa$pi_upper - qa$pi_lower)
  list(data = d, table = tab)
}

panel_monocyte_course <- function(mc) {
  d <- mc$data
  for (f in c("value", "ci_lower", "ci_upper", "pi_lower", "pi_upper")) d[[f]] <- d[[f]] * 100
  d$source <- factor(d$source, levels = c("QUASAR", "Flow cytometry"))
  cv <- d[d$group == "COVID" & is.finite(d$days) & !is.na(d$severity), ]
  cv$severity <- factor(cv$severity, levels = c("DSM low", "DSM high"))
  cv$x <- cv$days + ifelse(cv$source == "QUASAR", -0.25, 0.25)
  q <- cv[cv$source == "QUASAR", ]
  hl <- stats::aggregate(value ~ source, d[d$group == "Healthy", ], stats::median)
  ggplot(cv, aes(x, value, colour = source)) +
    facet_wrap(~severity, nrow = 1) +
    geom_hline(data = hl, aes(yintercept = value, colour = source), linetype = 2, linewidth = 0.5) +
    geom_smooth(aes(group = source), method = "loess", formula = y ~ x, span = 1, se = FALSE, linewidth = 1, alpha = 0.8) +
    geom_linerange(data = q, aes(ymin = pi_lower, ymax = pi_upper, linetype = "95% prediction interval"),
                   colour = "grey65", linewidth = 0.6) +
    geom_linerange(data = q, aes(ymin = ci_lower, ymax = ci_upper, linetype = "95% confidence interval"),
                   colour = "#7A68B0", linewidth = 1.8) +
    geom_point(size = 2) +
    scale_linetype_manual(values = c("95% confidence interval" = "solid", "95% prediction interval" = "solid"),
                          breaks = c("95% confidence interval", "95% prediction interval"), name = NULL,
                          guide = guide_legend(override.aes = list(colour = c("#7A68B0", "grey65"), linewidth = c(1.8, 0.6)))) +
    scale_colour_manual(values = SOURCE_COLOURS[c("QUASAR", "Flow cytometry")], name = NULL) +
    scale_x_continuous(breaks = scales::breaks_extended(n = 7), labels = plain_axis) +
    scale_y_continuous(breaks = scales::breaks_extended(n = 7), labels = plain_axis) +
    labs(x = "Days since symptom onset", y = "Classical monocytes (% of PBMCs)") +
    base_theme() +
    theme(legend.box = "vertical")
}

panel_covid_coverage <- function(ca) {
  ord <- ca$label[order(ca$mean_flow_pct)]
  d <- rbind(
    data.frame(label = ca$label, metric = "Flow value inside the interval", interval = "95% CI", value = ca$flow_in_ci * 100),
    data.frame(label = ca$label, metric = "Flow value inside the interval", interval = "95% PI", value = ca$flow_in_pi * 100),
    data.frame(label = ca$label, metric = "Median interval width", interval = "95% CI", value = ca$median_ci_width_pp),
    data.frame(label = ca$label, metric = "Median interval width", interval = "95% PI", value = ca$median_pi_width_pp))
  d$label <- factor(d$label, levels = ord)
  d$metric <- factor(d$metric, levels = c("Flow value inside the interval", "Median interval width"),
                     labels = c("Flow value inside the interval (% of samples)", "Median interval width (percentage points)"))
  target <- data.frame(metric = factor(levels(d$metric)[1], levels = levels(d$metric)), x = 95)
  ggplot(d, aes(value, label, colour = interval)) +
    geom_vline(data = target, aes(xintercept = x), linetype = 2, colour = "grey40") +
    geom_line(aes(group = label), colour = "grey80", linewidth = 0.6) +
    geom_point(size = 2.8) +
    facet_wrap(~metric, scales = "free_x", nrow = 1) +
    scale_colour_manual(values = c("95% CI" = "#7A68B0", "95% PI" = "grey45"), name = NULL) +
    scale_x_continuous(breaks = scales::breaks_extended(n = 6), labels = plain_axis, expand = expansion(mult = c(0.03, 0.08))) +
    labs(x = NULL, y = NULL) +
    base_theme()
}

covid_coverage_all <- function(res) {
  sf <- covid_sample_frame(res)
  cts <- intersect(names(FLOW_LABELS), colnames(res$ground_truth))
  do.call(rbind, lapply(cts, function(ct) {
    fl <- res$ground_truth[sf$sample, ct]
    inside <- function(lo, hi) fl >= res[[lo]][sf$sample, ct] & fl <= res[[hi]][sf$sample, ct]
    data.frame(cell_type = ct, label = unname(FLOW_LABELS[ct]), mean_flow_pct = 100 * mean(fl),
               mean_quasar_pct = 100 * mean(res$cell_proportions[sf$sample, ct]),
               flow_in_ci = mean(inside("ci_lower", "ci_upper")), flow_in_pi = mean(inside("pi_lower", "pi_upper")),
               median_ci_width_pp = 100 * stats::median(res$ci_upper[sf$sample, ct] - res$ci_lower[sf$sample, ct]),
               median_pi_width_pp = 100 * stats::median(res$pi_upper[sf$sample, ct] - res$pi_lower[sf$sample, ct]))
  }))
}

## ---------------------------------------------------------------------
## COVID: where QUASAR puts the mass, and a comparison on the ten shared cell types
## ---------------------------------------------------------------------
covid_composition <- function(res) {
  sf <- covid_sample_frame(res)
  flow_ct <- intersect(names(FLOW_LABELS), colnames(res$ground_truth))
  est <- res$cell_proportions[sf$sample, , drop = FALSE]
  gt  <- res$ground_truth[sf$sample, flow_ct, drop = FALSE]
  extra <- setdiff(colnames(est), flow_ct)
  grp <- function(x) ifelse(x %in% flow_ct, unname(FLOW_LABELS[x]),
                            ifelse(x == "Other_T", "Other T cells (QUASAR only)",
                                   ifelse(x == "Ungated", "Ungated (QUASAR only)", "Other reference classes (QUASAR only)")))
  q <- do.call(rbind, lapply(c("Healthy", "COVID"), function(g) {
    m <- colMeans(est[sf$group == g, , drop = FALSE])
    data.frame(source = "QUASAR", group = g, class = names(m), category = grp(names(m)), mean = unname(m))
  }))
  f <- do.call(rbind, lapply(c("Healthy", "COVID"), function(g) {
    m <- colMeans(gt[sf$group == g, , drop = FALSE])
    rbind(data.frame(source = "Flow cytometry", group = g, class = names(m), category = grp(names(m)), mean = unname(m)),
          data.frame(source = "Flow cytometry", group = g, class = "not_measured", category = "Not measured by flow",
                     mean = 1 - sum(m)))
  }))
  per_class <- rbind(q, f)
  ## renormalised to the ten shared types
  est10 <- est[, flow_ct, drop = FALSE]; est10 <- est10 / rowSums(est10)
  gt10  <- gt / rowSums(gt)
  donor <- sf$donor; g <- sf$group[match(rownames(donor_means(gt10, donor)), sf$donor)]
  dm_q <- donor_means(est10, donor); dm_f <- donor_means(gt10, donor)
  h <- g == "Healthy"; c <- g == "COVID"
  lfc <- function(M) log2(colMeans(M[c, , drop = FALSE]) + LFC_PSEUDO) - log2(colMeans(M[h, , drop = FALSE]) + LFC_PSEUDO)
  cmp <- data.frame(cell_type = flow_ct, label = unname(FLOW_LABELS[flow_ct]),
                    mean_flow_raw = colMeans(gt), mean_quasar_raw = colMeans(est[, flow_ct, drop = FALSE]),
                    mean_flow_renorm = colMeans(gt10), mean_quasar_renorm = colMeans(est10),
                    rmse_raw = sqrt(colMeans((est[, flow_ct, drop = FALSE] - gt)^2)),
                    rmse_renorm = sqrt(colMeans((est10 - gt10)^2)),
                    pearson_raw = vapply(flow_ct, function(k) suppressWarnings(stats::cor(est[, k], gt[, k])), numeric(1)),
                    pearson_renorm = vapply(flow_ct, function(k) suppressWarnings(stats::cor(est10[, k], gt10[, k])), numeric(1)),
                    lfc_flow_renorm = lfc(dm_f), lfc_quasar_renorm = lfc(dm_q))
  cmp$same_direction_renorm <- sign(cmp$lfc_flow_renorm) == sign(cmp$lfc_quasar_renorm)
  extra_tab <- stats::aggregate(mean ~ class + group, q[q$class %in% extra, ], sum)
  summ <- data.frame(
    quasar_share_on_flow_types = mean(rowSums(est[, flow_ct, drop = FALSE])),
    flow_measured_fraction = mean(rowSums(gt)),
    quasar_other_T = if ("Other_T" %in% colnames(est)) mean(est[, "Other_T"]) else NA_real_,
    quasar_ungated = if ("Ungated" %in% colnames(est)) mean(est[, "Ungated"]) else NA_real_,
    mean_abs_log2_level_ratio_raw = mean(abs(log2(cmp$mean_quasar_raw / cmp$mean_flow_raw))),
    mean_abs_log2_level_ratio_renorm = mean(abs(log2(cmp$mean_quasar_renorm / cmp$mean_flow_renorm))),
    mean_rmse_raw = mean(cmp$rmse_raw), mean_rmse_renorm = mean(cmp$rmse_renorm),
    same_direction_renorm = sum(cmp$same_direction_renorm),
    spearman_lfc_renorm = stats::cor(cmp$lfc_flow_renorm, cmp$lfc_quasar_renorm, method = "spearman"))
  list(per_class = per_class, comparison = cmp, extra = extra_tab, summary = summ)
}
`%||%` <- function(a, b) if (is.null(a)) b else a

panel_composition <- function(cc) {
  d <- stats::aggregate(mean ~ source + group + category, cc$per_class, sum)
  cats <- c(unname(FLOW_LABELS), "Other T cells (QUASAR only)", "Ungated (QUASAR only)",
            "Other reference classes (QUASAR only)", "Not measured by flow")
  cols <- c(setNames(FLOW_COLOURS, unname(FLOW_LABELS)),
            "Other T cells (QUASAR only)" = "#A6A6A6", "Ungated (QUASAR only)" = "#CFCFCF",
            "Other reference classes (QUASAR only)" = "#E6E6E6", "Not measured by flow" = "#F4F4F4")
  d$category <- factor(d$category, levels = rev(intersect(cats, unique(d$category))))
  d$bar <- factor(paste(d$source, d$group, sep = "\n"),
                  levels = c("Flow cytometry\nHealthy", "Flow cytometry\nCOVID", "QUASAR\nHealthy", "QUASAR\nCOVID"))
  ggplot(d, aes(bar, mean * 100, fill = category)) +
    geom_col(width = 0.7, colour = "white", linewidth = 0.2) +
    scale_fill_manual(values = cols, breaks = intersect(cats, unique(d$category)), name = NULL) +
    scale_y_continuous(breaks = seq(0, 100, 10), expand = expansion(mult = c(0, 0.02))) +
    labs(x = NULL, y = "Mean proportion (%)") +
    base_theme() +
    theme(legend.position = "right")
}

panel_renormalised <- function(cc) {
  d <- cc$comparison
  d$label <- factor(d$label, levels = unname(FLOW_LABELS[names(FLOW_LABELS) %in% d$cell_type]))
  rng <- range(100 * unlist(d[, c("mean_flow_raw", "mean_quasar_raw", "mean_flow_renorm", "mean_quasar_renorm")]))
  renorm <- paste0("Renormalised to the ", nrow(d), " shared types")
  ggplot(d, aes(colour = label)) +
    geom_abline(slope = 1, intercept = 0, linetype = 2, colour = "grey40") +
    geom_segment(aes(x = 100 * mean_flow_raw, y = 100 * mean_quasar_raw,
                     xend = 100 * mean_flow_renorm, yend = 100 * mean_quasar_renorm),
                 arrow = grid::arrow(length = grid::unit(0.15, "cm")), linewidth = 0.4, alpha = 0.7) +
    geom_point(aes(100 * mean_flow_raw, 100 * mean_quasar_raw, shape = "Raw"), size = 2.4, fill = "white", stroke = 0.9) +
    geom_point(aes(100 * mean_flow_renorm, 100 * mean_quasar_renorm, shape = renorm), size = 2.6) +
    scale_shape_manual(values = setNames(c(21, 16), c("Raw", renorm)), name = NULL) +
    scale_colour_manual(values = setNames(FLOW_COLOURS[seq_along(levels(d$label))], levels(d$label)), name = NULL) +
    scale_x_log10(limits = rng, breaks = c(0.1, 0.2, 0.5, 1, 2, 5, 10, 20, 50), labels = plain_axis) +
    scale_y_log10(limits = rng, breaks = c(0.1, 0.2, 0.5, 1, 2, 5, 10, 20, 50), labels = plain_axis) +
    coord_equal() +
    labs(x = "Flow cytometry, mean (%, log scale)", y = "QUASAR, mean (%, log scale)") +
    base_theme() +
    theme(legend.position = "right", legend.box = "vertical")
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
covid <- read_result(COVID_RUN)
## Flow types without a reference class (pDC, Baso in the atlas run) are dropped from the comparison
if (!is.null(covid) && !is.null(covid$ground_truth)) {
  shared <- intersect(colnames(covid$ground_truth), colnames(covid$cell_proportions))
  dropped <- setdiff(colnames(covid$ground_truth), shared)
  if (length(dropped)) message("Flow types without a QUASAR class in ", COVID_RUN, ": ", paste(dropped, collapse = ", "))
  covid$ground_truth <- covid$ground_truth[, shared, drop = FALSE]
}
covid_cts <- intersect(c("pDC", "Mono_Nonclassical"), colnames(covid$ground_truth))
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
  panels$B <- panel_hiv_intervals(sig)
  print(h$tests)
}

supp <- NULL
if (!is.null(covid)) {
  if (is.null(covid$ground_truth)) stop("COVID result carries no flow ground truth")
  ef <- covid_effects(covid)
  save_table(ef$table, "covid_effects_all_celltypes")
  save_table(ef$summary, "covid_effects_summary")
  mc <- covid_monocyte_course(covid)
  save_table(mc$table, "covid_classical_monocyte_time_course")
  save_table(mc$data, "covid_classical_monocyte_per_sample")
  cc <- covid_composition(covid)
  save_table(cc$per_class, "covid_composition_means")
  save_table(cc$comparison, "covid_renormalised_comparison")
  save_table(cc$summary, "covid_composition_summary")
  print(cc$summary, digits = 3, row.names = FALSE)
  print(cc$comparison[, c("label", "mean_flow_raw", "mean_quasar_raw", "mean_flow_renorm", "mean_quasar_renorm",
                          "pearson_renorm", "lfc_flow_renorm", "lfc_quasar_renorm")], digits = 2, row.names = FALSE)
  comp_fig <- panel_composition(cc) + panel_renormalised(cc) + plot_layout(widths = c(1, 1)) +
    plot_annotation(tag_levels = "A") & theme(plot.tag = element_text(face = "bold", size = 13))
  save_figure(comp_fig, "literature_covid_composition_check", width = 16, height = 6.5)
  ca <- covid_coverage_all(covid)
  save_table(ca, "covid_coverage_all_celltypes")
  print(ca, digits = 3, row.names = FALSE)
  cr <- covid_ratio(covid)
  save_table(cr$data, "covid_myeloid_lymphoid_ratio_per_sample")
  save_table(cr$summary, "covid_myeloid_lymphoid_ratio_summary")
  print(cr$summary, digits = 3, row.names = FALSE)
  panels$C <- panel_ratio(cr)
  panels$D <- panel_monocyte_course(mc)
  save_figure(panel_covid_coverage(ca), "literature_covid_coverage", width = 10, height = 5)
  save_figure(panel_covid_effects(ef), "literature_covid_effects", width = 9, height = 6)
  print(ef$table[, c("label", "lfc_flow", "lfc_quasar", "same_direction", "wilcoxon_p_flow", "wilcoxon_p_quasar")], digits = 3, row.names = FALSE)
  print(ef$summary, digits = 3, row.names = FALSE)
  print(mc$table, digits = 3, row.names = FALSE)

  cg <- covid_groups(covid, covid_cts)
  save_table(cg$tests, "covid_healthy_vs_covid_tests")
  save_table(cg$donor, "covid_donor_means")
  mt <- covid_metrics(covid, covid_cts)
  save_table(mt, "covid_metrics_pdc_ncm")
  save_table(interval_long(covid, covid_cts), "covid_pdc_ncm_intervals")
  cov_in <- covid_subset(covid, covid_cts)
  supp <- wrap_elements(full = panel_covid_groups(cg, mt)) +
    (quasar_coverage_plot(cov_in[c("cell_proportions", "ci_lower", "ci_upper", "pi_lower", "pi_upper")],
                          bulk = cov_in["ground_truth_proportions"], ylab = "Proportion of PBMCs (%)") + base_theme()) +
    plot_layout(widths = c(1, 1.3)) +
    plot_annotation(tag_levels = "A") &
    theme(plot.tag = element_text(face = "bold", size = 13))
}

if (length(panels)) {
  layout <- list()
  if (!is.null(panels$A)) layout$hiv <- panels$A + panels$B + plot_layout(widths = c(1, 2))
  if (!is.null(panels$C)) layout$covid <- panels$C + panels$D + plot_layout(widths = c(1, 1.4))
  fig <- wrap_plots(layout, ncol = 1) +
    plot_annotation(tag_levels = "A") &
    theme(plot.tag = element_text(face = "bold", size = 13))
  save_figure(fig, "literature_validation_grid", width = 15, height = if (length(layout) == 2) 13 else 6.5)
}
if (!is.null(supp)) save_figure(supp, "literature_covid_rare_celltypes", width = 15, height = 7)

shap_cells <- list()
if (!is.null(hiv$shap)) for (ct in c("CD4", "CD8"))
  shap_cells[[ct]] <- beeswarm_pair(hiv$shap, ct, paste("HIV cohort:", CELL_LABELS[[ct]]))
if (!is.null(covid$shap)) for (ct in covid_cts)
  shap_cells[[ct]] <- beeswarm_pair(covid$shap, ct, paste("COVID cohort:", CELL_LABELS[[ct]]))
if (length(shap_cells)) {
  save_table(do.call(rbind, lapply(shap_cells, `[[`, "table")), "shap_top_genes")
  fig2 <- wrap_plots(lapply(shap_cells, `[[`, "plot"), ncol = 2) +
    plot_layout(guides = "collect") &
    theme(legend.position = "bottom", legend.direction = "horizontal", legend.box = "horizontal")
  save_figure(fig2, "literature_shap_beeswarm", width = 15, height = 6 * ceiling(length(shap_cells) / 2) + 1.2)
}

message("Done: ", OUT_DIR)
