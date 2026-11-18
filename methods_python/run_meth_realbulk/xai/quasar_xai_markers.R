#!/usr/bin/env Rscript

options(stringsAsFactors = FALSE)

suppressPackageStartupMessages({
  library(ggplot2)
  library(patchwork)
  library(gridExtra)
})

QUASAR_R   <- Sys.getenv("QUASAR_R_DIR", "/home/sergej/Schreibtisch/program/quasar/R")
MODEL_DIR  <- Sys.getenv("QUASAR_MODEL_DIR", "/home/sergej/Schreibtisch/real_bulk/quasar_predictions")
OUT_DIR    <- Sys.getenv("XAI_OUT_DIR", "/home/sergej/Schreibtisch/program/proportion_decon_benchmark/methods_python/run_meth_realbulk/xai")
DATASETS   <- strsplit(Sys.getenv("XAI_DATASETS", "GSE107011,GSE120502"), ",")[[1]]
TOP_GRID   <- 20L
N_NULL     <- 2000L
SEED       <- 20261118L

source(file.path(QUASAR_R, "quasar_xai.R"))
source(file.path(QUASAR_R, "quasar_shap_plots.R"))

MARKERS <- list(
  Bcells    = c("MS4A1", "CD79A", "CD79B", "CD19", "CD22", "BANK1", "PAX5", "TNFRSF13C",
                "RALGPS2", "FCRLA", "VPREB3", "TCL1A"),
  CD4Tcells = c("CD3D", "CD3E", "CD3G", "TRAC", "CD4", "IL7R", "MAL", "CD40LG",
                "LEF1", "TCF7", "CCR7", "CD28"),
  CD8Tcells = c("CD3D", "CD3E", "CD3G", "TRAC", "CD8A", "CD8B", "LINC02446", "GZMK"),
  Monocytes = c("CD14", "LYZ", "FCN1", "S100A8", "S100A9", "CSF1R", "VCAN", "MNDA",
                "CTSS", "SERPINA1", "AIF1", "CD68"),
  NK        = c("NKG7", "GNLY", "KLRD1", "KLRF1", "PRF1", "GZMB", "NCAM1", "SH2D1B",
                "NCR1", "KLRC1")
)

CELL_LABELS <- c(Bcells = "B cells", CD4Tcells = "CD4 T cells", CD8Tcells = "CD8 T cells",
                 Monocytes = "Monocytes", NK = "NK cells", Unknown = "Unknown")
CELL_ORDER  <- names(CELL_LABELS)

CLASS_LEVELS  <- c("Marker of this cell type", "Marker of another cell type", "Other gene")
CLASS_COLOURS <- setNames(c(quasar_palette[["positive"]], quasar_palette[["accent"]], "#BDBDBD"), CLASS_LEVELS)

fig_dir <- file.path(OUT_DIR, "figures")
tab_dir <- file.path(OUT_DIR, "tables")
dir.create(fig_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(tab_dir, recursive = TRUE, showWarnings = FALSE)

save_figure <- function(plot, name, width, height, dpi = 300, dir = fig_dir) {
  pdf_device <- if (isTRUE(capabilities("cairo"))) grDevices::cairo_pdf else grDevices::pdf
  ggsave(file.path(dir, paste0(name, ".pdf")), plot, width = width, height = height, device = pdf_device, bg = "white")
  ggsave(file.path(dir, paste0(name, ".png")), plot, width = width, height = height, dpi = dpi, bg = "white")
  ggsave(file.path(dir, paste0(name, ".tiff")), plot, width = width, height = height, dpi = dpi,
         compression = "lzw", bg = "white")
}

save_table <- function(df, name, image = FALSE, width = 11, height = NULL) {
  utils::write.csv(df, file.path(tab_dir, paste0(name, ".csv")), row.names = FALSE)
  if (!image) return(invisible(NULL))
  shown <- df
  num <- vapply(shown, is.numeric, logical(1))
  shown[num] <- lapply(shown[num], function(v) vapply(v, function(x) if (abs(x - round(x)) < 1e-12) format(round(x), big.mark = ",")
                                                       else format(signif(x, 3), nsmall = 0, drop0trailing = TRUE), character(1)))
  grob <- gridExtra::tableGrob(shown, rows = NULL,
                               theme = gridExtra::ttheme_minimal(base_size = 9,
                                                                 core = list(fg_params = list(hjust = 0, x = 0.04)),
                                                                 colhead = list(fg_params = list(hjust = 0, x = 0.04, fontface = "bold"))))
  if (is.null(height)) height <- 0.6 + 0.26 * (nrow(shown) + 1)
  plot <- patchwork::wrap_elements(full = grob)
  save_figure(plot, name, width, height, dir = tab_dir)
}

cell_label <- function(x) factor(unname(CELL_LABELS[x]), levels = unname(CELL_LABELS[CELL_ORDER]))

marker_owner <- function(gene) {
  owners <- names(MARKERS)[vapply(MARKERS, function(m) gene %in% m, logical(1))]
  if (!length(owners)) return(NA_character_)
  if (setequal(owners, c("CD4Tcells", "CD8Tcells"))) return("T cells (CD4 + CD8)")
  paste(unname(CELL_LABELS[owners]), collapse = " + ")
}

marker_class <- function(gene, cell_type) {
  own   <- if (cell_type %in% names(MARKERS)) gene %in% MARKERS[[cell_type]] else rep(FALSE, length(gene))
  other <- gene %in% unlist(MARKERS[setdiff(names(MARKERS), cell_type)])
  factor(ifelse(own, CLASS_LEVELS[1], ifelse(other, CLASS_LEVELS[2], CLASS_LEVELS[3])), levels = CLASS_LEVELS)
}

auc_rank <- function(score, is_pos) {
  r <- rank(score)
  n1 <- sum(is_pos); n0 <- sum(!is_pos)
  (sum(r[is_pos]) - n1 * (n1 + 1) / 2) / (n1 * n0)
}

read_shap <- function(ds) {
  path <- file.path(MODEL_DIR, paste0(ds, "_quasar.rds"))
  if (!file.exists(path)) stop("Model not found: ", path)
  message("Reading ", path)
  fit <- readRDS(path)
  shap <- quasar_shap_object(fit)
  rm(fit)
  invisible(gc())
  shap
}

ranking_table <- function(shap) {
  tab <- shap$ranking
  tab <- do.call(rbind, lapply(split(tab, tab$cell_type), function(d) {
    d <- d[order(-d$mean_abs_shap), , drop = FALSE]
    d$importance_rank <- seq_len(nrow(d))
    d$importance_percentile <- 1 - (d$importance_rank - 1) / (nrow(d) - 1)
    d$mean_effect_z <- d$mean_effect / stats::sd(d$mean_effect)
    d
  }))
  rownames(tab) <- NULL
  tab$marker_class <- marker_class(tab$gene, tab$cell_type[1])
  for (ct in unique(tab$cell_type)) {
    i <- tab$cell_type == ct
    tab$marker_class[i] <- marker_class(tab$gene[i], ct)
  }
  tab
}

marker_labels <- function(ct) {
  function(x) {
    x <- sub("___.*$", "", as.character(x))
    own <- x %in% MARKERS[[ct]]
    parse(text = ifelse(own, sprintf('bolditalic("%s")', x), sprintf('italic("%s")', x)))
  }
}

expression_rank <- function(v) {
  if (length(unique(v)) < 2L) return(rep(0.5, length(v)))
  (rank(v) - 1) / (length(v) - 1)
}

van_der_corput <- function(n) {
  vapply(seq_len(n), function(i) {
    b <- 0; f <- 0.5
    while (i > 0) { b <- b + f * (i %% 2); i <- i %/% 2; f <- f / 2 }
    b
  }, numeric(1))
}

swarm_offset <- function(x, width = 0.38) {
  if (length(x) < 3L || stats::sd(x) == 0) return(rep(0, length(x)))
  d <- stats::density(x, n = 512)
  dens <- stats::approx(d$x, d$y, xout = x, rule = 2)$y
  dens <- dens / max(dens)
  (van_der_corput(length(x))[rank(x, ties.method = "first")] - 0.5) * 2 * width * dens
}

plain_axis <- function(x) format(x, trim = TRUE, drop0trailing = TRUE, scientific = FALSE)

beeswarm_data <- function(shap, ct, top) {
  k <- match(ct, shap$cell_types)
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

beeswarm_panels <- function(d, ct, header, first_row, last_col, last_row, point_size = 1.15, text_size = 9) {
  genes <- unique(d$gene[order(d$row)])
  ys <- scale_y_reverse(breaks = seq_along(genes), labels = marker_labels(ct)(genes),
                        expand = expansion(add = 0.6))
  sd_sum <- do.call(rbind, lapply(split(d, d$row), function(x) data.frame(
    row = x$row[1], median = stats::median(x$sd),
    q25 = stats::quantile(x$sd, 0.25), q75 = stats::quantile(x$sd, 0.75),
    q05 = stats::quantile(x$sd, 0.05), q95 = stats::quantile(x$sd, 0.95))))
  d$header <- header[1]
  sd_sum$header <- header[2]
  d$cell_label <- sd_sum$cell_label <- unname(CELL_LABELS[ct])
  base <- quasar_plot_theme(base_size = 10) +
    theme(panel.grid.major.y = element_blank(),
          panel.grid.minor.x = element_line(colour = "grey94", linewidth = 0.2),
          strip.background = element_rect(fill = "grey95", colour = NA),
          strip.text = element_text(face = "bold"),
          axis.text.y = element_text(size = text_size),
          plot.margin = margin(2, 10, 2, 2))
  left <- ggplot(d, aes(x = shap, y = y, colour = expression)) +
    geom_vline(xintercept = 0, colour = quasar_palette[["ink"]], linewidth = 0.35) +
    geom_point(size = point_size, alpha = 0.85, stroke = 0) +
    facet_grid(cell_label ~ header) +
    scale_x_continuous(breaks = scales::breaks_extended(n = 7), labels = plain_axis) +
    ys +
    scale_colour_viridis_c(option = "viridis", limits = c(0, 1), breaks = c(0, 0.5, 1),
                           labels = c("Low", "Median", "High"), name = "Expression\n(rank within gene)",
                           guide = guide_colourbar(barwidth = grid::unit(6, "cm"), title.position = "top")) +
    labs(x = "SHAP value\n(percentage points)", y = NULL) +
    base
  right <- ggplot(sd_sum, aes(y = row)) +
    geom_linerange(aes(xmin = q05, xmax = q95, colour = "5-95% of samples"), linewidth = 0.5) +
    geom_linerange(aes(xmin = q25, xmax = q75, colour = "Interquartile range"), linewidth = 2.4) +
    geom_point(aes(x = median, fill = "Median"), shape = 21, size = 2, colour = quasar_palette[["ink"]], stroke = 0.4) +
    facet_grid(cell_label ~ header) +
    scale_colour_manual(values = c("5-95% of samples" = "grey45", "Interquartile range" = quasar_palette[["spread"]]),
                        breaks = c("Interquartile range", "5-95% of samples"), name = "SD across members") +
    scale_fill_manual(values = c("Median" = "white"), name = NULL) +
    scale_x_continuous(limits = c(0, NA), expand = expansion(mult = c(0, 0.06)),
                       breaks = scales::breaks_extended(n = 4), labels = plain_axis) +
    scale_y_reverse(breaks = seq_along(genes), expand = expansion(add = 0.6)) +
    labs(x = "Member SD\n(percentage points)", y = NULL) +
    base +
    theme(axis.text.y = element_blank(), axis.ticks.y = element_blank())
  strip_off_x <- theme(strip.text.x = element_blank(), strip.background.x = element_blank())
  strip_off_y <- theme(strip.text.y = element_blank(), strip.background.y = element_blank())
  if (!first_row) { left <- left + strip_off_x; right <- right + strip_off_x }
  left <- left + strip_off_y
  if (!last_col) right <- right + strip_off_y
  if (!last_row) { left <- left + labs(x = NULL); right <- right + labs(x = NULL) }
  list(left, right)
}

dataset_figure <- function(shap, top) {
  cts <- intersect(names(MARKERS), shap$cell_types)
  n_samples <- dim(shap$phi_mean)[1]
  cells <- lapply(cts, function(ct) {
    pair <- beeswarm_panels(beeswarm_data(shap, ct, top), ct, header = c(unname(CELL_LABELS[ct]), "Member SD"),
                            first_row = TRUE, last_col = FALSE, last_row = TRUE,
                            point_size = if (n_samples > 50L) 0.8 else 1.4, text_size = 8.5)
    pair[[1]] + pair[[2]] + plot_layout(widths = c(2.3, 1))
  })
  wrap_plots(cells, design = "AABBCC\n#DDEE#") +
    plot_layout(guides = "collect") &
    theme(legend.position = "bottom", legend.direction = "horizontal", legend.box = "horizontal",
          legend.box.just = "center", legend.spacing.x = grid::unit(1.2, "cm"))
}

direction_table <- function(shap) {
  genes <- intersect(unique(unlist(MARKERS)), shap$phi_genes)
  do.call(rbind, lapply(seq_along(shap$cell_types), function(k) {
    data.frame(gene = genes, cell_type = shap$cell_types[k],
               direction_r = vapply(genes, function(g) {
                 j <- match(g, shap$phi_genes)
                 phi <- rowMeans(matrix(shap$phi_mean[, j, k, , drop = FALSE], nrow = dim(shap$phi_mean)[1]))
                 x <- shap$expression[, j]
                 if (stats::sd(x) == 0 || stats::sd(phi) == 0) return(NA_real_)
                 suppressWarnings(stats::cor(phi, x, method = "spearman"))
               }, numeric(1)))
  }))
}

marker_rank_table <- function(tab, ds, dir_tab) {
  genes <- intersect(unique(unlist(MARKERS)), unique(tab$gene))
  m <- tab[tab$gene %in% genes, c("gene", "cell_type", "importance_rank", "importance_percentile",
                                  "mean_abs_shap", "sd_between", "member_sd", "mean_shap",
                                  "mean_effect", "mean_effect_z", "uncertainty_effect", "marker_class")]
  m <- merge(m, dir_tab, by = c("gene", "cell_type"), all.x = TRUE)
  m$marker_of <- vapply(m$gene, marker_owner, character(1))
  m$n_genes <- as.integer(table(tab$cell_type)[m$cell_type])
  cbind(dataset = ds, m[order(m$marker_of, m$gene, match(m$cell_type, CELL_ORDER)), ])
}

marker_summary <- function(tab, ds, dir_tab, n_null = N_NULL) {
  set.seed(SEED)
  cts <- intersect(names(MARKERS), unique(tab$cell_type))
  res <- lapply(cts, function(ct) {
    d <- tab[tab$cell_type == ct, , drop = FALSE]
    own <- d$gene %in% MARKERS[[ct]]
    n1 <- sum(own)
    auc <- auc_rank(d$mean_abs_shap, own)
    null <- replicate(n_null, auc_rank(d$mean_abs_shap, seq_len(nrow(d)) %in% sample.int(nrow(d), n1)))
    p <- stats::wilcox.test(d$mean_abs_shap[own], d$mean_abs_shap[!own], alternative = "greater", exact = FALSE)$p.value
    ranks <- d$importance_rank[own]
    r <- dir_tab$direction_r[dir_tab$cell_type == ct & dir_tab$gene %in% MARKERS[[ct]]]
    r <- r[is.finite(r)]
    best_ct <- vapply(d$gene[own], function(g) {
      x <- tab[tab$gene == g & tab$cell_type %in% names(MARKERS), , drop = FALSE]
      owners <- names(MARKERS)[vapply(MARKERS, function(mk) g %in% mk, logical(1))]
      x$cell_type[which.max(x$importance_percentile)] %in% owners
    }, logical(1))
    data.frame(
      dataset = ds, cell_type = ct, n_markers_listed = length(MARKERS[[ct]]), n_markers_in_model = n1,
      n_genes = nrow(d), auc = auc,
      null_auc_lower = unname(stats::quantile(null, 0.025)), null_auc_upper = unname(stats::quantile(null, 0.975)),
      permutation_p = (1 + sum(null >= auc)) / (1 + n_null), wilcoxon_p = p,
      median_rank = stats::median(ranks), best_rank = min(ranks),
      markers_in_top20 = sum(ranks <= 20), markers_in_top50 = sum(ranks <= 50), markers_in_top100 = sum(ranks <= 100),
      expected_in_top100 = n1 * 100 / nrow(d),
      share_positive_mean_shap = mean(d$mean_effect[own] > 0),
      n_markers_direction = length(r),
      share_direction_concordant = if (length(r)) mean(r > 0) else NA_real_,
      median_direction_r = if (length(r)) stats::median(r) else NA_real_,
      share_specific = mean(best_ct),
      top_markers = paste(d$gene[own][order(ranks)][seq_len(min(3, n1))], collapse = ", ")
    )
  })
  out <- do.call(rbind, res)
  out$wilcoxon_p_bh <- stats::p.adjust(out$wilcoxon_p, "BH")
  out
}

recovery_curves <- function(tab) {
  cts <- intersect(names(MARKERS), unique(tab$cell_type))
  do.call(rbind, lapply(cts, function(ct) {
    d <- tab[tab$cell_type == ct, , drop = FALSE]
    own <- d$gene %in% MARKERS[[ct]]
    ranks <- sort(d$importance_rank[own])
    k <- unique(round(10^seq(0, log10(nrow(d)), length.out = 200)))
    data.frame(cell_type = ct, k = k, recovered = vapply(k, function(v) mean(ranks <= v), numeric(1)),
               expected = k / nrow(d))
  }))
}

marker_heatmap <- function(mr, value = c("percentile", "effect")) {
  value <- match.arg(value)
  d <- mr
  d$cell_label <- cell_label(d$cell_type)
  owner_levels <- c(unname(CELL_LABELS[names(MARKERS)]), "T cells (CD4 + CD8)")
  d$marker_of <- factor(d$marker_of, levels = intersect(owner_levels, unique(d$marker_of)))
  d$dataset <- factor(d$dataset, levels = DATASETS)
  ord <- d[d$marker_class == CLASS_LEVELS[1], ]
  ord <- stats::aggregate(importance_percentile ~ gene + marker_of, data = ord, FUN = mean)
  ord <- ord[order(ord$marker_of, -ord$importance_percentile), ]
  d$gene <- factor(d$gene, levels = rev(unique(ord$gene)))
  d$own <- d$marker_class == CLASS_LEVELS[1]
  p <- ggplot(d, aes(x = cell_label, y = gene)) +
    facet_grid(marker_of ~ dataset, scales = "free_y", space = "free_y", switch = "y")
  if (value == "percentile") {
    p <- p + geom_tile(aes(fill = importance_percentile), colour = "white", linewidth = 0.3) +
      quasar_scale_sequential("fill", name = "Importance percentile\nwithin cell type") +
      guides(fill = guide_colourbar(barheight = grid::unit(5, "cm")))
  } else {
    p <- p + geom_tile(aes(fill = direction_r), colour = "white", linewidth = 0.3) +
      scale_fill_gradient2(low = quasar_palette[["negative"]], mid = quasar_palette[["neutral"]],
                           high = quasar_palette[["positive"]], midpoint = 0, limits = c(-1, 1),
                           na.value = "grey85", name = "Spearman r between\nexpression and SHAP\n(effect on proportion)") +
      guides(fill = guide_colourbar(barheight = grid::unit(5, "cm")))
  }
  p + geom_tile(data = d[d$own, ], fill = NA, colour = quasar_palette[["ink"]], linewidth = 0.55) +
    scale_x_discrete(expand = expansion(0)) +
    scale_y_discrete(expand = expansion(0), position = "right") +
    labs(x = NULL, y = NULL) +
    quasar_plot_theme(base_size = 9) +
    theme(panel.grid = element_blank(), axis.text.x = element_text(angle = 45, hjust = 1),
          strip.placement = "outside", strip.text.y.left = element_text(angle = 0, hjust = 1),
          panel.spacing.y = grid::unit(1.5, "pt"), panel.spacing.x = grid::unit(6, "pt"))
}

recovery_panel <- function(rc) {
  rc$cell_label <- cell_label(rc$cell_type)
  rc$dataset <- factor(rc$dataset, levels = DATASETS)
  cols <- setNames(c("#0072B2", "#009E73", "#E69F00", "#CC79A7", "#D55E00"), unname(CELL_LABELS[names(MARKERS)]))
  ggplot(rc, aes(x = k)) +
    geom_line(aes(y = expected, linetype = "Random ranking"), colour = "grey55", linewidth = 0.4,
              data = rc[rc$cell_type == rc$cell_type[1], ]) +
    geom_step(aes(y = recovered, colour = cell_label), linewidth = 0.6) +
    facet_wrap(~dataset, nrow = 1) +
    scale_colour_manual(values = cols) +
    scale_linetype_manual(values = c("Random ranking" = "dashed")) +
    scale_x_log10(breaks = c(1, 10, 100, 1000, 10000), labels = scales::label_comma()) +
    scale_y_continuous(limits = c(0, 1), labels = scales::label_percent()) +
    guides(colour = guide_legend(nrow = 1, order = 1), linetype = guide_legend(order = 2)) +
    labs(x = "Top-k genes by importance (log scale)", y = "Markers recovered", colour = NULL, linetype = NULL) +
    quasar_plot_theme(base_size = 9) +
    theme(legend.position = "bottom")
}

shaps <- list()
all_summary <- list()
all_top <- list()
all_markers <- list()
all_recovery <- list()

for (ds in DATASETS) {
  shap <- read_shap(ds)
  tab <- ranking_table(shap)
  missing <- lapply(MARKERS, setdiff, shap$genes)
  missing <- missing[lengths(missing) > 0]
  if (length(missing)) message(ds, ": markers absent from the model genes: ",
                               paste(names(missing), vapply(missing, paste, character(1), collapse = ","), sep = "=", collapse = "; "))

  top <- do.call(rbind, lapply(split(tab, tab$cell_type), function(x) head(x[order(x$importance_rank), ], 50)))
  top <- cbind(dataset = ds, top[order(match(top$cell_type, CELL_ORDER), top$importance_rank),
                                c("cell_type", "importance_rank", "gene", "marker_class", "mean_abs_shap", "sd_between",
                                  "member_sd", "agreement", "mean_shap", "mean_effect", "mean_effect_member_sd",
                                  "uncertainty_effect", "uncertainty_effect_member_sd")])
  dir_tab <- direction_table(shap)
  all_top[[ds]] <- top
  all_markers[[ds]] <- marker_rank_table(tab, ds, dir_tab)
  all_summary[[ds]] <- marker_summary(tab, ds, dir_tab)
  all_recovery[[ds]] <- cbind(dataset = ds, recovery_curves(tab))
  shaps[[ds]] <- shap
  rm(shap, tab)
  invisible(gc())
}

bind <- function(x) { x <- do.call(rbind, x); rownames(x) <- NULL; x }
top_all <- bind(all_top)
markers_all <- bind(all_markers)
summary_all <- bind(all_summary)
recovery_all <- bind(all_recovery)

save_table(top_all, "xai_top50_genes")
save_table(markers_all, "xai_marker_ranks")
save_table(summary_all, "xai_marker_summary_all")

for (ds in names(shaps)) save_figure(dataset_figure(shaps[[ds]], TOP_GRID), paste0(ds, "_xai_beeswarm_top", TOP_GRID), width = 16, height = 12.5)

bench <- (marker_heatmap(markers_all, "percentile") |
            (marker_heatmap(markers_all, "effect") +
               theme(strip.text.y.left = element_blank(), strip.background.y = element_blank()))) /
  recovery_panel(recovery_all) +
  plot_layout(heights = c(2.6, 1)) +
  plot_annotation(tag_levels = "A") &
  theme(plot.tag = element_text(face = "bold", size = 12))
save_figure(bench, "xai_marker_benchmark", width = 17, height = 14)

compact <- data.frame(
  Dataset = summary_all$dataset,
  `Cell type` = unname(CELL_LABELS[summary_all$cell_type]),
  Markers = summary_all$n_markers_in_model,
  AUC = summary_all$auc,
  `Null 95%` = sprintf("%.2f-%.2f", summary_all$null_auc_lower, summary_all$null_auc_upper),
  `p (perm.)` = ifelse(summary_all$permutation_p <= 1 / (N_NULL + 1), sprintf("<%.4f", 1 / N_NULL), sprintf("%.4f", summary_all$permutation_p)),
  `Median rank` = summary_all$median_rank,
  `Best rank` = summary_all$best_rank,
  `In top 100` = summary_all$markers_in_top100,
  `Direction concordant` = sprintf("%s (%d)", scales::percent(summary_all$share_direction_concordant, accuracy = 1), summary_all$n_markers_direction),
  `Cell-type specific` = scales::percent(summary_all$share_specific, accuracy = 1),
  `Top markers` = summary_all$top_markers,
  check.names = FALSE
)
save_table(compact, "xai_marker_summary_compact", image = TRUE, width = 13)

print(compact, row.names = FALSE)
