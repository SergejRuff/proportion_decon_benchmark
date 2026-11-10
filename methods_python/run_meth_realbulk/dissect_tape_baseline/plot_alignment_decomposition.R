#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(ggplot2)
  library(dplyr)
  library(patchwork)
})

OUT_DIR <- "/home/sergej/Schreibtisch/program/proportion_decon_benchmark/methods_python/run_meth_realbulk/dissect_tape_baseline/output"
DIFF_FILE <- file.path(OUT_DIR, "realbulk_domain_adaptation_difference_from_truth_per_sample_differences.csv")
PB_PATH <- "/home/sergej/Schreibtisch/program/10_compare_deconvolution_methods/analysis/data_derived/real_bulk_pbmc_8k/pseudo_bulk_train/pbmc_healthy_pb.RDS"
OUT_NAME <- "realbulk_omicstweezer_alignment_decomposition"
FIG_DPI <- 300
BASE_SIZE <- 10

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
CELLTYPE_LABELS <- c(bcells = "B cells", cd4tcells = "CD4 T", cd8tcells = "CD8 T", monocytes = "Monocytes",
                     nk = "NK", unknown = "Unknown")
ARM_LABELS <- c(ot0 = "No alignment", ot1 = "Alignment")
ARM_COLS <- c("No alignment" = "#8C8C8C", "Alignment" = "#CCBB44", "Truth" = "black")
PART_COLS <- c("Noise (spread of the error)" = "#4393C3", "Level (cohort-mean bias)" = "#D6604D")

if (!file.exists(DIFF_FILE)) stop(DIFF_FILE, " not found; run plot_domain_adaptation_difference.R first")
d <- utils::read.csv(DIFF_FILE, stringsAsFactors = FALSE)
d <- d[grepl("^OmicsTweezer", d$method) & d$dataset %in% DATASET_ORDER, ]
d$arm <- ifelse(grepl("no adaptation", d$method), "ot0", "ot1")

pb <- readRDS(PB_PATH)
pb_prop <- as.matrix(pb$ground_truth_proportions)
names_pb <- tolower(trimws(gsub("[._]", " ", colnames(pb_prop))))
pb_mean <- setNames(colMeans(pb_prop), names_pb)

per_ct <- d |>
  dplyr::group_by(dataset, celltype, arm) |>
  dplyr::summarise(
    bias2 = mean(difference)^2,
    noise = mean((difference - mean(difference))^2),
    mean_pred = mean(estimate),
    truth_mean = mean(truth),
    sd_ratio = stats::sd(estimate) / stats::sd(truth),
    .groups = "drop"
  )

decomp <- per_ct |>
  dplyr::group_by(dataset, arm) |>
  dplyr::summarise(bias2 = mean(bias2), noise = mean(noise), sd_ratio = stats::median(sd_ratio), .groups = "drop") |>
  tidyr::pivot_wider(names_from = arm, values_from = c(bias2, noise, sd_ratio)) |>
  dplyr::mutate(level_gain = bias2_ot0 - bias2_ot1, noise_gain = noise_ot0 - noise_ot1, total_gain = level_gain + noise_gain)

decomp$label <- factor(unname(DATASET_LABELS[decomp$dataset]), levels = rev(unname(DATASET_LABELS)))

parts <- rbind(
  data.frame(label = decomp$label, part = "Noise (spread of the error)", gain = decomp$noise_gain),
  data.frame(label = decomp$label, part = "Level (cohort-mean bias)", gain = decomp$level_gain)
)
parts$part <- factor(parts$part, levels = names(PART_COLS))

theme_fig <- ggplot2::theme_bw(base_size = BASE_SIZE) +
  ggplot2::theme(
    panel.grid.minor = ggplot2::element_blank(),
    panel.grid.major.y = ggplot2::element_blank(),
    axis.text = ggplot2::element_text(colour = "black"),
    legend.position = "bottom",
    legend.title = ggplot2::element_blank(),
    legend.key.size = grid::unit(0.8, "lines"),
    strip.background = ggplot2::element_rect(fill = "grey92", colour = NA)
  )

p_gain <- ggplot2::ggplot(parts, ggplot2::aes(y = label, x = gain * 1000, fill = part)) +
  ggplot2::geom_vline(xintercept = 0, colour = "grey30", linewidth = 0.4) +
  ggplot2::geom_col(position = ggplot2::position_dodge(width = 0.75), width = 0.7) +
  ggplot2::geom_point(data = decomp, ggplot2::aes(y = label, x = total_gain * 1000), inherit.aes = FALSE,
                      shape = 23, size = 2.4, fill = "white", colour = "black", stroke = 0.6) +
  ggplot2::scale_fill_manual(values = PART_COLS) +
  ggplot2::labs(x = expression("MSE reduction by alignment (" %*% 10^-3 * ")"), y = NULL) +
  theme_fig

spread <- rbind(
  data.frame(label = decomp$label, arm = "No alignment", ratio = decomp$sd_ratio_ot0),
  data.frame(label = decomp$label, arm = "Alignment", ratio = decomp$sd_ratio_ot1)
)
spread$arm <- factor(spread$arm, levels = c("No alignment", "Alignment"))

p_spread <- ggplot2::ggplot(spread, ggplot2::aes(y = label, x = ratio)) +
  ggplot2::geom_vline(xintercept = 1, linetype = 2, colour = "grey30", linewidth = 0.4) +
  ggplot2::geom_line(ggplot2::aes(group = label), colour = "grey60", linewidth = 0.6) +
  ggplot2::geom_point(ggplot2::aes(fill = arm), shape = 21, size = 2.6, colour = "black", stroke = 0.5) +
  ggplot2::scale_fill_manual(values = ARM_COLS[c("No alignment", "Alignment")]) +
  ggplot2::scale_x_log10(breaks = c(0.5, 1, 2, 4)) +
  ggplot2::labs(x = "Prediction spread / true spread", y = NULL) +
  theme_fig +
  ggplot2::theme(axis.text.y = ggplot2::element_blank(), axis.ticks.y = ggplot2::element_blank())

levels_df <- rbind(
  per_ct |> dplyr::transmute(dataset, celltype, series = unname(ARM_LABELS[arm]), value = mean_pred),
  per_ct |> dplyr::filter(arm == "ot0") |> dplyr::transmute(dataset, celltype, series = "Truth", value = truth_mean)
)
levels_df$series <- factor(levels_df$series, levels = c("Truth", "No alignment", "Alignment"))
levels_df$dataset_lab <- factor(unname(DATASET_LABELS[levels_df$dataset]), levels = unname(DATASET_LABELS))
ct_levels <- intersect(names(CELLTYPE_LABELS), unique(levels_df$celltype))
levels_df$ct <- factor(unname(CELLTYPE_LABELS[levels_df$celltype]), levels = unname(CELLTYPE_LABELS[ct_levels]))
prior <- unname(mean(pb_mean[ct_levels]))

arrows_df <- per_ct |>
  dplyr::select(dataset, celltype, arm, mean_pred) |>
  tidyr::pivot_wider(names_from = arm, values_from = mean_pred)
arrows_df$dataset_lab <- factor(unname(DATASET_LABELS[arrows_df$dataset]), levels = unname(DATASET_LABELS))
arrows_df$ct <- factor(unname(CELLTYPE_LABELS[arrows_df$celltype]), levels = unname(CELLTYPE_LABELS[ct_levels]))

p_levels <- ggplot2::ggplot(levels_df, ggplot2::aes(x = ct, y = value)) +
  ggplot2::geom_hline(yintercept = prior, linetype = 2, colour = "grey30", linewidth = 0.4) +
  ggplot2::geom_segment(data = arrows_df, ggplot2::aes(x = ct, xend = ct, y = ot0, yend = ot1), inherit.aes = FALSE,
                        colour = "grey55", linewidth = 0.45,
                        arrow = grid::arrow(length = grid::unit(0.12, "cm"), type = "closed")) +
  ggplot2::geom_point(ggplot2::aes(shape = series, fill = series), size = 1.9, stroke = 0.5, colour = "black") +
  ggplot2::scale_shape_manual(values = c("Truth" = 4, "No alignment" = 21, "Alignment" = 21)) +
  ggplot2::scale_fill_manual(values = ARM_COLS) +
  ggplot2::facet_wrap(~dataset_lab, nrow = 2) +
  ggplot2::labs(x = NULL, y = "Mean proportion across samples") +
  theme_fig +
  ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 45, hjust = 1, size = BASE_SIZE - 1.5),
                 panel.grid.major.x = ggplot2::element_blank(),
                 strip.text = ggplot2::element_text(size = BASE_SIZE - 1))

figure <- (p_gain | p_spread) / p_levels +
  patchwork::plot_layout(heights = c(1, 1.15)) +
  patchwork::plot_annotation(tag_levels = "A") &
  ggplot2::theme(plot.tag = ggplot2::element_text(face = "bold", size = BASE_SIZE + 2))

width <- 7.5
height <- 7.8
pdf_device <- if (isTRUE(capabilities("cairo"))) grDevices::cairo_pdf else grDevices::pdf
ggplot2::ggsave(file.path(OUT_DIR, paste0(OUT_NAME, ".pdf")), figure, width = width, height = height, device = pdf_device, bg = "white")
ggplot2::ggsave(file.path(OUT_DIR, paste0(OUT_NAME, ".png")), figure, width = width, height = height, dpi = FIG_DPI, bg = "white")
ggplot2::ggsave(file.path(OUT_DIR, paste0(OUT_NAME, ".tiff")), figure, width = width, height = height, dpi = FIG_DPI,
                compression = "lzw", bg = "white")

export <- decomp |>
  dplyr::arrange(factor(dataset, levels = DATASET_ORDER)) |>
  dplyr::select(dataset, total_gain, noise_gain, level_gain, bias2_ot0, bias2_ot1, noise_ot0, noise_ot1, sd_ratio_ot0, sd_ratio_ot1)
utils::write.csv(export, file.path(OUT_DIR, paste0(OUT_NAME, "_values.csv")), row.names = FALSE)
utils::write.csv(as.data.frame(per_ct), file.path(OUT_DIR, paste0(OUT_NAME, "_per_celltype.csv")), row.names = FALSE)
options(width = 200)
print(as.data.frame(export), digits = 3, row.names = FALSE)
message("[DONE] ", file.path(OUT_DIR, OUT_NAME), ".{pdf,png,tiff}")
