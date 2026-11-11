#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(ggplot2)
  library(dplyr)
  library(patchwork)
})

RESULT_DIR <- Sys.getenv("HP_RESULT_DIR", "/home/sergej/Schreibtisch/results")
OUT_DIR <- "/home/sergej/Schreibtisch/program/proportion_decon_benchmark/hyperparameter_search/output/top_configs"
OUT_NAME <- "quasar_hpo_top10"
TOP_N <- 10L
DEFAULT <- list(consistency_weight = "0/15/10", alignment_weight = 15, lr = 0.001, batch_size = 64, dropout = "0/0/0/0")
BASE_PT <- 9
FIG_DPI <- 300
POINT_COL <- "#332288"
DEFAULT_COL <- "#999933"

files <- list.files(RESULT_DIR, pattern = "^config_[0-9]+\\.tsv$", full.names = TRUE)
if (!length(files)) stop("No config_*.tsv files in ", RESULT_DIR)
res <- dplyr::bind_rows(lapply(files, function(f) utils::read.delim(f, stringsAsFactors = FALSE,
                                                                     colClasses = c(consistency_weight = "character",
                                                                                    dropout = "character"))))
res <- res[order(res$rmse, -res$pearson, res$jsd), ]
res$rank <- seq_len(nrow(res))

is_default <- res$consistency_weight == DEFAULT$consistency_weight & res$alignment_weight == DEFAULT$alignment_weight &
  abs(res$lr - DEFAULT$lr) < 1e-12 & res$batch_size == DEFAULT$batch_size & res$dropout == DEFAULT$dropout
res$is_default <- is_default

show <- res[res$rank <= TOP_N | res$is_default, ]
show$label <- ifelse(show$is_default & show$rank > TOP_N, sprintf("#%d (default)", show$rank),
                     ifelse(show$is_default, sprintf("#%d (default)", show$rank), sprintf("#%d", show$rank)))
show$y <- factor(show$label, levels = rev(show$label[order(show$rank)]))
show$group <- ifelse(show$is_default, "QUASAR default", "Top configuration")

theme_fig <- ggplot2::theme_bw(base_size = BASE_PT) +
  ggplot2::theme(
    panel.grid.minor = ggplot2::element_blank(),
    panel.grid.major.y = ggplot2::element_blank(),
    panel.grid.major.x = ggplot2::element_line(colour = "grey92", linewidth = 0.3),
    axis.text = ggplot2::element_text(colour = "black"),
    axis.title.y = ggplot2::element_blank(),
    plot.title = ggplot2::element_text(face = "bold", size = BASE_PT, hjust = 0.5),
    legend.position = "bottom",
    legend.title = ggplot2::element_blank()
  )

hp_cols <- c(consistency_weight = "Consistency\nweight", alignment_weight = "Alignment\nweight", lr = "Learning\nrate",
             batch_size = "Batch\nsize", dropout = "Dropout")
hp_long <- dplyr::bind_rows(lapply(names(hp_cols), function(h) {
  v <- show[[h]]
  txt <- if (h == "lr") format(v, scientific = TRUE, digits = 2) else as.character(v)
  data.frame(y = show$y, col = unname(hp_cols[h]), value = txt, is_default = show$is_default,
             same_as_default = txt == (if (h == "lr") format(DEFAULT$lr, scientific = TRUE, digits = 2) else as.character(DEFAULT[[h]])))
}))
hp_long$col <- factor(hp_long$col, levels = unname(hp_cols))

p_hp <- ggplot2::ggplot(hp_long, ggplot2::aes(x = col, y = y)) +
  ggplot2::geom_tile(ggplot2::aes(fill = same_as_default), colour = "white", linewidth = 0.6) +
  ggplot2::geom_text(ggplot2::aes(label = value, fontface = ifelse(is_default, "bold", "plain")), size = (BASE_PT - 1) / ggplot2::.pt) +
  ggplot2::scale_fill_manual(values = c(`TRUE` = "grey88", `FALSE` = "#DDE3F3"),
                             labels = c(`TRUE` = "Same as default", `FALSE` = "Differs from default"), name = NULL) +
  ggplot2::scale_x_discrete(position = "top", expand = c(0, 0)) +
  ggplot2::scale_y_discrete(expand = c(0, 0)) +
  ggplot2::labs(x = NULL) +
  theme_fig +
  ggplot2::theme(panel.grid = ggplot2::element_blank(), panel.border = ggplot2::element_blank(),
                 axis.ticks = ggplot2::element_blank(), axis.text.x.top = ggplot2::element_text(face = "bold"),
                 axis.text.y = ggplot2::element_text(face = "bold"))

metric_panel <- function(metric, title, digits, better) {
  rng <- range(show[[metric]])
  pad <- diff(rng) * 0.35 + 1e-6
  ggplot2::ggplot(show, ggplot2::aes(x = .data[[metric]], y = y, colour = group)) +
    ggplot2::geom_segment(ggplot2::aes(x = rng[1] - pad, xend = .data[[metric]], yend = y), colour = "grey85", linewidth = 0.4) +
    ggplot2::geom_point(size = 2.4) +
    ggplot2::geom_text(ggplot2::aes(label = formatC(.data[[metric]], format = "f", digits = digits)), colour = "black",
                       hjust = -0.35, size = (BASE_PT - 1.5) / ggplot2::.pt) +
    ggplot2::scale_colour_manual(values = c("Top configuration" = POINT_COL, "QUASAR default" = DEFAULT_COL)) +
    ggplot2::scale_x_continuous(limits = c(rng[1] - pad, rng[2] + 1.8 * pad), breaks = scales::breaks_pretty(3)) +
    ggplot2::labs(x = better, title = title) +
    theme_fig +
    ggplot2::theme(axis.text.y = ggplot2::element_blank(), axis.ticks.y = ggplot2::element_blank())
}

p_rmse <- metric_panel("rmse", "RMSE", 4, "lower is better")
p_r <- metric_panel("pearson", "Pearson r", 3, "higher is better")
p_jsd <- metric_panel("jsd", "JSD", 3, "lower is better")

fig <- (p_hp | p_rmse | p_r | p_jsd) +
  patchwork::plot_layout(widths = c(2.6, 1, 1, 1), guides = "collect") &
  ggplot2::theme(legend.position = "bottom")

height <- 1.4 + 0.27 * nrow(show)
dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)
pdf_device <- if (isTRUE(capabilities("cairo"))) grDevices::cairo_pdf else grDevices::pdf
ggplot2::ggsave(file.path(OUT_DIR, paste0(OUT_NAME, ".pdf")), fig, width = 10, height = height, device = pdf_device, bg = "white")
ggplot2::ggsave(file.path(OUT_DIR, paste0(OUT_NAME, ".png")), fig, width = 10, height = height, dpi = FIG_DPI, bg = "white")
ggplot2::ggsave(file.path(OUT_DIR, paste0(OUT_NAME, ".tiff")), fig, width = 10, height = height, dpi = FIG_DPI,
                compression = "lzw", bg = "white")

utils::write.csv(res, file.path(OUT_DIR, "quasar_hpo_all_ranked.csv"), row.names = FALSE)
options(width = 200)
print(show[order(show$rank), c("rank", "config_id", "consistency_weight", "alignment_weight", "lr", "batch_size",
                               "dropout", "rmse", "pearson", "jsd")], row.names = FALSE, digits = 4)
message("[DONE] ", file.path(OUT_DIR, OUT_NAME), ".{pdf,png,tiff}  (", nrow(res), " configurations)")
