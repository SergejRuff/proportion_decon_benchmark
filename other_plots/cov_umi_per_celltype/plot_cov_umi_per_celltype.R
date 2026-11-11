#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(Seurat)
  library(ggplot2)
  library(patchwork)
})

OUT_DIR <- "/home/sergej/Schreibtisch/program/proportion_decon_benchmark/other_plots/cov_umi_per_celltype"
TRAIN_PATH <- "/home/sergej/Schreibtisch/cov_data/train_cov_imm.RDS"
TEST_PATH <- "/home/sergej/Schreibtisch/cov_data/test_cov_imm.RDS"
OUT_NAME <- "cov_umi_per_celltype"
COLOURS <- c("Training" = "#4477AA", "Test" = "#EE7733")
BASE_PT <- 10

source(file.path(OUT_DIR, "cov_umi_functions.R"))

cells <- rbind(cell_depth_table(TRAIN_PATH, "Training"), cell_depth_table(TEST_PATH, "Test"))
summary <- depth_summary(cells)

p_umi <- plot_depth_panel(cells, summary, "umis", "UMIs per cell", "Training", COLOURS, base_size = BASE_PT)
p_genes <- plot_depth_panel(cells, summary, "genes", "Detected genes per cell", "Training", COLOURS, base_size = BASE_PT)

fig <- (p_umi / p_genes) +
  patchwork::plot_layout(guides = "collect") +
  patchwork::plot_annotation(tag_levels = "A") &
  ggplot2::theme(legend.position = "bottom", plot.tag = ggplot2::element_text(face = "bold", size = BASE_PT + 2))

save_figure(fig, OUT_DIR, OUT_NAME, width = 9, height = 8)

utils::write.csv(summary, file.path(OUT_DIR, paste0(OUT_NAME, "_summary.csv")), row.names = FALSE)
print(summary, row.names = FALSE, digits = 3)
message("[DONE] ", file.path(OUT_DIR, OUT_NAME), ".{pdf,png,tiff}")
