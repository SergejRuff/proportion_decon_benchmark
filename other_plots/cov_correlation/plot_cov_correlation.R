#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(Seurat)
  library(Matrix)
  library(ggplot2)
  library(patchwork)
})

OUT_DIR <- "/home/sergej/Schreibtisch/program/proportion_decon_benchmark/other_plots/cov_correlation"
DATA_PATH <- "/home/sergej/Schreibtisch/cov_data/train_cov_imm.RDS"
OUT_NAME <- "cov_celltype_correlation"
N_GENES <- 2000L

source(file.path(OUT_DIR, "cov_correlation_functions.R"))

obj <- readRDS(DATA_PATH)
prof <- celltype_mean_expression(obj, celltype_col = "cell_type", n_genes = N_GENES)
rm(obj)
invisible(gc(verbose = FALSE))

cor_mat <- celltype_correlation(prof$means)
fig <- plot_celltype_correlation(cor_mat, n_cells = prof$n_cells, n_genes = length(prof$genes))
save_figure(fig, OUT_DIR, OUT_NAME, width = 7.2, height = 6.6)

labelled <- cor_mat
dimnames(labelled) <- list(celltype_label(rownames(cor_mat)), celltype_label(colnames(cor_mat)))
utils::write.csv(round(labelled, 4), file.path(OUT_DIR, paste0(OUT_NAME, "_values.csv")))
utils::write.csv(data.frame(gene = prof$genes), file.path(OUT_DIR, paste0(OUT_NAME, "_genes.csv")), row.names = FALSE)
print(round(labelled, 2))
message("[DONE] ", file.path(OUT_DIR, OUT_NAME), ".{pdf,png,tiff}")
