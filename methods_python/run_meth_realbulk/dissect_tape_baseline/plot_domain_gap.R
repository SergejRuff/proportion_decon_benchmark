#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(ggplot2)
  library(dplyr)
  library(tools)
})

set.seed(1)

DATA_ROOT <- "/home/sergej/Schreibtisch/program/10_compare_deconvolution_methods/analysis/data_derived/real_bulk_pbmc_8k"
PB_PATH <- file.path(DATA_ROOT, "pseudo_bulk_train", "pbmc_healthy_pb.RDS")
GT_DIR <- file.path(DATA_ROOT, "bulk", "rds_files")
OUT_DIR <- "/home/sergej/Schreibtisch/program/proportion_decon_benchmark/methods_python/run_meth_realbulk/dissect_tape_baseline/output"
HEATMAP_VALUES <- file.path(OUT_DIR, "realbulk_domain_adaptation_heatmap_values.csv")
OUT_NAME <- "realbulk_domain_gap"

N_HVG <- 2000L
N_PC <- 30L
N_PB_SAMPLE <- 1500L
FIG_DPI <- 300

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
MICROARRAY_DATASETS <- c("gse107990", "gse65133")

normalize_celltype_names <- function(nms) tolower(trimws(gsub("[._]", " ", nms)))

log_cpm <- function(m) {
  m[!is.finite(m) | m < 0] <- 0
  log1p(sweep(m, 2, colSums(m), "/") * 1e6)
}

rbf_mmd2 <- function(a, b, sigma2) {
  k <- function(x, y) exp(-pmax(outer(rowSums(x^2), rowSums(y^2), "+") - 2 * x %*% t(y), 0) / (2 * sigma2))
  kaa <- k(a, a)
  kbb <- k(b, b)
  kab <- k(a, b)
  n <- nrow(a)
  m <- nrow(b)
  (sum(kaa) - sum(diag(kaa))) / (n * (n - 1)) + (sum(kbb) - sum(diag(kbb))) / (m * (m - 1)) - 2 * mean(kab)
}

pb <- readRDS(PB_PATH)
pb_expr <- as.matrix(pb$bulk_expression_profiles)
pb_prop <- as.matrix(pb$ground_truth_proportions)
colnames(pb_prop) <- normalize_celltype_names(colnames(pb_prop))

gt_files <- list.files(GT_DIR, pattern = "\\.rds$", full.names = TRUE, ignore.case = TRUE)
names(gt_files) <- tolower(tools::file_path_sans_ext(basename(gt_files)))
gt_files <- gt_files[intersect(DATASET_ORDER, names(gt_files))]
real <- lapply(gt_files, function(f) {
  x <- readRDS(f)
  e <- as.matrix(x$bulk_expression_profiles)
  p <- as.matrix(x$ground_truth_proportions)
  colnames(p) <- normalize_celltype_names(colnames(p))
  if (!all(colnames(e) %in% rownames(p))) stop("Sample names of expression and truth differ in ", f)
  list(expr = e, prop = p[colnames(e), , drop = FALSE])
})

shared <- Reduce(intersect, c(list(rownames(pb_expr)), lapply(real, function(r) rownames(r$expr))))
cell_types <- colnames(pb_prop)
for (ds in names(real)) {
  if (!setequal(colnames(real[[ds]]$prop), cell_types)) stop(ds, ": cell types differ from the pseudobulks")
}
message(sprintf("[INFO] %d shared genes, %d pseudobulks, cell types: %s", length(shared), ncol(pb_expr),
                paste(cell_types, collapse = ", ")))

pb_cpm <- sweep(pb_expr[shared, ], 2, colSums(pb_expr[shared, ]), "/") * 1e6
signature <- t(solve(crossprod(pb_prop), crossprod(pb_prop, t(pb_cpm))))
signature[signature < 0] <- 0

pb_log <- log1p(pb_cpm)
hvg <- names(sort(apply(pb_log, 1, stats::var), decreasing = TRUE))[seq_len(min(N_HVG, length(shared)))]
mu <- rowMeans(pb_log[hvg, ])
sdv <- apply(pb_log[hvg, ], 1, stats::sd)
sdv[sdv < 1e-8] <- 1
to_z <- function(m) t((m[hvg, , drop = FALSE] - mu) / sdv)
pca <- stats::prcomp(to_z(pb_log), center = FALSE, scale. = FALSE, rank. = N_PC)
project <- function(m) to_z(m) %*% pca$rotation

pb_idx <- sample(ncol(pb_log), min(N_PB_SAMPLE, ncol(pb_log)))
pb_pc <- project(pb_log[, pb_idx])
sigma2 <- stats::median(as.numeric(stats::dist(pb_pc))^2) / 2
pb_ref_mean <- colMeans(pb_prop)

gap <- do.call(rbind, lapply(names(real), function(ds) {
  r <- real[[ds]]
  real_log <- log_cpm(r$expr[shared, , drop = FALSE])
  p <- r$prop[, cell_types, drop = FALSE]
  matched <- signature %*% t(p)
  matched <- log1p(sweep(matched, 2, colSums(matched), "/") * 1e6)
  real_pc <- project(real_log)
  matched_pc <- project(matched)
  data.frame(
    dataset = ds,
    n_samples = ncol(r$expr),
    total_gap = rbf_mmd2(pb_pc, real_pc, sigma2),
    composition_gap = rbf_mmd2(pb_pc, matched_pc, sigma2),
    technical_gap = rbf_mmd2(matched_pc, real_pc, sigma2),
    composition_shift_tv = 0.5 * sum(abs(colMeans(p) - pb_ref_mean)),
    stringsAsFactors = FALSE
  )
}))

if (file.exists(HEATMAP_VALUES)) {
  hv <- utils::read.csv(HEATMAP_VALUES, stringsAsFactors = FALSE)
  hv <- hv[hv$celltype == "mean" & hv$metric == "rmse" & grepl("^OmicsTweezer|^DISSECT|^TAPE", hv$method), ]
  hv$base <- ifelse(grepl("^DISSECT", hv$method), "DISSECT", ifelse(grepl("^Omics", hv$method), "OmicsTweezer", "TAPE (overall)"))
  hv$adapted <- !grepl("no adapt", hv$method)
  eff <- hv |>
    dplyr::group_by(dataset, base) |>
    dplyr::summarise(rmse_gain = value[!adapted] - value[adapted], .groups = "drop") |>
    tidyr::pivot_wider(names_from = base, values_from = rmse_gain, names_prefix = "rmse_gain_")
  gap <- dplyr::left_join(gap, eff, by = "dataset")
}

gap$label <- unname(DATASET_LABELS[gap$dataset])
gap$platform <- ifelse(gap$dataset %in% MICROARRAY_DATASETS, "Microarray", "RNA-seq")
utils::write.csv(gap, file.path(OUT_DIR, paste0(OUT_NAME, "_values.csv")), row.names = FALSE)
options(width = 200)
print(gap[, setdiff(names(gap), "label")], digits = 3, row.names = FALSE)

GATE_FILE <- file.path(OUT_DIR, "realbulk_quasar_gate_distance.csv")
if (!file.exists(GATE_FILE)) {
  message("[SKIP] figure: ", GATE_FILE, " not found; run measure_quasar_gate.R first")
  quit(save = "no", status = 0)
}

gate <- utils::read.csv(GATE_FILE, stringsAsFactors = FALSE)
gate_threshold <- unique(gate$threshold)[1]
gate_mean <- gate |>
  dplyr::group_by(dataset) |>
  dplyr::summarise(gate_mean = mean(gate_distance), gate_sd = if (dplyr::n() > 1) stats::sd(gate_distance) else 0,
                   n_seeds = dplyr::n(), share_open = mean(gate_open), .groups = "drop")
gap <- dplyr::left_join(gap, gate_mean, by = "dataset")
utils::write.csv(gap, file.path(OUT_DIR, paste0(OUT_NAME, "_values.csv")), row.names = FALSE)

level_order <- unname(DATASET_LABELS[DATASET_ORDER[DATASET_ORDER %in% gap$dataset]])
gate$label <- factor(unname(DATASET_LABELS[gate$dataset]), levels = rev(level_order))
gate_mean$label <- factor(unname(DATASET_LABELS[gate_mean$dataset]), levels = rev(level_order))
gate_mean$decision <- ifelse(gate_mean$gate_mean < gate_threshold, "Alignment on", "Alignment off")
gap$decision <- ifelse(gap$gate_mean < gate_threshold, "Alignment on", "Alignment off")
decision_cols <- c("Alignment on" = "#4393C3", "Alignment off" = "#D6604D")

base_size <- 11
theme_gap <- ggplot2::theme_bw(base_size = base_size) +
  ggplot2::theme(panel.grid.minor = ggplot2::element_blank(),
                 axis.text = ggplot2::element_text(colour = "black"),
                 legend.position = "bottom", legend.title = ggplot2::element_blank())

p_gate <- ggplot2::ggplot(gate_mean, ggplot2::aes(y = label)) +
  ggplot2::geom_vline(xintercept = gate_threshold, linetype = 2, colour = "grey30", linewidth = 0.5) +
  ggplot2::geom_col(ggplot2::aes(x = gate_mean, fill = decision), width = 0.62, alpha = 0.85) +
  ggplot2::geom_point(data = gate, ggplot2::aes(x = gate_distance), shape = 21, size = 1.9, fill = "white",
                      colour = "black", stroke = 0.5, position = ggplot2::position_jitter(height = 0.12, width = 0, seed = 1)) +
  ggplot2::annotate("text", x = gate_threshold, y = Inf, label = sprintf("gate threshold %.2f", gate_threshold),
                    vjust = -0.5, hjust = 0.5, size = base_size / 3.4) +
  ggplot2::scale_fill_manual(values = decision_cols) +
  ggplot2::scale_x_continuous(expand = ggplot2::expansion(mult = c(0, 0.05))) +
  ggplot2::coord_cartesian(clip = "off") +
  ggplot2::labs(x = "QUASAR gate distance (MMD, pseudobulk vs. real embeddings)", y = NULL) +
  theme_gap +
  ggplot2::theme(plot.margin = ggplot2::margin(16, 8, 4, 4))

p_effect <- ggplot2::ggplot(gap, ggplot2::aes(x = gate_mean, y = rmse_gain_OmicsTweezer)) +
  ggplot2::geom_hline(yintercept = 0, colour = "grey40", linewidth = 0.4) +
  ggplot2::geom_vline(xintercept = gate_threshold, linetype = 2, colour = "grey30", linewidth = 0.5) +
  ggplot2::geom_errorbar(ggplot2::aes(xmin = gate_mean - gate_sd, xmax = gate_mean + gate_sd), width = 0, orientation = "y", colour = "grey50") +
  ggplot2::geom_point(ggplot2::aes(fill = decision), shape = 21, size = 3.2, colour = "black", stroke = 0.5) +
  ggrepel::geom_text_repel(ggplot2::aes(label = label), size = base_size / 3.6, min.segment.length = 0.3,
                           box.padding = 0.45, point.padding = 0.3, seed = 1, segment.colour = "grey60") +
  ggplot2::scale_fill_manual(values = decision_cols, guide = "none") +
  ggplot2::scale_x_continuous(expand = ggplot2::expansion(mult = 0.15)) +
  ggplot2::scale_y_continuous(expand = ggplot2::expansion(mult = 0.15)) +
  ggplot2::labs(x = "QUASAR gate distance", y = "OmicsTweezer RMSE gain from alignment") +
  theme_gap

figure <- patchwork::wrap_plots(A = p_gate, B = p_effect, design = "AB", widths = c(1, 1)) +
  patchwork::plot_layout(guides = "collect") +
  patchwork::plot_annotation(tag_levels = "A") &
  ggplot2::theme(legend.position = "bottom", plot.tag = ggplot2::element_text(face = "bold", size = base_size + 2))

save_figure <- function(plot, path_no_ext, width, height) {
  pdf_device <- if (isTRUE(capabilities("cairo"))) grDevices::cairo_pdf else grDevices::pdf
  ggplot2::ggsave(paste0(path_no_ext, ".pdf"), plot, width = width, height = height, device = pdf_device, bg = "white")
  ggplot2::ggsave(paste0(path_no_ext, ".png"), plot, width = width, height = height, dpi = FIG_DPI, bg = "white")
  ggplot2::ggsave(paste0(path_no_ext, ".tiff"), plot, width = width, height = height, dpi = FIG_DPI, compression = "lzw", bg = "white")
  message("[DONE] ", path_no_ext, ".{pdf,png,tiff}")
}
save_figure(figure, file.path(OUT_DIR, OUT_NAME), 10, 4.6)

print(as.data.frame(gate_mean[, c("dataset", "gate_mean", "gate_sd", "n_seeds", "share_open")]), digits = 3, row.names = FALSE)
rho <- suppressWarnings(stats::cor.test(gap$gate_mean, gap$rmse_gain_OmicsTweezer, method = "spearman"))
message(sprintf("[INFO] Spearman gate distance vs OmicsTweezer RMSE gain: rho = %.2f, p = %.3f", rho$estimate, rho$p.value))
