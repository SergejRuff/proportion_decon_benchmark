rm(list = ls())

suppressPackageStartupMessages({
  library(data.table)
})

if (.Platform$OS.type == "unix") {
  os_prefix <- "/home/ag_bioinf/"
} else {
  os_prefix <- "G:/tiergenomik/AG_bioinf/"
}

quasar <- list.files(
  paste0(os_prefix, "research/Ruff_Sergej/13_QUASAR/analysis/code/quasar/quasar_workflow/R"),
  full.names = TRUE)
invisible(lapply(quasar, source))

set.seed(1)

SWEEP_DIR <- paste0(
  os_prefix,
  "research/Ruff_Sergej/10_compare_deconvolution_methods/analysis/code/",
  "methods_python/run_meth_realbulk/omics_ot_influence/output"
)

GT_DIR <- paste0(
  os_prefix,
  "research/Ruff_Sergej/10_compare_deconvolution_methods/analysis/",
  "data_derived/real_bulk_pbmc_8k/bulk/rds_files"
)

FIG_DIR <- file.path(SWEEP_DIR, "figure")
TAB_DIR <- file.path(SWEEP_DIR, "metrics")

dir.create(FIG_DIR, recursive = TRUE, showWarnings = FALSE)
dir.create(TAB_DIR, recursive = TRUE, showWarnings = FALSE)

OUT_NAME <- "omics_ot_sweep"

FIG_W <- 13
FIG_H <- 15
FIG_DPI <- 300

COL_GRID <- "#E4E4E4"
COL_EDGE <- "#404040"
COL_REF  <- "#000000"

CEX_AX  <- 0.95
CEX_LAB <- 1.10
CEX_TAG <- 1.30

timestamp <- function() format(Sys.time(), "%Y-%m-%d %H:%M:%S")
log_msg <- function(fmt, ...) message("[", timestamp(), "] ", sprintf(fmt, ...))

# ---------------------------------------------------------------------------
# Parse an OT tag back to its numeric weight.
# The exporter wrote weights with "." replaced by "p", so ot0p1 -> 0.1.
# ---------------------------------------------------------------------------

ot_value <- function(tag) {
  s <- sub("^ot", "", tag)
  s <- gsub("p", ".", s, fixed = TRUE)
  suppressWarnings(as.numeric(s))
}

read_props <- function(path) {
  dt <- data.table::fread(path, sep = "\t", header = TRUE, showProgress = FALSE)
  ids <- as.character(dt[[1]])
  dt[, 1 := NULL]
  m <- as.matrix(dt)
  storage.mode(m) <- "double"
  rownames(m) <- ids
  m
}

#' Match prediction columns to ground-truth columns, tolerating cosmetic
#' differences in spelling (case, spaces, punctuation). Returns the prediction
#' matrix with ground-truth column names where a unique match exists.
harmonise_celltypes <- function(pred, gt) {
  norm <- function(x) tolower(gsub("[^a-z0-9]+", "", tolower(x)))

  pc <- colnames(pred)
  gc_ <- colnames(gt)

  hit <- match(norm(pc), norm(gc_))
  ok <- !is.na(hit)

  if (any(ok)) colnames(pred)[ok] <- gc_[hit[ok]]

  pred
}

overall_metrics <- function(est, gt, epsilon = 1e-12) {
  ct <- intersect(colnames(est), colnames(gt))
  sm <- intersect(rownames(est), rownames(gt))

  E <- est[sm, ct, drop = FALSE]
  G <- gt[sm, ct, drop = FALSE]

  kl <- function(P, Q, eps = epsilon) {
    P <- P + eps; Q <- Q + eps
    sum(P * log(P / Q))
  }

  jsd <- function(P, Q, eps = epsilon) {
    P <- P / sum(P); Q <- Q / sum(Q)
    M <- 0.5 * (P + Q)
    sqrt(0.5 * kl(P, M, eps) + 0.5 * kl(Q, M, eps))
  }

  per_sample_jsd <- vapply(seq_len(nrow(E)),
                           function(i) jsd(G[i, ], E[i, ]), numeric(1))

  list(
    rmse = sqrt(mean((E - G)^2)),
    pearson = suppressWarnings(cor(as.vector(E), as.vector(G))),
    jsd = mean(per_sample_jsd, na.rm = TRUE),
    n_samples = length(sm),
    n_celltypes = length(ct)
  )
}

# ---------------------------------------------------------------------------
# Discover the sweep
# ---------------------------------------------------------------------------

ot_dirs <- list.files(SWEEP_DIR, pattern = "^ot", full.names = TRUE)
ot_dirs <- ot_dirs[file.info(ot_dirs)$isdir]

if (length(ot_dirs) == 0L) stop("No ot* directories found in: ", SWEEP_DIR)

ot_tags <- basename(ot_dirs)
ot_vals <- ot_value(ot_tags)

ord <- order(ot_vals)
ot_dirs <- ot_dirs[ord]
ot_tags <- ot_tags[ord]
ot_vals <- ot_vals[ord]

log_msg("Found %d OT weight(s)", length(ot_tags))
print(data.frame(tag = ot_tags, weight = ot_vals, row.names = NULL))

gt_files <- list.files(GT_DIR, pattern = "\\.rds$", full.names = TRUE)
datasets <- tools::file_path_sans_ext(basename(gt_files))
names(gt_files) <- datasets

log_msg("Ground-truth datasets: %s", paste(datasets, collapse = ", "))

# ---------------------------------------------------------------------------
# Metrics
# ---------------------------------------------------------------------------

per_ct_list <- list()
overall_list <- list()

for (ds in datasets) {

  log_msg("=== %s ===", ds)

  gt <- as.matrix(readRDS(gt_files[[ds]])$ground_truth_proportions)
  storage.mode(gt) <- "double"

  log_msg("  ground truth: %d samples x %d cell types", nrow(gt), ncol(gt))
  log_msg("  gt cell types: %s", paste(colnames(gt), collapse = ", "))

  for (j in seq_along(ot_dirs)) {

    tag <- ot_tags[j]
    w <- ot_vals[j]

    f <- list.files(ot_dirs[j],
                    pattern = paste0("^", ds, "_.*\\.tsv$"),
                    full.names = TRUE)

    if (length(f) == 0L) {
      log_msg("  %s: no prediction file, skipping", tag)
      next
    }

    est <- read_props(f[1])
    est <- harmonise_celltypes(est, gt)

    res <- tryCatch(
      quasar_prop_metrics(
        estimated_proportions = est,
        ground_truth_proportions = gt
      ),
      error = function(e) {
        log_msg("  %s: quasar_prop_metrics failed -- %s", tag, conditionMessage(e))
        NULL
      }
    )

    if (is.null(res)) next

    ov <- overall_metrics(est, gt)

    cts <- names(res$cell_type_rmse)

    per_ct_list[[length(per_ct_list) + 1L]] <- data.table::data.table(
      dataset = ds,
      ot_tag = tag,
      ot_weight = w,
      celltype = cts,
      rmse = as.numeric(res$cell_type_rmse[cts]),
      pearson = as.numeric(res$pearson_celltype_cor[cts]),
      spearman = as.numeric(res$spearman_celltype_cor[cts]),
      nmae = as.numeric(res$cell_type_nmae[cts]),
      jsd = as.numeric(res$per_celltype_jsd[cts])
    )

    overall_list[[length(overall_list) + 1L]] <- data.table::data.table(
      dataset = ds,
      ot_tag = tag,
      ot_weight = w,
      n_samples = ov$n_samples,
      n_celltypes = ov$n_celltypes,
      rmse = ov$rmse,
      pearson = ov$pearson,
      jsd = ov$jsd,
      mean_per_celltype_rmse = mean(res$cell_type_rmse, na.rm = TRUE),
      mean_per_celltype_pearson = mean(res$pearson_celltype_cor, na.rm = TRUE),
      mean_per_celltype_jsd = mean(res$per_celltype_jsd, na.rm = TRUE)
    )

    rm(est, res)
  }

  rm(gt)
  gc(verbose = FALSE)
}

per_ct <- as.data.frame(data.table::rbindlist(per_ct_list), stringsAsFactors = FALSE)
overall <- as.data.frame(data.table::rbindlist(overall_list), stringsAsFactors = FALSE)

rm(per_ct_list, overall_list)

if (nrow(per_ct) == 0L) stop("No metrics could be computed.")

log_msg("Computed %d per-cell-type rows across %d dataset(s)",
        nrow(per_ct), length(unique(per_ct$dataset)))

data.table::fwrite(per_ct,
  file.path(TAB_DIR, paste0(OUT_NAME, "_per_celltype.csv")))
data.table::fwrite(overall,
  file.path(TAB_DIR, paste0(OUT_NAME, "_overall.csv")))

log_msg("Tables written to %s", TAB_DIR)

cat("\n", strrep("=", 78), "\nOVERALL METRICS BY OT WEIGHT\n",
    strrep("=", 78), "\n", sep = "")
print(overall[, c("dataset", "ot_weight", "rmse", "pearson", "jsd")],
      row.names = FALSE, digits = 4)

# ---------------------------------------------------------------------------
# Figure: rows = datasets, columns = pearson / rmse / jsd, one line per cell type
# ---------------------------------------------------------------------------

ds_plot <- sort(unique(per_ct$dataset))
ct_all <- sort(unique(per_ct$celltype))

pal <- if (requireNamespace("grDevices", quietly = TRUE) &&
           length(ct_all) <= 8L) {
  c("#0072B2", "#E69F00", "#009E73", "#CC79A7",
    "#56B4E9", "#D55E00", "#F0E442", "#999999")[seq_along(ct_all)]
} else {
  grDevices::hcl.colors(length(ct_all), palette = "Dark 3")
}
names(pal) <- ct_all

METRICS <- list(
  list(col = "pearson", lab = "Pearson correlation"),
  list(col = "rmse",    lab = "RMSE"),
  list(col = "jsd",     lab = "Jensen-Shannon distance")
)

x_at <- sort(unique(per_ct$ot_weight))

tag_panel <- function(txt) {
  mtext(txt, side = 3, adj = 0, line = 0.5, font = 2, cex = CEX_TAG)
}

draw_figure <- function() {

  par(mfrow = c(length(ds_plot), length(METRICS)),
      mar = c(4.2, 4.8, 2.6, 0.8),
      mgp = c(2.9, 0.8, 0),
      oma = c(0.5, 2.2, 0.5, 8.5))

  for (r in seq_along(ds_plot)) {
    ds <- ds_plot[r]

    for (m in seq_along(METRICS)) {
      met <- METRICS[[m]]

      d <- per_ct[per_ct$dataset == ds, ]
      v <- d[[met$col]]

      ylim <- range(v[is.finite(v)], na.rm = TRUE)
      if (!all(is.finite(ylim)) || diff(ylim) == 0) {
        ylim <- ylim + c(-0.05, 0.05)
      }
      ylim <- ylim + c(-1, 1) * 0.08 * diff(ylim)

      plot(NA, xlim = range(x_at), ylim = ylim,
           xlab = "OT weight", ylab = met$lab,
           axes = FALSE, cex.lab = CEX_LAB)

      y_at <- pretty(ylim, 5)
      abline(h = y_at, col = COL_GRID, lwd = 1.1)
      abline(v = x_at, col = COL_GRID, lwd = 0.6)

      if (identical(met$col, "pearson")) {
        abline(h = 0, col = COL_REF, lwd = 1.4, lty = 3)
      }

      for (ct in ct_all) {
        dd <- d[d$celltype == ct, ]
        if (!nrow(dd)) next
        dd <- dd[order(dd$ot_weight), ]
        lines(dd$ot_weight, dd[[met$col]], col = pal[[ct]], lwd = 2.0)
        points(dd$ot_weight, dd[[met$col]], col = pal[[ct]], pch = 16, cex = 0.7)
      }

      axis(1, at = x_at, labels = format(x_at, trim = TRUE），
           cex.axis = CEX_AX, col = NA, col.ticks = COL_EDGE, tcl = -0.3)
      axis(2, at = y_at, las = 1, cex.axis = CEX_AX,
           col = NA, col.ticks = COL_EDGE, tcl = -0.3)
      box(col = COL_EDGE)

      if (r == 1L) tag_panel(LETTERS[m])

      if (m == 1L) {
        mtext(ds, side = 2, line = 4.0, font = 2, cex = 0.85)
      }
    }
  }

  par(fig = c(0, 1, 0, 1), oma = c(0, 0, 0, 0), mar = c(0, 0, 0, 0), new = TRUE)
  plot(NA, xlim = c(0, 1), ylim = c(0, 1), axes = FALSE, xlab = "", ylab = "")

  legend("right", legend = ct_all, col = pal[ct_all],
         lwd = 2.0, pch = 16, bty = "n", cex = 0.9, xpd = TRUE,
         inset = c(0.005, 0))
}

pdf_path <- file.path(FIG_DIR, paste0(OUT_NAME, ".pdf"))
tif_path <- file.path(FIG_DIR, paste0(OUT_NAME, ".tif"))

pdf(pdf_path, width = FIG_W, height = FIG_H, useDingbats = FALSE)
draw_figure()
dev.off()

log_msg("wrote %s", pdf_path)

tif_ok <- FALSE

if (requireNamespace("ragg", quietly = TRUE)) {
  ragg::agg_tiff(tif_path, width = FIG_W, height = FIG_H, units = "in",
                 res = FIG_DPI, compression = "lzw", background = "white")
  draw_figure()
  dev.off()
  tif_ok <- file.exists(tif_path) && file.size(tif_path) > 0
}

if (!tif_ok && isTRUE(capabilities("tiff"))) {
  args <- list(filename = tif_path, width = FIG_W, height = FIG_H,
               units = "in", res = FIG_DPI, compression = "lzw")
  if (isTRUE(capabilities("cairo"))) args$type <- "cairo"
  do.call(tiff, args)
  draw_figure()
  dev.off()
  tif_ok <- file.exists(tif_path) && file.size(tif_path) > 0
}

if (tif_ok) {
  log_msg("wrote %s", tif_path)
} else {
  log_msg("TIFF export unavailable (no ragg, no libtiff); PDF written only")
}

log_msg("Figures in %s", FIG_DIR)
log_msg("Done.")