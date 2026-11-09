rm(list = ls())

suppressPackageStartupMessages({
  library(data.table)
})

# if (.Platform$OS.type == "unix") {
#   os_prefix <- "/home/ag_bioinf/"
# } else {
#   os_prefix <- "G:/tiergenomik/AG_bioinf/"
# }

# quasar <- list.files(
#   paste0(os_prefix, "research/Ruff_Sergej/13_QUASAR/analysis/code/quasar/quasar_workflow/R"),
#   full.names = TRUE)
# invisible(lapply(quasar, source))

quasar <- list.files("/home/sergej/Schreibtisch/program/quasar/R/", full.names = TRUE)
lapply(quasar, source)

# quasar_prop_metrics() appends the mean to every metric vector as element
# "mean". $values = vectors without it, $mean = the means (one per metric).
split_quasar_metrics <- function(metrics) {
  has_mean <- vapply(metrics, function(v) "mean" %in% names(v), logical(1))
  if (!all(has_mean)) {
    stop("quasar_prop_metrics() returned no 'mean' element for: ",
         paste(names(metrics)[!has_mean], collapse = ", "),
         ". Update/reload the quasar package.")
  }
  list(
    values = lapply(metrics, function(v) v[names(v) != "mean"]),
    mean   = vapply(metrics, function(v) unname(v[["mean"]]), numeric(1))
  )
}

set.seed(1)

# SWEEP_DIR <- paste0(
#   os_prefix,
#   "research/Ruff_Sergej/10_compare_deconvolution_methods/analysis/code/",
#   "methods_python/run_meth_realbulk/omics_ot_influence/output"
# )

SWEEP_DIR <- "methods_python/run_meth_realbulk/omics_ot_influence/output"

GT_DIR <- "/home/sergej/Schreibtisch/program/10_compare_deconvolution_methods/analysis/data_derived/real_bulk_pbmc_8k/bulk/rds_files/"


# GT_DIR <- paste0(
#   os_prefix,
#   "research/Ruff_Sergej/10_compare_deconvolution_methods/analysis/",
#   "data_derived/real_bulk_pbmc_8k/bulk/rds_files"
# )

FIG_DIR <- file.path(SWEEP_DIR, "figure")
TAB_DIR <- file.path(SWEEP_DIR, "metrics")

dir.create(FIG_DIR, recursive = TRUE, showWarnings = FALSE)
dir.create(TAB_DIR, recursive = TRUE, showWarnings = FALSE)

OUT_NAME <- "omics_ot_sweep"

FIG_W <- 14
FIG_H <- 16
FIG_DPI <- 300

COL_GRID <- "#E4E4E4"
COL_EDGE <- "#404040"
COL_REF  <- "#000000"
COL_MEAN <- "#000000"

CEX_AX   <- 1.15
CEX_LAB  <- 1.45
CEX_LEG  <- 1.20
CEX_ROW  <- 1.25
CEX_TAG  <- 1.50

timestamp <- function() format(Sys.time(), "%Y-%m-%d %H:%M:%S")
log_msg <- function(fmt, ...) message("[", timestamp(), "] ", sprintf(fmt, ...))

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

harmonise_celltypes <- function(pred, gt) {
  norm <- function(x) tolower(gsub("[^a-z0-9]+", "", tolower(x)))

  pc <- colnames(pred)
  gc_ <- colnames(gt)

  hit <- match(norm(pc), norm(gc_))
  ok <- !is.na(hit)

  if (any(ok)) colnames(pred)[ok] <- gc_[hit[ok]]

  pred
}

pooled_metrics <- function(est, gt, epsilon = 1e-12) {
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

    res_split <- split_quasar_metrics(res)
    res       <- res_split$values
    res_mean  <- res_split$mean

    pooled <- pooled_metrics(est, gt)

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
      n_samples = pooled$n_samples,
      n_celltypes = pooled$n_celltypes,
      rmse = res_mean[["cell_type_rmse"]],
      pearson = res_mean[["pearson_celltype_cor"]],
      jsd = res_mean[["per_celltype_jsd"]],
      spearman = res_mean[["spearman_celltype_cor"]],
      nmae = res_mean[["cell_type_nmae"]],
      pooled_rmse = pooled$rmse,
      pooled_pearson = pooled$pearson,
      pooled_jsd = pooled$jsd
    )

    rm(est, res, res_split, res_mean, pooled)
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

METRIC_BETTER <- c(pearson = "higher", rmse = "lower", jsd = "lower")

compare_to_baseline <- function(ov) {
  out <- list()

  for (ds in sort(unique(ov$dataset))) {
    d <- ov[ov$dataset == ds, ]
    d <- d[order(d$ot_weight), ]

    if (!any(d$ot_weight == 0)) next

    base <- d[d$ot_weight == 0, ][1, ]
    rest <- d[d$ot_weight > 0, ]

    if (!nrow(rest)) next

    for (met in names(METRIC_BETTER)) {
      dir <- METRIC_BETTER[[met]]
      b <- base[[met]]
      v <- rest[[met]]

      better <- if (identical(dir, "higher")) v > b else v < b

      best_i <- if (identical(dir, "higher")) which.max(v) else which.min(v)
      best_w <- rest$ot_weight[best_i]
      best_v <- v[best_i]

      delta_best <- if (identical(dir, "higher")) best_v - b else b - best_v
      rel_best <- if (is.finite(b) && abs(b) > 0) 100 * delta_best / abs(b) else NA_real_

      rho <- suppressWarnings(
        cor(d$ot_weight, d[[met]], method = "spearman", use = "complete.obs"))

      trend <- if (!is.finite(rho)) "flat" else if (abs(rho) < 0.3) {
        "flat"
      } else if ((identical(dir, "higher") && rho > 0) ||
                 (identical(dir, "lower") && rho < 0)) {
        "improves with weight"
      } else {
        "degrades with weight"
      }

      frac <- mean(better, na.rm = TRUE)

      verdict <- if (frac >= 0.75 && rel_best >= 5) {
        "helps"
      } else if (frac <= 0.25) {
        "hurts"
      } else {
        "no clear effect"
      }

      out[[length(out) + 1L]] <- data.table::data.table(
        dataset = ds,
        metric = met,
        better_when = dir,
        value_at_ot0 = b,
        best_value = best_v,
        best_ot_weight = best_w,
        improvement_over_ot0 = delta_best,
        percent_improvement = rel_best,
        frac_weights_better_than_ot0 = frac,
        spearman_weight_vs_metric = rho,
        trend = trend,
        verdict = verdict
      )
    }
  }

  as.data.frame(data.table::rbindlist(out), stringsAsFactors = FALSE)
}

ot_effect <- compare_to_baseline(overall)

ot_effect_ct <- local({
  out <- list()

  for (ds in sort(unique(per_ct$dataset))) {
    for (ct in sort(unique(per_ct$celltype[per_ct$dataset == ds]))) {
      d <- per_ct[per_ct$dataset == ds & per_ct$celltype == ct, ]
      d <- d[order(d$ot_weight), ]

      if (!any(d$ot_weight == 0) || nrow(d) < 2L) next

      base <- d[d$ot_weight == 0, ][1, ]
      rest <- d[d$ot_weight > 0, ]

      for (met in names(METRIC_BETTER)) {
        dir <- METRIC_BETTER[[met]]
        b <- base[[met]]
        v <- rest[[met]]

        better <- if (identical(dir, "higher")) v > b else v < b
        best_v <- if (identical(dir, "higher")) max(v, na.rm = TRUE) else min(v, na.rm = TRUE)

        out[[length(out) + 1L]] <- data.table::data.table(
          dataset = ds, celltype = ct, metric = met,
          value_at_ot0 = b, best_value = best_v,
          frac_weights_better_than_ot0 = mean(better, na.rm = TRUE)
        )
      }
    }
  }

  as.data.frame(data.table::rbindlist(out), stringsAsFactors = FALSE)
})

data.table::fwrite(per_ct,
  file.path(TAB_DIR, paste0(OUT_NAME, "_per_celltype.csv")))
data.table::fwrite(overall,
  file.path(TAB_DIR, paste0(OUT_NAME, "_overall.csv")))
data.table::fwrite(ot_effect,
  file.path(TAB_DIR, paste0(OUT_NAME, "_ot_effect.csv")))
data.table::fwrite(ot_effect_ct,
  file.path(TAB_DIR, paste0(OUT_NAME, "_ot_effect_by_celltype.csv")))

log_msg("Tables written to %s", TAB_DIR)

cat("\n", strrep("=", 78),
    "\nMEAN ACROSS CELL TYPES, BY OT WEIGHT\n",
    strrep("=", 78), "\n", sep = "")
print(overall[, c("dataset", "ot_weight", "rmse", "pearson", "jsd")],
      row.names = FALSE, digits = 4)

cat("\n", strrep("=", 78),
    "\nPOOLED OVER ALL CELLS, BY OT WEIGHT\n",
    strrep("=", 78), "\n", sep = "")
print(overall[, c("dataset", "ot_weight", "pooled_rmse", "pooled_pearson",
                  "pooled_jsd")],
      row.names = FALSE, digits = 4)

cat("\n", strrep("=", 78), "\nDOES OT HELP? EACH WEIGHT vs OT = 0\n",
    strrep("=", 78), "\n", sep = "")
print(ot_effect[, c("dataset", "metric", "value_at_ot0", "best_value",
                    "best_ot_weight", "percent_improvement",
                    "frac_weights_better_than_ot0", "trend", "verdict")],
      row.names = FALSE, digits = 4)

cat("\n", strrep("=", 78), "\nVERDICT SUMMARY\n",
    strrep("=", 78), "\n", sep = "")

verdict_tab <- table(ot_effect$metric, ot_effect$verdict)
print(verdict_tab)

n_total <- nrow(ot_effect)
n_helps <- sum(ot_effect$verdict == "helps")
n_hurts <- sum(ot_effect$verdict == "hurts")
n_none <- sum(ot_effect$verdict == "no clear effect")

cat("\n")
cat(sprintf("helps           : %2d / %2d dataset-metric combinations\n", n_helps, n_total))
cat(sprintf("hurts           : %2d / %2d\n", n_hurts, n_total))
cat(sprintf("no clear effect : %2d / %2d\n", n_none, n_total))

cat("\nmedian percent improvement of the best weight over OT = 0: ",
    sprintf("%.1f%%", median(ot_effect$percent_improvement, na.rm = TRUE)), "\n", sep = "")

cat("median fraction of weights beating OT = 0: ",
    sprintf("%.2f", median(ot_effect$frac_weights_better_than_ot0, na.rm = TRUE)),
    "  (0.5 = coin flip)\n", sep = "")

best_w_tab <- table(ot_effect$best_ot_weight)
cat("\nbest OT weight, counted across dataset-metric combinations:\n")
print(best_w_tab)

if (n_helps >= 0.75 * n_total) {
  overall_call <- "OT improves performance consistently."
} else if (n_hurts >= 0.75 * n_total) {
  overall_call <- "OT degrades performance consistently."
} else if (n_none >= 0.5 * n_total) {
  overall_call <- paste(
    "No consistent effect of OT. Differences between weights are of the same",
    "size as the scatter between adjacent weights, which single runs cannot",
    "separate from seed noise. Repeat a few weights across several seeds",
    "before concluding."
  )
} else {
  overall_call <- "Mixed: the effect of OT depends on dataset and metric."
}

cat("\n", strwrap(overall_call, width = 78), "\n", sep = "\n")

writeLines(
  c("OmicsTweezer OT weight sweep - effect summary",
    paste0("generated: ", timestamp()),
    "",
    "Metrics are the mean across cell types.",
    "Pooled-over-all-cells values are kept in the pooled_* columns of",
    paste0(OUT_NAME, "_overall.csv"), "",
    sprintf("helps           : %d / %d dataset-metric combinations", n_helps, n_total),
    sprintf("hurts           : %d / %d", n_hurts, n_total),
    sprintf("no clear effect : %d / %d", n_none, n_total),
    "",
    sprintf("median percent improvement over OT = 0: %.1f%%",
            median(ot_effect$percent_improvement, na.rm = TRUE)),
    sprintf("median fraction of weights beating OT = 0: %.2f",
            median(ot_effect$frac_weights_better_than_ot0, na.rm = TRUE)),
    "",
    strwrap(overall_call, width = 78)),
  file.path(TAB_DIR, paste0(OUT_NAME, "_verdict.txt"))
)

ds_plot <- sort(unique(per_ct$dataset))
ct_all <- sort(unique(per_ct$celltype))

pal <- if (length(ct_all) <= 8L) {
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
  mtext(txt, side = 3, adj = 0, line = 0.6, font = 2, cex = CEX_TAG)
}

draw_figure <- function() {

  par(mfrow = c(length(ds_plot), length(METRICS)),
      mar = c(5.4, 6.2, 3.0, 1.0),
      mgp = c(3.6, 1.0, 0),
      oma = c(0.5, 3.0, 0.5, 12.0))

  for (r in seq_along(ds_plot)) {
    ds <- ds_plot[r]

    for (m in seq_along(METRICS)) {
      met <- METRICS[[m]]

      d <- per_ct[per_ct$dataset == ds, ]
      o <- overall[overall$dataset == ds, ]
      o <- o[order(o$ot_weight), ]

      v <- c(d[[met$col]], o[[met$col]])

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

      if (nrow(o)) {
        b <- o[[met$col]][o$ot_weight == 0]
        if (length(b) == 1L && is.finite(b)) {
          abline(h = b, col = COL_MEAN, lwd = 1.2, lty = 2)
        }
      }

      for (ct in ct_all) {
        dd <- d[d$celltype == ct, ]
        if (!nrow(dd)) next
        dd <- dd[order(dd$ot_weight), ]
        lines(dd$ot_weight, dd[[met$col]], col = pal[[ct]], lwd = 1.8)
        points(dd$ot_weight, dd[[met$col]], col = pal[[ct]], pch = 16, cex = 0.6)
      }

      if (nrow(o)) {
        lines(o$ot_weight, o[[met$col]], col = COL_MEAN, lwd = 3.0)
        points(o$ot_weight, o[[met$col]], col = COL_MEAN, pch = 16, cex = 0.9)
      }

      axis(1, at = x_at, labels = format(x_at, trim = TRUE),
           cex.axis = CEX_AX, col = NA, col.ticks = COL_EDGE, tcl = -0.35)
      axis(2, at = y_at, las = 1, cex.axis = CEX_AX,
           col = NA, col.ticks = COL_EDGE, tcl = -0.35)
      box(col = COL_EDGE)

      if (r == 1L) tag_panel(LETTERS[m])

      if (m == 1L) {
        mtext(ds, side = 2, line = 5.0, font = 2, cex = CEX_ROW)
      }
    }
  }

  par(fig = c(0, 1, 0, 1), oma = c(0, 0, 0, 0), mar = c(0, 0, 0, 0), new = TRUE)
  plot(NA, xlim = c(0, 1), ylim = c(0, 1), axes = FALSE, xlab = "", ylab = "")

  legend("right",
         legend = c(ct_all, "mean", "mean at OT = 0"),
         col = c(pal[ct_all], COL_MEAN, COL_MEAN),
         lwd = c(rep(2.2, length(ct_all)), 3.2, 1.4),
         lty = c(rep(1, length(ct_all)), 1, 2),
         pch = c(rep(16, length(ct_all)), 16, NA),
         pt.cex = 1.2,
         bty = "n", cex = CEX_LEG, xpd = TRUE, inset = c(0.005, 0))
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