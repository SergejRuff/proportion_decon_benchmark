#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(data.table)
})

PROJ <- "/mnt/ceph-hdd/cold/nhr_ni_starter_26854"

OUT_DIR <- file.path(PROJ, "bulk_deconvolution/output/expression_r_impplots")
OUT_NAME <- "expression_r_python_comparison"

dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)

SOURCES <- list(
  tape_overall = list(
    label = "tape_overall",
    layout = "overall",
    python = file.path(
      PROJ,
      "bulk_deconvolution/output/tape_cov_10seeds_expr_prop/expression/overall"
    ),
    r = file.path(
      PROJ,
      "bulk_deconvolution/output/r_implementations/tape_10seeds_expr_prop/expression/overall"
    )
  ),
  tape_persample = list(
    label = "tape_persample",
    layout = "per_sample",
    python = file.path(
      PROJ,
      "bulk_deconvolution/output/tape_cov_10seeds_expr_prop/expression/per_sample"
    ),
    r = file.path(
      PROJ,
      "bulk_deconvolution/output/r_implementations/tape_10seeds_expr_prop/expression/per_sample"
    )
  ),
  dissect = list(
    label = "dissect",
    layout = "per_sample",
    python = file.path(
      PROJ,
      "bulk_deconvolution/output/dissect_cov_10seeds_expr/expression"
    ),
    r = file.path(
      PROJ,
      "bulk_deconvolution/output/r_implementations/dissect_10seeds_default5/expression"
    )
  )
)

SEEDS_PAIRED <- 0L
SEEDS_VARIABILITY <- 0:2

MAX_ROWS <- 300L
MAX_GENES <- 4000L
MAX_SCATTER_PER_METHOD <- 40000L

FIG_W <- 15
FIG_H <- 11
FIG_DPI <- 300

COL_PY <- "#BBBBBB"
COL_R <- "#E69F00"
COL_CROSS <- "#0072B2"
COL_CT <- "#f24d71"
COL_POINT <- "#E69F00"
COL_GRID <- "#E4E4E4"
COL_EDGE <- "#404040"
COL_REF <- "#000000"
COL_SEP <- "#555555"

CEX_AX <- 1.00
CEX_LAB <- 1.15
CEX_XLAB <- 0.95
CEX_TAG <- 1.30
CEX_ANN <- 1.00

set.seed(1)

timestamp <- function() format(Sys.time(), "%Y-%m-%d %H:%M:%S")

log_msg <- function(fmt, ...) {
  message("[", timestamp(), "] ", sprintf(fmt, ...))
}

celltype_from_file <- function(path) {
  base <- sub("\\.tsv$", "", basename(path))
  sub(".*_expression_", "", base)
}

list_expression_files <- function(root) {
  if (!dir.exists(root)) return(NULL)

  seed_dirs <- list.files(root, pattern = "^seed_", full.names = TRUE)
  if (length(seed_dirs) == 0L) return(NULL)

  rows <- lapply(seed_dirs, function(sd) {
    seed <- as.integer(sub("^seed_", "", basename(sd)))
    ds_dirs <- list.files(sd, full.names = TRUE)
    ds_dirs <- ds_dirs[file.info(ds_dirs)$isdir]

    if (length(ds_dirs) == 0L) return(NULL)

    do.call(rbind, lapply(ds_dirs, function(dd) {
      files <- list.files(dd, full.names = TRUE, pattern = "\\.tsv$")
      files <- files[!grepl("_expression_combined\\.tsv$", files)]
      files <- files[grepl("_expression_", basename(files))]

      if (length(files) == 0L) return(NULL)

      data.frame(
        seed = seed,
        dataset = basename(dd),
        celltype = celltype_from_file(files),
        path = files,
        stringsAsFactors = FALSE
      )
    }))
  })

  out <- do.call(rbind, rows)
  if (is.null(out) || nrow(out) == 0L) return(NULL)
  out
}

read_expression <- function(path) {
  dt <- data.table::fread(path, sep = "\t", header = TRUE, showProgress = FALSE)
  ids <- as.character(dt[[1]])
  dt[, 1 := NULL]
  m <- as.matrix(dt)
  storage.mode(m) <- "double"
  rownames(m) <- ids
  m
}

align_pair <- function(A, B) {
  rows <- intersect(rownames(A), rownames(B))
  cols <- intersect(colnames(A), colnames(B))

  if (length(rows) == 0L || length(cols) == 0L) return(NULL)

  list(A = A[rows, cols, drop = FALSE], B = B[rows, cols, drop = FALSE])
}

subsample_pair <- function(pair, max_rows, max_genes) {
  rows <- seq_len(nrow(pair$A))
  cols <- seq_len(ncol(pair$A))

  if (length(rows) > max_rows) rows <- sort(sample(rows, max_rows))
  if (length(cols) > max_genes) cols <- sort(sample(cols, max_genes))

  list(
    A = pair$A[rows, cols, drop = FALSE],
    B = pair$B[rows, cols, drop = FALSE]
  )
}

safe_cor <- function(x, y) {
  if (length(x) < 3L) return(NA_real_)
  if (stats::sd(x) == 0 || stats::sd(y) == 0) return(NA_real_)
  stats::cor(x, y)
}

paired_metrics <- function(A, B, method, layout, dataset, seed, celltype) {
  row_cor <- vapply(
    seq_len(nrow(A)),
    function(i) safe_cor(A[i, ], B[i, ]),
    numeric(1)
  )

  mae <- rowMeans(abs(A - B))
  rmse <- sqrt(rowMeans((A - B)^2))
  nmae <- mae / pmax(rowMeans(abs(B)), 1e-8)

  data.frame(
    method = method, dataset = dataset, seed = seed, celltype = celltype,
    row_id = rownames(A),
    row_type = if (identical(layout, "overall")) "celltype" else "sample",
    cor = row_cor, mae = mae, rmse = rmse, nmae = nmae,
    row.names = NULL, stringsAsFactors = FALSE
  )
}

row_medians <- function(M) {
  if (requireNamespace("matrixStats", quietly = TRUE)) {
    matrixStats::rowMedians(M)
  } else {
    apply(M, 1, stats::median)
  }
}

within_pairs <- function(M) {
  if (ncol(M) < 2L) return(rep(NA_real_, nrow(M)))
  ij <- utils::combn(ncol(M), 2)
  D <- matrix(NA_real_, nrow(M), ncol(ij))
  for (k in seq_len(ncol(ij))) {
    D[, k] <- abs(M[, ij[1, k]] - M[, ij[2, k]])
  }
  row_medians(D)
}

cross_pairs <- function(A, B) {
  D <- matrix(NA_real_, nrow(A), ncol(A) * ncol(B))
  k <- 0L
  for (i in seq_len(ncol(A))) {
    for (j in seq_len(ncol(B))) {
      k <- k + 1L
      D[, k] <- abs(A[, i] - B[, j])
    }
  }
  row_medians(D)
}

log_msg("Scanning expression outputs")

available <- list()

for (key in names(SOURCES)) {
  src <- SOURCES[[key]]

  py_index <- list_expression_files(src$python)
  r_index <- list_expression_files(src$r)

  n_py <- if (is.null(py_index)) 0L else nrow(py_index)
  n_r <- if (is.null(r_index)) 0L else nrow(r_index)

  log_msg("%-16s Python: %5d files | R: %5d files", src$label, n_py, n_r)

  if (n_py == 0L || n_r == 0L) {
    log_msg("  skipping %s, one implementation has no output", src$label)
    next
  }

  key_py <- paste(py_index$seed, py_index$dataset, py_index$celltype, sep = "|")
  key_r <- paste(r_index$seed, r_index$dataset, r_index$celltype, sep = "|")

  shared <- intersect(key_py, key_r)

  if (length(shared) == 0L) {
    log_msg("  skipping %s, no matching seed/dataset/celltype pairs", src$label)
    next
  }

  available[[key]] <- list(
    label = src$label,
    layout = src$layout,
    python = py_index[match(shared, key_py), , drop = FALSE],
    r = r_index[match(shared, key_r), , drop = FALSE]
  )

  log_msg("  %d paired files | %d datasets | %d seeds | %d cell types",
          length(shared),
          length(unique(available[[key]]$python$dataset)),
          length(unique(available[[key]]$python$seed)),
          length(unique(available[[key]]$python$celltype)))
}

if (length(available) == 0L) {
  stop("No method has paired R and Python expression output.")
}

log_msg("Methods available: %s", paste(names(available), collapse = ", "))

rowwise_list <- list()
scatter_list <- list()

for (key in names(available)) {
  src <- available[[key]]

  seeds_here <- intersect(SEEDS_PAIRED, unique(src$python$seed))
  if (length(seeds_here) == 0L) seeds_here <- min(unique(src$python$seed))

  sel <- src$python$seed %in% seeds_here
  py_sel <- src$python[sel, , drop = FALSE]
  r_sel <- src$r[sel, , drop = FALSE]

  log_msg("Paired metrics for %s (%d file pairs, seed %s)",
          src$label, nrow(py_sel), paste(seeds_here, collapse = ", "))

  per_file_scatter <- max(
    500L,
    as.integer(MAX_SCATTER_PER_METHOD / max(1L, nrow(py_sel)))
  )

  progress <- utils::txtProgressBar(min = 0, max = nrow(py_sel), style = 3)

  for (i in seq_len(nrow(py_sel))) {
    P <- read_expression(py_sel$path[i])
    R <- read_expression(r_sel$path[i])

    pair <- align_pair(P, R)
    rm(P, R)

    if (is.null(pair)) {
      utils::setTxtProgressBar(progress, i)
      next
    }

    sub <- subsample_pair(pair, MAX_ROWS, MAX_GENES)
    rm(pair)

    rowwise_list[[length(rowwise_list) + 1L]] <- paired_metrics(
      A = sub$A, B = sub$B,
      method = src$label, layout = src$layout,
      dataset = py_sel$dataset[i], seed = py_sel$seed[i],
      celltype = py_sel$celltype[i]
    )

    n_cells <- length(sub$A)
    take <- if (n_cells > per_file_scatter) {
      sample.int(n_cells, per_file_scatter)
    } else {
      seq_len(n_cells)
    }

    scatter_list[[length(scatter_list) + 1L]] <- data.frame(
      method = src$label,
      py = as.vector(sub$B)[take],
      r = as.vector(sub$A)[take],
      row.names = NULL, stringsAsFactors = FALSE
    )

    rm(sub)
    utils::setTxtProgressBar(progress, i)
  }

  close(progress)
  gc(verbose = FALSE)
}

rowwise <- do.call(rbind, rowwise_list)
scatter <- do.call(rbind, scatter_list)

log_msg("Variability analysis")

var_list <- list()

for (key in names(available)) {
  src <- available[[key]]

  seeds_here <- intersect(SEEDS_VARIABILITY, unique(src$python$seed))

  if (length(seeds_here) < 2L) {
    log_msg("  %s: fewer than two shared seeds, skipping", src$label)
    next
  }

  first_ds <- sort(unique(src$python$dataset))[1]
  cts <- sort(unique(src$python$celltype[src$python$dataset == first_ds]))

  log_msg("  %s: %s, %d cell types, seeds %s",
          src$label, first_ds, length(cts), paste(seeds_here, collapse = ", "))

  for (ct in cts) {
    py_paths <- vapply(seeds_here, function(s) {
      hit <- src$python$path[
        src$python$seed == s & src$python$dataset == first_ds &
          src$python$celltype == ct
      ]
      if (length(hit) == 0L) NA_character_ else hit[1]
    }, character(1))

    r_paths <- vapply(seeds_here, function(s) {
      hit <- src$r$path[
        src$r$seed == s & src$r$dataset == first_ds & src$r$celltype == ct
      ]
      if (length(hit) == 0L) NA_character_ else hit[1]
    }, character(1))

    if (anyNA(py_paths) || anyNA(r_paths)) next

    PY <- NULL
    RR <- NULL
    ref_rows <- NULL
    ref_cols <- NULL
    ok <- TRUE

    for (s in seq_along(seeds_here)) {
      pair <- align_pair(
        read_expression(py_paths[s]),
        read_expression(r_paths[s])
      )

      if (is.null(pair)) { ok <- FALSE; break }

      if (is.null(ref_rows)) {
        rows <- seq_len(nrow(pair$A))
        cols <- seq_len(ncol(pair$A))
        if (length(rows) > MAX_ROWS) rows <- sort(sample(rows, MAX_ROWS))
        if (length(cols) > MAX_GENES) cols <- sort(sample(cols, MAX_GENES))
        ref_rows <- rownames(pair$A)[rows]
        ref_cols <- colnames(pair$A)[cols]
        n_cells <- length(ref_rows) * length(ref_cols)
        PY <- matrix(NA_real_, n_cells, length(seeds_here))
        RR <- matrix(NA_real_, n_cells, length(seeds_here))
      }

      if (!all(ref_rows %in% rownames(pair$A)) ||
          !all(ref_cols %in% colnames(pair$A))) {
        ok <- FALSE
        break
      }

      PY[, s] <- as.vector(pair$B[ref_rows, ref_cols, drop = FALSE])
      RR[, s] <- as.vector(pair$A[ref_rows, ref_cols, drop = FALSE])

      rm(pair)
    }

    if (!ok || is.null(PY)) next

    d_py <- within_pairs(PY)
    d_r <- within_pairs(RR)
    d_cross <- cross_pairs(RR, PY)

    var_list[[length(var_list) + 1L]] <- data.frame(
      method = src$label, dataset = first_ds, celltype = ct,
      d_py = d_py, d_r = d_r, d_cross = d_cross,
      q = d_cross / (d_py + 1e-8),
      row.names = NULL, stringsAsFactors = FALSE
    )

    rm(PY, RR)
    gc(verbose = FALSE)
  }
}

variability <- if (length(var_list)) do.call(rbind, var_list) else NULL

summarise_by <- function(d, value, group_cols) {
  s <- split(d[[value]], d[group_cols], drop = TRUE)
  keys <- strsplit(names(s), "\\.")

  do.call(rbind, lapply(seq_along(s), function(i) {
    x <- s[[i]][is.finite(s[[i]])]
    if (length(x) == 0L) return(NULL)
    out <- as.data.frame(
      as.list(setNames(keys[[i]], group_cols)),
      stringsAsFactors = FALSE
    )
    out$n <- length(x)
    out$mean <- mean(x)
    out$median <- stats::median(x)
    out$q25 <- stats::quantile(x, 0.25, names = FALSE)
    out$q75 <- stats::quantile(x, 0.75, names = FALSE)
    out
  }))
}

method_stats <- do.call(rbind, lapply(split(rowwise, rowwise$method), function(d) {
  data.frame(
    method = d$method[1],
    n_rows = nrow(d),
    cor_mean = mean(d$cor, na.rm = TRUE),
    cor_median = stats::median(d$cor, na.rm = TRUE),
    nmae_mean = mean(d$nmae, na.rm = TRUE),
    nmae_median = stats::median(d$nmae, na.rm = TRUE),
    mae_median = stats::median(d$mae, na.rm = TRUE),
    rmse_median = stats::median(d$rmse, na.rm = TRUE),
    row.names = NULL, stringsAsFactors = FALSE
  )
}))

summary_cor_ct <- summarise_by(rowwise, "cor", c("method", "celltype"))
summary_nmae_ct <- summarise_by(rowwise, "nmae", c("method", "celltype"))

summary_variability <- if (!is.null(variability)) {
  do.call(rbind, lapply(split(variability, variability$method), function(d) {
    data.frame(
      method = d$method[1],
      n = nrow(d),
      median_d_py = stats::median(d$d_py, na.rm = TRUE),
      median_d_r = stats::median(d$d_r, na.rm = TRUE),
      median_d_cross = stats::median(d$d_cross, na.rm = TRUE),
      median_Q = stats::median(d$q, na.rm = TRUE),
      frac_Q_lt_1 = mean(d$q < 1, na.rm = TRUE),
      row.names = NULL, stringsAsFactors = FALSE
    )
  }))
} else {
  NULL
}

cat("\n", strrep("=", 78), "\nAGREEMENT BETWEEN IMPLEMENTATIONS\n",
    strrep("=", 78), "\n", sep = "")
print(method_stats, row.names = FALSE, digits = 4)

cat("\n", strrep("=", 78), "\nCORRELATION BY CELL TYPE\n",
    strrep("=", 78), "\n", sep = "")
print(summary_cor_ct, row.names = FALSE, digits = 4)

if (!is.null(summary_variability)) {
  cat("\n", strrep("=", 78), "\nSEED VARIABILITY\n",
      strrep("=", 78), "\n", sep = "")
  print(summary_variability, row.names = FALSE, digits = 4)
}

write.csv(rowwise, file.path(OUT_DIR, paste0(OUT_NAME, "_rowwise.csv")),
          row.names = FALSE)
write.csv(method_stats,
          file.path(OUT_DIR, paste0(OUT_NAME, "_method_summary.csv")),
          row.names = FALSE)
write.csv(summary_cor_ct,
          file.path(OUT_DIR, paste0(OUT_NAME, "_cor_by_celltype.csv")),
          row.names = FALSE)
write.csv(summary_nmae_ct,
          file.path(OUT_DIR, paste0(OUT_NAME, "_nmae_by_celltype.csv")),
          row.names = FALSE)

if (!is.null(variability)) {
  write.csv(summary_variability,
            file.path(OUT_DIR, paste0(OUT_NAME, "_variability_summary.csv")),
            row.names = FALSE)
}

log_msg("CSV files written to %s", normalizePath(OUT_DIR))

meths <- names(available)
meths <- meths[meths %in% unique(rowwise$method)]

rowwise$method <- factor(rowwise$method, levels = meths)
scatter$method <- factor(scatter$method, levels = meths)
if (!is.null(variability)) {
  variability$method <- factor(variability$method, levels = meths)
}

has_variability <- !is.null(variability) && nrow(variability) > 0L

tag <- function(i) {
  mtext(LETTERS[i], side = 3, adj = 0, line = 0.6, font = 2, cex = CEX_TAG)
}

rot_labels <- function(at, labels, cex) {
  usr <- par("usr")
  text(x = at, y = usr[3] - 0.045 * diff(usr[3:4]),
       labels = labels, srt = 45, adj = 1, xpd = TRUE, cex = cex)
}

styled_box <- function(values, groups, fills, ylab, ref = NULL,
                       boxwex = 0.62, vsep = NULL, labels = NULL,
                       label_at = NULL) {
  keep <- is.finite(values)
  values <- values[keep]
  groups <- droplevels(as.factor(groups[keep]))

  bs <- boxplot(values ~ groups, plot = FALSE)
  ylim <- range(bs$stats, na.rm = TRUE)
  if (!all(is.finite(ylim)) || diff(ylim) == 0) ylim <- ylim + c(-0.01, 0.01)
  ylim <- ylim + c(-1, 1) * 0.06 * diff(ylim)
  nb <- ncol(bs$stats)

  plot(NA, xlim = c(0.4, nb + 0.6), ylim = ylim,
       axes = FALSE, xlab = "", ylab = ylab, cex.lab = CEX_LAB)

  at <- pretty(ylim, 6)
  abline(h = at, col = COL_GRID, lwd = 1.1)

  boxplot(values ~ groups, add = TRUE, axes = FALSE,
          col = fills, border = "white", medcol = "white", medlwd = 2.4,
          whiskcol = fills, whisklty = 1, whisklwd = 1.5,
          staplecol = fills, staplelwd = 1.5, staplewex = 0.45,
          boxwex = boxwex, outline = FALSE)

  if (!is.null(ref)) abline(h = ref, col = COL_REF, lwd = 2, lty = 2)

  if (!is.null(vsep)) {
    abline(v = vsep, col = COL_SEP, lwd = 1.8, lty = 2)
  }

  axis(2, at = at, las = 1, cex.axis = CEX_AX,
       col = NA, col.ticks = COL_EDGE, tcl = -0.3)
  box(col = COL_EDGE)

  rot_labels(
    if (is.null(label_at)) seq_len(nb) else label_at,
    if (is.null(labels)) bs$names else labels,
    CEX_XLAB
  )

  invisible(bs)
}

ct_levels <- sort(unique(rowwise$celltype))
rowwise$ct_group <- factor(
  paste(rowwise$method, rowwise$celltype, sep = "|"),
  levels = unlist(lapply(meths, function(m) paste(m, ct_levels, sep = "|")))
)
rowwise$ct_group <- droplevels(rowwise$ct_group)

ct_labels <- sub(".*\\|", "", levels(rowwise$ct_group))
ct_method <- sub("\\|.*", "", levels(rowwise$ct_group))
ct_counts <- as.integer(table(factor(ct_method, levels = meths)))
ct_counts <- ct_counts[ct_counts > 0]
ct_sep <- if (length(ct_counts) > 1L) {
  utils::head(cumsum(ct_counts), -1) + 0.5
} else {
  NULL
}
ct_mid <- cumsum(ct_counts) - ct_counts / 2 + 0.5

draw_figure <- function() {
  layout_matrix <- if (has_variability) {
    rbind(
      c(1, 1, 2, 2, 3, 3),
      c(0, 4, 4, 5, 5, 0)
    )
  } else {
    rbind(
      c(1, 1, 2, 2, 3, 3),
      c(0, 0, 4, 4, 0, 0)
    )
  }

  layout(layout_matrix, heights = c(1, 1.3))

  par(mgp = c(2.7, 0.8, 0))

  panel <- 1L

  for (m in meths) {
    d <- scatter[scatter$method == m, ]
    st <- method_stats[method_stats$method == m, ]

    lim <- range(c(d$py, d$r), finite = TRUE)

    par(mar = c(4.6, 4.8, 3.0, 0.8))
    plot(d$py, d$r, pch = 16, cex = 0.25,
         col = grDevices::adjustcolor(COL_POINT, 0.22),
         xlim = lim, ylim = lim, xlab = "Python estimate",
         ylab = "R estimate", cex.axis = CEX_AX, cex.lab = CEX_LAB)
    abline(0, 1, col = COL_REF, lwd = 1.8)

    usr <- par("usr")
    text(usr[1] + 0.04 * diff(usr[1:2]), usr[4] - 0.05 * diff(usr[3:4]),
         paste0(m, "\nr = ", sprintf("%.4f", st$cor_mean),
                "\nNMAE = ", sprintf("%.4f", st$nmae_mean)),
         adj = c(0, 1), font = 2, cex = CEX_ANN)

    tag(panel)
    panel <- panel + 1L
  }

  par(mar = c(10.5, 5.0, 3.0, 0.8))

  styled_box(rowwise$cor, rowwise$ct_group,
             fills = COL_CT,
             ylab = "correlation across genes",
             boxwex = 0.68,
             vsep = ct_sep,
             labels = ct_labels)

  usr <- par("usr")
  text(x = ct_mid, y = usr[4] + 0.02 * diff(usr[3:4]),
       labels = meths[seq_along(ct_mid)], font = 2, cex = 0.95, xpd = TRUE)

  tag(panel)
  panel <- panel + 1L

  if (has_variability) {
    dl <- rbind(
      data.frame(method = variability$method, kind = "Py-Py", d = variability$d_py),
      data.frame(method = variability$method, kind = "R-R", d = variability$d_r),
      data.frame(method = variability$method, kind = "R-Py", d = variability$d_cross)
    )
    dl$kind <- factor(dl$kind, levels = c("Py-Py", "R-R", "R-Py"))
    dl$method <- droplevels(dl$method)

    nm <- nlevels(dl$method)

    styled_box(dl$d, interaction(dl$kind, dl$method, drop = TRUE),
               fills = rep(c(COL_PY, COL_R, COL_CROSS), nm),
               ylab = "median pairwise |difference|",
               boxwex = 0.68,
               vsep = if (nm > 1) seq(3.5, by = 3, length.out = nm - 1) else NULL,
               labels = levels(dl$method),
               label_at = seq(2, by = 3, length.out = nm))

    legend("topleft", c("Py-Py", "R-R", "R-Py"),
           fill = c(COL_PY, COL_R, COL_CROSS), border = NA,
           bty = "n", cex = 0.9)

    tag(panel)
  }

  layout(1)
}

pdf(file.path(OUT_DIR, paste0(OUT_NAME, ".pdf")),
    width = FIG_W, height = FIG_H, useDingbats = FALSE)
draw_figure()
dev.off()

tiff(file.path(OUT_DIR, paste0(OUT_NAME, ".tif")),
     width = FIG_W, height = FIG_H, units = "in", res = FIG_DPI,
     compression = "lzw", type = "cairo")
draw_figure()
dev.off()

log_msg("Figures written to %s", normalizePath(OUT_DIR))

draw_figure()

log_msg("Methods compared: %s", paste(meths, collapse = ", "))
log_msg("Done.")