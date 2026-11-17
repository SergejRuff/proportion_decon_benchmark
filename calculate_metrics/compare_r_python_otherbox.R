# Method display names (QUASAR, DISSECT, TAPE (overall), ...) shared with all other figures
source("/home/sergej/Schreibtisch/program/proportion_decon_benchmark/calculate_metrics/help_met.R")

ROOT <- "/home/sergej/Schreibtisch/program/proportion_decon_benchmark/methods_r/output/cov_seed"
#ROOT <-'G:/tiergenomik/AG_bioinf/research/Ruff_Sergej/10_compare_deconvolution_methods/analysis/code/methods_r/output/cov_seed'
PY_ROOT <- file.path(ROOT, "python")
R_ROOT  <- file.path(ROOT, "r_impl")

TRUTH_DIR <- paste0(
  "/home/sergej/Schreibtisch/program/10_compare_deconvolution_methods/",
  "analysis/data_derived/covid_immune_atlas/pseudo_bulk_all"
)


# TRUTH_DIR <- paste0(
#   'G:/tiergenomik/AG_bioinf/research/Ruff_Sergej/10_compare_deconvolution_methods/analysis/data_derived/covid_immune_atlas/pseudo_bulk_all'
# )


OUT_DIR  <- "calculate_metrics/output"
OUT_NAME <- "r_python_comparison"

FIG_W   <- 14
FIG_H   <- 16
FIG_DPI <- 300

MAX_PTS <- 50000

METHODS <- c("scaden", "tape_overall", "tape_persample", "dissect", "omicstweezer")

DELTA_PCC  <- 0.01
DELTA_RMSE <- 0.01
DELTA_JSD  <- 0.01

COL_PY    <- "#BBBBBB"
COL_R     <- "#E69F00"
COL_POINT <- "#E69F00"
COL_LINE  <- "#000000"
COL_BOUND <- "#0072B2"
COL_GRID  <- "#E4E4E4"
COL_EDGE  <- "#404040"



panel_background <- function(xgrid = NULL, ygrid = NULL) {
  if (!is.null(ygrid)) {
    abline(
      h = ygrid,
      col = COL_GRID,
      lwd = 1.1
    )
  }

  if (!is.null(xgrid)) {
    abline(
      v = xgrid,
      col = COL_GRID,
      lwd = 1.1
    )
  }
}

dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)

extract_matrix <- function(obj, path) {
  if (is.matrix(obj) || is.data.frame(obj)) return(as.matrix(obj))

  if (is.list(obj)) {
    preferred <- c("proportions", "predictions", "pred", "prop",
                   "estimated_proportions", "cell_proportions", "P")
    for (nm in preferred) {
      if (!is.null(obj[[nm]])) return(as.matrix(obj[[nm]]))
    }
    for (el in obj) {
      if (is.matrix(el) || is.data.frame(el)) return(as.matrix(el))
    }
  }

  stop("Could not extract a proportion matrix from ", path,
       "\n  names: ", paste(names(obj), collapse = ", "))
}

read_pred <- function(path) {
  ext <- tolower(tools::file_ext(path))

  m <- if (ext == "rds") {
    extract_matrix(readRDS(path), path)
  } else {
    as.matrix(read.delim(path, row.names = 1, check.names = FALSE))
  }

  storage.mode(m) <- "double"
  m
}

orient <- function(M, G, label) {
  if (setequal(rownames(M), rownames(G)) && setequal(colnames(M), colnames(G))) {
    return(M[rownames(G), colnames(G), drop = FALSE])
  }
  if (setequal(colnames(M), rownames(G)) && setequal(rownames(M), colnames(G))) {
    M <- t(M)
    return(M[rownames(G), colnames(G), drop = FALSE])
  }
  stop("Dimnames do not match truth for ", label,
       "\n  pred rows: ", paste(utils::head(rownames(M), 3), collapse = ", "),
       "\n  pred cols: ", paste(utils::head(colnames(M), 3), collapse = ", "))
}

jsd_rows <- function(P, Q) {
  P <- pmax(P, 0); Q <- pmax(Q, 0)
  P <- P / pmax(rowSums(P), .Machine$double.eps)
  Q <- Q / pmax(rowSums(Q), .Machine$double.eps)
  M <- (P + Q) / 2

  kl <- function(A, B) {
    r <- A * log2(A / B)
    r[A == 0] <- 0
    rowSums(r)
  }

  0.5 * kl(P, M) + 0.5 * kl(Q, M)
}

ccc <- function(x, y) {
  2 * stats::cov(x, y) /
    (stats::var(x) + stats::var(y) + (mean(x) - mean(y))^2)
}

# metrics_vs_truth <- function(M, G) {
#   data.frame(
#     pcc  = stats::cor(as.vector(M), as.vector(G)),
#     ccc  = ccc(as.vector(M), as.vector(G)),
#     rmse = sqrt(mean((M - G)^2)),
#     mae  = mean(abs(M - G)),
#     jsd  = mean(jsd_rows(M, G)),
#     stringsAsFactors = FALSE
#   )
# }

metrics_vs_truth <- function(M, G) {
  pcc_ct <- vapply(seq_len(ncol(G)), function(j) {
    if (stats::sd(M[, j]) == 0 || stats::sd(G[, j]) == 0) return(NA_real_)
    stats::cor(M[, j], G[, j])
  }, numeric(1))

  data.frame(
    pcc      = mean(pcc_ct, na.rm = TRUE),   # per-celltype mean, matches heatmap
    pcc_flat = stats::cor(as.vector(M), as.vector(G)),
    ccc      = ccc(as.vector(M), as.vector(G)),
    rmse     = sqrt(mean((M - G)^2)),
    mae      = mean(abs(M - G)),
    jsd      = mean(jsd_rows(M, G)),
    stringsAsFactors = FALSE
  )
}

run_key <- function(path) {
  sub(".*(pseudobulk_run_[0-9]+).*", "\\1", basename(path))
}

index_impl <- function(root, method, impl) {
  mdir <- file.path(root, method)
  if (!dir.exists(mdir)) return(NULL)

  seed_dirs <- list.files(mdir, pattern = "^seed_", full.names = TRUE)

  do.call(rbind, lapply(seed_dirs, function(sd) {
    files <- list.files(sd, pattern = "\\.(tsv|txt|rds)$", full.names = TRUE)
    if (length(files) == 0L) return(NULL)

    data.frame(
      method = method,
      impl   = impl,
      seed   = basename(sd),
      run    = run_key(files),
      path   = files,
      stringsAsFactors = FALSE
    )
  }))
}

idx <- do.call(rbind, lapply(METHODS, function(m) {
  rbind(index_impl(PY_ROOT, m, "Python"),
        index_impl(R_ROOT,  m, "R"))
}))

if (is.null(idx) || nrow(idx) == 0L) stop("No prediction files found.")

message("Files per method and implementation:")
print(table(idx$method, idx$impl))

key <- paste(idx$method, idx$seed, idx$run, sep = "|")
both <- names(which(table(key, idx$impl)[, "Python"] > 0 &
                    table(key, idx$impl)[, "R"] > 0))
dropped <- setdiff(unique(key), both)
if (length(dropped)) {
  message("\nUnpaired (dropped): ", length(dropped))
  print(utils::head(dropped, 20))
}
idx <- idx[key %in% both, , drop = FALSE]

runs <- unique(idx$run)
runs <- runs[order(as.integer(sub(".*_", "", runs)))]

truths <- setNames(lapply(runs, function(r) {
  obj <- readRDS(file.path(TRUTH_DIR, paste0(r, ".rds")))
  G <- as.matrix(obj$ground_truth_proportions)
  storage.mode(G) <- "double"
  G
}), runs)

pair_index <- unique(idx[, c("method", "seed", "run")])

message("\nProcessing ", nrow(pair_index), " paired predictions ...")

diff_list     <- vector("list", nrow(pair_index))
metric_list   <- vector("list", nrow(pair_index))
celltype_list <- vector("list", nrow(pair_index))

for (i in seq_len(nrow(pair_index))) {
  mth <- pair_index$method[i]
  sd_ <- pair_index$seed[i]
  run <- pair_index$run[i]
  G   <- truths[[run]]

  p_path <- idx$path[idx$method == mth & idx$seed == sd_ &
                     idx$run == run & idx$impl == "Python"]
  r_path <- idx$path[idx$method == mth & idx$seed == sd_ &
                     idx$run == run & idx$impl == "R"]

  lab <- paste(mth, sd_, run)
  P <- orient(read_pred(p_path[1]), G, paste("Python", lab))
  R <- orient(read_pred(r_path[1]), G, paste("R", lab))

  D <- abs(R - P)

  diff_list[[i]] <- data.frame(
    method = mth, seed = sd_, run = run,
    sample = rep(rownames(G), times = ncol(G)),
    celltype = rep(colnames(G), each = nrow(G)),
    py = as.vector(P), r = as.vector(R), absdiff = as.vector(D),
    stringsAsFactors = FALSE
  )

  mp <- metrics_vs_truth(P, G); mp$impl <- "Python"
  mr <- metrics_vs_truth(R, G); mr$impl <- "R"

  metric_list[[i]] <- cbind(method = mth, seed = sd_, run = run,
                            rbind(mp, mr), stringsAsFactors = FALSE)

  celltype_list[[i]] <- data.frame(
    method = mth, seed = sd_, run = run,
    celltype = colnames(G),
    pcc_impl = vapply(seq_len(ncol(G)),
                      function(j) stats::cor(R[, j], P[, j]), numeric(1)),
    rmse_R  = sqrt(colMeans((R - G)^2)),
    rmse_Py = sqrt(colMeans((P - G)^2)),
    pcc_R   = vapply(seq_len(ncol(G)),
                     function(j) stats::cor(R[, j], G[, j]), numeric(1)),
    pcc_Py  = vapply(seq_len(ncol(G)),
                     function(j) stats::cor(P[, j], G[, j]), numeric(1)),
    mean_absdiff = colMeans(D),
    row.names = NULL, stringsAsFactors = FALSE
  )
}

elementwise    <- do.call(rbind, diff_list)
level3_metrics <- do.call(rbind, metric_list)
per_celltype   <- do.call(rbind, celltype_list)

level2_summary <- do.call(rbind, lapply(split(elementwise, elementwise$method),
  function(d) {
    q <- stats::quantile(d$absdiff, c(0.25, 0.5, 0.75, 0.95, 1), names = FALSE)
    data.frame(
      method = d$method[1],
      n = nrow(d),
      median_absdiff = q[2],
      iqr_absdiff = q[3] - q[1],
      q25 = q[1], q75 = q[3],
      p95_absdiff = q[4],
      max_absdiff = q[5],
      mae = mean(d$absdiff),
      rmse = sqrt(mean((d$r - d$py)^2)),
      pearson = stats::cor(d$py, d$r),
      row.names = NULL, stringsAsFactors = FALSE
    )
  }))

level2_by_celltype <- do.call(rbind, lapply(
  split(elementwise, list(elementwise$method, elementwise$celltype), drop = TRUE),
  function(d) data.frame(
    method = d$method[1], celltype = d$celltype[1],
    median_absdiff = stats::median(d$absdiff),
    p95_absdiff = stats::quantile(d$absdiff, 0.95, names = FALSE),
    max_absdiff = max(d$absdiff),
    pearson = stats::cor(d$py, d$r),
    row.names = NULL, stringsAsFactors = FALSE
  )))

wide <- stats::reshape(
  level3_metrics[, c("method", "seed", "run", "impl",
                     "pcc", "rmse", "jsd", "ccc", "mae")],
  idvar = c("method", "seed", "run"), timevar = "impl", direction = "wide"
)

level3_deltas <- data.frame(
  method = wide$method, seed = wide$seed, run = wide$run,
  pcc_Py = wide$pcc.Python, pcc_R = wide$pcc.R,
  d_pcc = wide$pcc.R - wide$pcc.Python,
  rmse_Py = wide$rmse.Python, rmse_R = wide$rmse.R,
  d_rmse = wide$rmse.R - wide$rmse.Python,
  jsd_Py = wide$jsd.Python, jsd_R = wide$jsd.R,
  d_jsd = wide$jsd.R - wide$jsd.Python,
  ccc_Py = wide$ccc.Python, ccc_R = wide$ccc.R,
  d_ccc = wide$ccc.R - wide$ccc.Python,
  row.names = NULL, stringsAsFactors = FALSE
)

tost <- function(x, delta, alpha = 0.05) {
  n <- length(x); m <- mean(x); se <- stats::sd(x) / sqrt(n); df <- n - 1
  p_lower <- stats::pt((m + delta) / se, df, lower.tail = FALSE)
  p_upper <- stats::pt((m - delta) / se, df, lower.tail = TRUE)
  p <- max(p_lower, p_upper)
  ci <- m + c(-1, 1) * stats::qt(1 - alpha, df) * se
  data.frame(mean_diff = m, ci_lo = ci[1], ci_hi = ci[2],
             delta = delta, p_tost = p,
             equivalent = (ci[1] > -delta) && (ci[2] < delta),
             row.names = NULL)
}

level3_tost <- do.call(rbind, lapply(split(level3_deltas, level3_deltas$method),
  function(d) rbind(
    cbind(method = d$method[1], metric = "PCC",  tost(d$d_pcc,  DELTA_PCC)),
    cbind(method = d$method[1], metric = "RMSE", tost(d$d_rmse, DELTA_RMSE)),
    cbind(method = d$method[1], metric = "JSD",  tost(d$d_jsd,  DELTA_JSD))
  )))

l3 <- do.call(rbind, lapply(split(level3_deltas, level3_deltas$method), function(d)
  data.frame(method = d$method[1], n = nrow(d),
             pcc_Py = mean(d$pcc_Py), pcc_R = mean(d$pcc_R),
             d_pcc = mean(d$d_pcc),
             rmse_Py = mean(d$rmse_Py), rmse_R = mean(d$rmse_R),
             d_rmse = mean(d$d_rmse),
             jsd_Py = mean(d$jsd_Py), jsd_R = mean(d$jsd_R),
             d_jsd = mean(d$d_jsd),
             row.names = NULL)))

cat("\n", strrep("=", 76),
    "\nLEVEL 2  absolute prediction differences |R - Python|\n",
    strrep("=", 76), "\n", sep = "")
print(level2_summary, row.names = FALSE, digits = 3)

cat("\n", strrep("=", 76),
    "\nLEVEL 3  performance deltas (R - Python)\n",
    strrep("=", 76), "\n", sep = "")
print(l3, row.names = FALSE, digits = 4)

cat("\n", strrep("=", 76), "\nTOST equivalence\n",
    strrep("=", 76), "\n", sep = "")
print(level3_tost, row.names = FALSE, digits = 4)

# Display names from help_met.R for every table and figure; METHODS keeps the
# folder IDs used to find the files.
show_names <- function(df) {
  if (!is.null(df) && "method" %in% names(df)) df$method <- method_display_name(as.character(df$method))
  df
}
level2_summary     <- show_names(level2_summary)
level2_by_celltype <- show_names(level2_by_celltype)
l3                 <- show_names(l3)
level3_metrics     <- show_names(level3_metrics)
level3_deltas      <- show_names(level3_deltas)
level3_tost        <- show_names(level3_tost)
per_celltype       <- show_names(per_celltype)
elementwise        <- show_names(elementwise)

write.csv(level2_summary,
          file.path(OUT_DIR, paste0(OUT_NAME, "_level2_summary.csv")),
          row.names = FALSE)
write.csv(level2_by_celltype,
          file.path(OUT_DIR, paste0(OUT_NAME, "_level2_by_celltype.csv")),
          row.names = FALSE)
write.csv(l3,
          file.path(OUT_DIR, paste0(OUT_NAME, "_level3_summary.csv")),
          row.names = FALSE)
write.csv(level3_metrics,
          file.path(OUT_DIR, paste0(OUT_NAME, "_level3_metrics.csv")),
          row.names = FALSE)
write.csv(level3_deltas,
          file.path(OUT_DIR, paste0(OUT_NAME, "_level3_deltas.csv")),
          row.names = FALSE)
write.csv(level3_tost,
          file.path(OUT_DIR, paste0(OUT_NAME, "_tost.csv")),
          row.names = FALSE)
write.csv(per_celltype,
          file.path(OUT_DIR, paste0(OUT_NAME, "_per_celltype.csv")),
          row.names = FALSE)

message("\nCSV files written to ", normalizePath(OUT_DIR))

meths <- method_display_name(METHODS)
meths <- meths[meths %in% unique(elementwise$method)]

elementwise$method    <- factor(elementwise$method,    levels = meths)
level3_deltas$method  <- factor(level3_deltas$method,  levels = meths)
level3_metrics$method <- factor(level3_metrics$method, levels = meths)
level3_metrics$impl   <- factor(level3_metrics$impl,   levels = c("Python", "R"))

CEX_AX   <- 1.10
CEX_LAB  <- 1.25
CEX_BOX  <- 1.00
CEX_NAME <- 1.05
CEX_MET  <- 0.95
CEX_TAG  <- 1.35

paired_panel <- function(col, delta, xlab, show_y = TRUE) {
  s  <- split(level3_deltas[[col]], level3_deltas$method)
  m  <- vapply(s, mean, 0)
  ci <- vapply(
    s,
    function(x) {
      stats::qt(0.975, length(x) - 1) *
        stats::sd(x) / sqrt(length(x))
    },
    0
  )

  yy <- seq_along(m)
  xr <- range(c(m - ci, m + ci, -delta, delta)) * 1.15

  plot(
    m, yy,
    type = "n",
    xlim = xr,
    ylim = c(0.5, length(m) + 0.5),
    yaxt = "n",
    xlab = xlab,
    ylab = "",
    cex.axis = CEX_AX,
    cex.lab = CEX_LAB
  )

  panel_background(
    xgrid = pretty(xr, 6),
    ygrid = yy
  )

  points(
    m, yy,
    pch = 19,
    cex = 1.3,
    col = COL_LINE
  )

  if (show_y) {
    axis(
      2,
      at = yy,
      labels = names(m),
      las = 1,
      cex.axis = CEX_AX
    )
  }

  suppressWarnings(
    arrows(
      m - ci, yy,
      m + ci, yy,
      angle = 90,
      code = 3,
      length = 0.04,
      col = COL_LINE
    )
  )

  abline(v = 0, col = COL_LINE)

  abline(
    v = c(-delta, delta),
    lty = 2,
    lwd = 1.8,
    col = COL_BOUND
  )

  box(col = COL_EDGE)
}

 truth_panel <- function(metric, ylab) {
  values <- level3_metrics[[metric]]

  groups <- interaction(
    level3_metrics$impl,
    level3_metrics$method,
    drop = TRUE
  )

  fills <- rep(c(COL_PY, COL_R), length(meths))

  bs <- boxplot(values ~ groups, plot = FALSE)

  ylim <- range(c(bs$stats, bs$out), na.rm = TRUE)
  ylim <- ylim + c(-1, 1) * 0.06 * diff(ylim)

  nb <- ncol(bs$stats)

  plot(
    NA,
    xlim = c(0.4, nb + 0.6),
    ylim = ylim,
    axes = FALSE,
    xlab = "",
    ylab = ylab,
    cex.lab = CEX_LAB
  )

  at <- pretty(ylim, 6)

  panel_background(
    xgrid = seq(
      2.5,
      by = 2,
      length.out = length(meths) - 1
    ),
    ygrid = at
  )

  boxplot(
    values ~ groups,
    add = TRUE,
    axes = FALSE,
    col = fills,
    border = "white",
    medcol = "white",
    medlwd = 2.6,
    whiskcol = fills,
    whisklty = 1,
    whisklwd = 1.6,
    staplecol = fills,
    staplelwd = 1.6,
    staplewex = 0.45,
    outpch = 21,
    outbg = fills,
    outcol = "white",
    outcex = 0.7,
    boxwex = 0.68
  )

  axis(
    2,
    at = at,
    las = 1,
    cex.axis = CEX_AX,
    col = NA,
    col.ticks = COL_EDGE,
    tcl = -0.3
  )

  box(col = COL_EDGE)

  usr <- par("usr")

  text(
    x = seq(1.5, by = 2, length.out = length(meths)),
    y = usr[3] - 0.045 * diff(usr[3:4]),
    labels = meths,
    srt = 45,
    adj = 1,
    xpd = TRUE,
    cex = CEX_BOX
  )

  invisible(bs)
}

tag <- function(i) {
  mtext(LETTERS[i], side = 3, adj = 0, line = 0.6, font = 2, cex = CEX_TAG)
}

gl <- range(c(elementwise$py, elementwise$r), finite = TRUE)
left_panels <- c(1, 4)

set.seed(1)
scatter_data <- lapply(meths, function(m) {
  d <- elementwise[elementwise$method == m, ]
  full <- list(r = stats::cor(d$py, d$r), mae = mean(d$absdiff))
  if (!is.null(MAX_PTS) && nrow(d) > MAX_PTS) {
    d <- d[sample.int(nrow(d), MAX_PTS), ]
  }
  list(py = d$py, rr = d$r, stats = full)
})
names(scatter_data) <- meths

draw_figure <- function() {
  layout(rbind(
    c( 1, 1, 2, 2, 3, 3),
    c( 0, 4, 4, 5, 5, 0),
    c( 6, 6, 7, 7, 8, 8),
    c( 9, 9,10,10,11,11)
  ), heights = c(1, 1, 1.45, 1))

  par(mgp = c(2.5, 0.8, 0))

  for (k in seq_along(meths)) {
    sd_k <- scatter_data[[k]]
    on_left <- k %in% left_panels

    par(mar = c(4.4, if (on_left) 4.8 else 1.8, 3.6, 0.8))
    plot(
  sd_k$py, sd_k$rr,
  type = "n",
  xlim = gl,
  ylim = gl,
  xlab = "Python prediction",
  ylab = if (on_left) "R prediction" else "",
  yaxt = if (on_left) "s" else "n",
  cex.axis = CEX_AX,
  cex.lab = CEX_LAB
)

panel_background(
  xgrid = pretty(gl, 6),
  ygrid = pretty(gl, 6)
)

points(
  sd_k$py,
  sd_k$rr,
  pch = 16,
  cex = 0.2,
  col = grDevices::adjustcolor(COL_POINT, 0.25)
)

abline(
  0, 1,
  col = COL_LINE,
  lwd = 1.8
)

box(col = COL_EDGE)

    mtext(LETTERS[k], side = 3, adj = 0, line = 1.7, font = 2, cex = CEX_TAG)
    mtext(as.character(meths[k]), side = 3, adj = 0, line = 1.7,
          at = gl[1] + 0.09 * diff(gl), font = 2, cex = CEX_NAME)
    mtext(sprintf("r = %.3f   MAE = %.3f",
                  sd_k$stats$r, sd_k$stats$mae),
          side = 3, adj = 0, line = 0.4, cex = CEX_MET)
  }

  par(mar = c(8.5, 5.0, 2.8, 0.8), mgp = c(3.0, 0.7, 0))

  truth_panel("pcc",  "PCC vs truth");  tag(6)
  truth_panel("rmse", "RMSE vs truth"); tag(7)
  truth_panel("jsd",  "JSD vs truth");  tag(8)

  par(mgp = c(2.5, 0.8, 0))

  par(mar = c(4.4, 8.5, 2.6, 0.8))
  paired_panel("d_pcc", DELTA_PCC, "PCC(R) - PCC(Python)", show_y = TRUE)
  tag(9)

  par(mar = c(4.4, 1.8, 2.6, 0.8))
  paired_panel("d_rmse", DELTA_RMSE, "RMSE(R) - RMSE(Python)", show_y = FALSE)
  tag(10)

  paired_panel("d_jsd", DELTA_JSD, "JSD(R) - JSD(Python)", show_y = FALSE)
  tag(11)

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

if (requireNamespace("ragg", quietly = TRUE)) {
  ragg::agg_png(file.path(OUT_DIR, paste0(OUT_NAME, ".png")),
                width = FIG_W, height = FIG_H, units = "in", res = FIG_DPI)
  draw_figure()
  dev.off()
} else {
  message("Package 'ragg' not installed; PNG not written.")
}

message("Figures written to ", normalizePath(OUT_DIR))

draw_figure()

message("\nData frames created:")
message("  elementwise")
message("  level2_summary")
message("  level2_by_celltype")
message("  per_celltype")
message("  level3_metrics")
message("  level3_deltas")
message("  level3_tost")