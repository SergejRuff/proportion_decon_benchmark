# Method display names (QUASAR, DISSECT, TAPE (overall), ...) shared with all other figures
source("/home/sergej/Schreibtisch/program/proportion_decon_benchmark/calculate_metrics/help_met.R")

ROOT <- "/home/sergej/Schreibtisch/program/proportion_decon_benchmark/methods_r/output/cov_seed"
PY_ROOT <- file.path(ROOT, "python")
R_ROOT  <- file.path(ROOT, "r_impl")

TRUTH_DIR <- paste0(
  "/home/sergej/Schreibtisch/program/10_compare_deconvolution_methods/",
  "analysis/data_derived/covid_immune_atlas/pseudo_bulk_all"
)

OUT_DIR  <- "calculate_metrics/output"
OUT_NAME <- "r_python_seed_var_plot"

FIG_W   <- 12
FIG_H   <- 7
FIG_DPI <- 300

METHODS <- c("scaden", "tape_overall", "tape_persample", "dissect", "omicstweezer")

EPS <- 1e-6

COL_PY    <- "#BBBBBB"
COL_R     <- "#E69F00"
COL_CROSS <- "#0072B2"
COL_A     <- "#9E7BB5"
COL_GRID  <- "#E4E4E4"
COL_EDGE  <- "#404040"
COL_REF   <- "#E69F00"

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

  stop("Could not extract a proportion matrix from ", path)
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
  stop("Dimnames do not match truth for ", label)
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
      method = method, impl = impl, seed = basename(sd),
      run = run_key(files), path = files, stringsAsFactors = FALSE
    )
  }))
}

row_medians <- function(M) {
  if (requireNamespace("matrixStats", quietly = TRUE)) {
    matrixStats::rowMedians(M)
  } else {
    apply(M, 1, stats::median)
  }
}

within_pairs <- function(M) {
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

idx <- do.call(rbind, lapply(METHODS, function(m) {
  rbind(index_impl(PY_ROOT, m, "Python"), index_impl(R_ROOT, m, "R"))
}))

if (is.null(idx) || nrow(idx) == 0L) stop("No prediction files found.")

message("Files per method and implementation:")
print(table(idx$method, idx$impl))

runs <- unique(idx$run)
runs <- runs[order(as.integer(sub(".*_", "", runs)))]

truths <- setNames(lapply(runs, function(r) {
  obj <- readRDS(file.path(TRUTH_DIR, paste0(r, ".rds")))
  G <- as.matrix(obj$ground_truth_proportions)
  storage.mode(G) <- "double"
  G
}), runs)

q_list <- list()

for (mth in METHODS) {
  sub_m <- idx[idx$method == mth, , drop = FALSE]
  if (nrow(sub_m) == 0L) next

  py_seeds <- sort(unique(sub_m$seed[sub_m$impl == "Python"]))
  r_seeds  <- sort(unique(sub_m$seed[sub_m$impl == "R"]))

  message("\n", mth, ": ", length(py_seeds), " Python seeds, ",
          length(r_seeds), " R seeds")

  if (length(py_seeds) < 2L || length(r_seeds) < 2L) {
    message("  skipped, need at least 2 seeds per implementation")
    next
  }

  for (run in runs) {
    G <- truths[[run]]
    n_cells <- length(G)

    pf <- vapply(py_seeds, function(s) {
      p <- sub_m$path[sub_m$impl == "Python" & sub_m$seed == s & sub_m$run == run]
      if (length(p) == 0L) NA_character_ else p[1]
    }, character(1))

    rf <- vapply(r_seeds, function(s) {
      p <- sub_m$path[sub_m$impl == "R" & sub_m$seed == s & sub_m$run == run]
      if (length(p) == 0L) NA_character_ else p[1]
    }, character(1))

    if (anyNA(pf) || anyNA(rf)) {
      message("  ", run, ": incomplete seed coverage, skipped")
      next
    }

    PY <- vapply(pf, function(f)
      as.vector(orient(read_pred(f), G, f)), numeric(n_cells))
    RR <- vapply(rf, function(f)
      as.vector(orient(read_pred(f), G, f)), numeric(n_cells))

    d_py    <- within_pairs(PY)
    d_r     <- within_pairs(RR)
    d_cross <- cross_pairs(RR, PY)

    q_list[[length(q_list) + 1L]] <- data.frame(
      method = mth, run = run,
      sample = rep(rownames(G), times = ncol(G)),
      celltype = rep(colnames(G), each = nrow(G)),
      truth = as.vector(G),
      py_mean = rowMeans(PY),
      r_mean = rowMeans(RR),
      d_py = d_py,
      d_r = d_r,
      d_cross = d_cross,
      q_py = d_cross / (d_py + EPS),
      q_r = d_cross / (d_r + EPS),
      ratio_r_py = d_r / (d_py + EPS),
      row.names = NULL, stringsAsFactors = FALSE
    )
  }
}

qtab <- do.call(rbind, q_list)

if (is.null(qtab) || nrow(qtab) == 0L) stop("No paired cells assembled.")

# Display names from help_met.R (TAPE (overall), DISSECT, ...) for every table
# and figure; METHODS keeps the folder IDs used to find the files.
display_levels <- method_display_name(METHODS[METHODS %in% qtab$method])
qtab$method <- factor(method_display_name(qtab$method), levels = display_levels)

meths <- levels(qtab$method)

q_summary <- do.call(rbind, lapply(split(qtab, qtab$method), function(d) {
  data.frame(
    method = d$method[1],
    n_cells = nrow(d),
    median_d_py = stats::median(d$d_py),
    median_d_r = stats::median(d$d_r),
    median_d_cross = stats::median(d$d_cross),
    median_Q = stats::median(d$q_py),
    q25_Q = stats::quantile(d$q_py, 0.25, names = FALSE),
    q75_Q = stats::quantile(d$q_py, 0.75, names = FALSE),
    p95_Q = stats::quantile(d$q_py, 0.95, names = FALSE),
    frac_Q_lt_1 = mean(d$q_py < 1),
    frac_Q_gt_2 = mean(d$q_py > 2),
    median_ratio_r_py = stats::median(d$ratio_r_py),
    row.names = NULL, stringsAsFactors = FALSE
  )
}))

q_by_celltype <- do.call(rbind, lapply(
  split(qtab, list(qtab$method, qtab$celltype), drop = TRUE),
  function(d) data.frame(
    method = d$method[1], celltype = d$celltype[1],
    median_d_py = stats::median(d$d_py),
    median_d_r = stats::median(d$d_r),
    median_d_cross = stats::median(d$d_cross),
    median_Q = stats::median(d$q_py),
    frac_Q_lt_1 = mean(d$q_py < 1),
    row.names = NULL, stringsAsFactors = FALSE
  )))

q_by_run <- do.call(rbind, lapply(
  split(qtab, list(qtab$method, qtab$run), drop = TRUE),
  function(d) data.frame(
    method = d$method[1], run = d$run[1],
    median_Q = stats::median(d$q_py),
    frac_Q_lt_1 = mean(d$q_py < 1),
    row.names = NULL, stringsAsFactors = FALSE
  )))

cat("\n", strrep("=", 84),
    "\nPAIRWISE SEED VARIABILITY vs CROSS-LANGUAGE DIFFERENCE\n",
    "  d_py    median |Py_i - Py_j| over seed pairs\n",
    "  d_r     median |R_i - R_j| over seed pairs\n",
    "  d_cross median |R_i - Py_j| over all cross pairs\n",
    "  Q       d_cross / d_py\n",
    strrep("=", 84), "\n", sep = "")
print(q_summary, row.names = FALSE, digits = 3)

cat("\n", strrep("-", 84), "\nQ by cell type\n", strrep("-", 84), "\n", sep = "")
print(q_by_celltype[order(q_by_celltype$method, -q_by_celltype$median_Q), ],
      row.names = FALSE, digits = 3)

write.csv(q_summary,
          file.path(OUT_DIR, paste0(OUT_NAME, "_summary.csv")),
          row.names = FALSE)
write.csv(q_by_celltype,
          file.path(OUT_DIR, paste0(OUT_NAME, "_by_celltype.csv")),
          row.names = FALSE)
write.csv(q_by_run,
          file.path(OUT_DIR, paste0(OUT_NAME, "_by_run.csv")),
          row.names = FALSE)
write.csv(qtab,
          file.path(OUT_DIR, paste0(OUT_NAME, "_per_cell.csv")),
          row.names = FALSE)

message("\nCSV files written to ", normalizePath(OUT_DIR))

CEX_AX   <- 1.05
CEX_LAB  <- 1.20
CEX_XLAB <- 1.15
CEX_TAG  <- 1.30

tag <- function(i) {
  mtext(LETTERS[i], side = 3, adj = 0, line = 0.6, font = 2, cex = CEX_TAG)
}

rot_labels <- function(at, labels, cex) {
  usr <- par("usr")
  text(x = at, y = usr[3] - 0.045 * diff(usr[3:4]),
       labels = labels, srt = 45, adj = 1, xpd = TRUE, cex = cex)
}

styled_box <- function(values, groups, fills, ylab, ref = NULL,
                       boxwex = 0.62, vsep = NULL) {
  bs <- boxplot(values ~ groups, plot = FALSE)
  ylim <- range(bs$stats, na.rm = TRUE)
  ylim <- ylim + c(-1, 1) * 0.06 * diff(ylim)
  nb <- ncol(bs$stats)

  plot(NA, xlim = c(0.4, nb + 0.6), ylim = ylim,
       axes = FALSE, xlab = "", ylab = ylab, cex.lab = CEX_LAB)

  at <- pretty(ylim, 6)
  abline(h = at, col = COL_GRID, lwd = 1.1)

  if (!is.null(vsep)) {
    abline(v = vsep, col = COL_GRID, lwd = 1.4)
  }

  boxplot(values ~ groups, add = TRUE, axes = FALSE,
          col = fills, border = "white", medcol = "white", medlwd = 2.6,
          whiskcol = fills, whisklty = 1, whisklwd = 1.6,
          staplecol = fills, staplelwd = 1.6, staplewex = 0.45,
          boxwex = boxwex, outline = FALSE)

  if (!is.null(ref)) {
    abline(h = ref, col = COL_REF, lwd = 3.5, lty = 2)
  }

  axis(2, at = at, las = 1, cex.axis = CEX_AX,
       col = NA, col.ticks = COL_EDGE, tcl = -0.3)
  box(col = COL_EDGE)
  invisible(bs)
}

dl <- rbind(
  data.frame(method = qtab$method, kind = "Py-Py", d = qtab$d_py),
  data.frame(method = qtab$method, kind = "R-R",   d = qtab$d_r),
  data.frame(method = qtab$method, kind = "R-Py",  d = qtab$d_cross)
)
dl$kind <- factor(dl$kind, levels = c("Py-Py", "R-R", "R-Py"))

draw_figure <- function() {
  layout(rbind(c(1, 2)), widths = c(1, 1.6))
  par(mgp = c(3.0, 0.7, 0), mar = c(9.5, 5.2, 2.8, 1.0))

  styled_box(log10(pmax(qtab$q_py, 1e-3)), qtab$method,
             fills = COL_A,
             ylab = expression(log[10] * "(Q)"),
             ref = 0)
  rot_labels(seq_along(meths), meths, CEX_XLAB)
  tag(1)

  styled_box(dl$d, interaction(dl$kind, dl$method, drop = TRUE),
             fills = rep(c(COL_PY, COL_R, COL_CROSS), length(meths)),
             ylab = "median pairwise |difference|",
             boxwex = 0.68,
             vsep = seq(3.5, by = 3, length.out = length(meths) - 1))
  rot_labels(seq(2, by = 3, length.out = length(meths)), meths, CEX_XLAB)
  legend("topleft", c("Py-Py", "R-R", "R-Py"),
         fill = c(COL_PY, COL_R, COL_CROSS), border = NA,
         bty = "n", cex = 1.0)
  tag(2)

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

message("Figures written to ", normalizePath(OUT_DIR))

draw_figure()

message("\nData frames created:")
message("  qtab          : per method x run x sample x celltype, d_py / d_r / d_cross / Q")
message("  q_summary     : per method")
message("  q_by_celltype : per method x cell type")
message("  q_by_run      : per method x dataset")