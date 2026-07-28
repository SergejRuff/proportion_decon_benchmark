## ===========================================================================
## Level 2 (prediction concordance) and Level 3 (task-performance equivalence)
## R vs Python implementations, 5 methods x 10 datasets x 10 seeds
## ===========================================================================

ROOT <- "/home/sergej/Schreibtisch/program/proportion_decon_benchmark/methods_r/output/cov_seed"
PY_ROOT <- file.path(ROOT, "python")
R_ROOT  <- file.path(ROOT, "r_impl")

TRUTH_DIR <- paste0(
  "/home/sergej/Schreibtisch/program/10_compare_deconvolution_methods/",
  "analysis/data_derived/covid_immune_atlas/pseudo_bulk_all"
)

METHODS <- c("scaden", "tape_overall", "tape_persample", "dissect", "omicstweezer")

## Smallest difference considered capable of changing scientific
## interpretation. Prespecify this before inspecting any R-vs-Python result.
DELTA_PCC  <- 0.01
DELTA_RMSE <- 0.01
DELTA_JSD  <- 0.01

## ---------------------------------------------------------------------------
## Readers
## ---------------------------------------------------------------------------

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

## ---------------------------------------------------------------------------
## Metrics
## ---------------------------------------------------------------------------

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

metrics_vs_truth <- function(M, G) {
  data.frame(
    pcc  = stats::cor(as.vector(M), as.vector(G)),
    ccc  = ccc(as.vector(M), as.vector(G)),
    rmse = sqrt(mean((M - G)^2)),
    mae  = mean(abs(M - G)),
    jsd  = mean(jsd_rows(M, G)),
    stringsAsFactors = FALSE
  )
}

## ---------------------------------------------------------------------------
## File index
## ---------------------------------------------------------------------------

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

## keep only (method, seed, run) present in both implementations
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

## ---------------------------------------------------------------------------
## Ground truth
## ---------------------------------------------------------------------------

truths <- setNames(lapply(runs, function(r) {
  obj <- readRDS(file.path(TRUTH_DIR, paste0(r, ".rds")))
  G <- as.matrix(obj$ground_truth_proportions)
  storage.mode(G) <- "double"
  G
}), runs)

## ---------------------------------------------------------------------------
## Main loop: paired predictions
## ---------------------------------------------------------------------------

pair_index <- unique(idx[, c("method", "seed", "run")])

message("\nProcessing ", nrow(pair_index), " paired predictions ...")

diff_list    <- vector("list", nrow(pair_index))
metric_list  <- vector("list", nrow(pair_index))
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

  ## ---- Level 2: elementwise absolute difference --------------------------
  D <- abs(R - P)

  diff_list[[i]] <- data.frame(
    method = mth, seed = sd_, run = run,
    sample = rep(rownames(G), times = ncol(G)),
    celltype = rep(colnames(G), each = nrow(G)),
    py = as.vector(P), r = as.vector(R), absdiff = as.vector(D),
    stringsAsFactors = FALSE
  )

  ## ---- Level 3: performance against truth --------------------------------
  mp <- metrics_vs_truth(P, G); mp$impl <- "Python"
  mr <- metrics_vs_truth(R, G); mr$impl <- "R"

  metric_list[[i]] <- cbind(method = mth, seed = sd_, run = run,
                            rbind(mp, mr), stringsAsFactors = FALSE)

  ## ---- per cell type -----------------------------------------------------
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

## ---------------------------------------------------------------------------
## LEVEL 2 SUMMARIES
## ---------------------------------------------------------------------------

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

## ---------------------------------------------------------------------------
## LEVEL 3: paired deltas and TOST
## ---------------------------------------------------------------------------

wide <- stats::reshape(
  level3_metrics[, c("method", "seed", "run", "impl", "pcc", "rmse", "jsd", "ccc", "mae")],
  idvar = c("method", "seed", "run"), timevar = "impl", direction = "wide"
)

level3_deltas <- data.frame(
  method = wide$method, seed = wide$seed, run = wide$run,
  pcc_Py = wide$pcc.Python, pcc_R = wide$pcc.R, d_pcc = wide$pcc.R - wide$pcc.Python,
  rmse_Py = wide$rmse.Python, rmse_R = wide$rmse.R, d_rmse = wide$rmse.R - wide$rmse.Python,
  jsd_Py = wide$jsd.Python, jsd_R = wide$jsd.R, d_jsd = wide$jsd.R - wide$jsd.Python,
  ccc_Py = wide$ccc.Python, ccc_R = wide$ccc.R, d_ccc = wide$ccc.R - wide$ccc.Python,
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

## ---------------------------------------------------------------------------
## Console output
## ---------------------------------------------------------------------------

cat("\n", strrep("=", 76), "\nLEVEL 2  absolute prediction differences |R - Python|\n",
    strrep("=", 76), "\n", sep = "")
print(level2_summary, row.names = FALSE, digits = 3)

cat("\n", strrep("=", 76), "\nLEVEL 3  performance deltas (R - Python), mean over 100 dataset x seed\n",
    strrep("=", 76), "\n", sep = "")
l3 <- do.call(rbind, lapply(split(level3_deltas, level3_deltas$method), function(d)
  data.frame(method = d$method[1], n = nrow(d),
             pcc_Py = mean(d$pcc_Py), pcc_R = mean(d$pcc_R), d_pcc = mean(d$d_pcc),
             rmse_Py = mean(d$rmse_Py), rmse_R = mean(d$rmse_R), d_rmse = mean(d$d_rmse),
             jsd_Py = mean(d$jsd_Py), jsd_R = mean(d$jsd_R), d_jsd = mean(d$d_jsd),
             row.names = NULL)))
print(l3, row.names = FALSE, digits = 4)

cat("\n", strrep("=", 76), "\nTOST equivalence (bounds prespecified above)\n",
    strrep("=", 76), "\n", sep = "")
print(level3_tost, row.names = FALSE, digits = 4)

## ---------------------------------------------------------------------------
## FIGURE 1 (Level 2): scatter per method + pooled boxplot
## ---------------------------------------------------------------------------

meths <- unique(elementwise$method)
np <- length(meths) + 1
nc <- ceiling(sqrt(np)); nr <- ceiling(np / nc)

op <- par(mfrow = c(nr, nc), mar = c(4, 4, 2.5, 1), mgp = c(2.3, 0.8, 0))

for (k in seq_along(meths)) {
  d <- elementwise[elementwise$method == meths[k], ]
  lim <- range(c(d$py, d$r), finite = TRUE)
  plot(d$py, d$r, pch = 16, cex = 0.25,
       col = grDevices::adjustcolor("steelblue", 0.25),
       xlim = lim, ylim = lim, asp = 1,
       xlab = "Python prediction", ylab = "R prediction")
  abline(0, 1, col = "red", lwd = 1.4)
  legend("topleft", bty = "n", cex = 0.8,
         legend = c(meths[k],
                    sprintf("r = %.4f", stats::cor(d$py, d$r)),
                    sprintf("MAE = %.4f", mean(d$absdiff)),
                    sprintf("RMSE = %.4f", sqrt(mean((d$r - d$py)^2)))))
  mtext(LETTERS[k], side = 3, adj = 0, line = 0.8, font = 2, cex = 1.1)
}

boxplot(absdiff ~ method, elementwise, las = 2, cex.axis = 0.7,
        col = "steelblue", outline = FALSE,
        xlab = "", ylab = "|R - Python|")
mtext(LETTERS[length(meths) + 1], side = 3, adj = 0, line = 0.8, font = 2, cex = 1.1)

par(op)

## ---------------------------------------------------------------------------
## FIGURE 2 (Level 3): paired difference plots
## ---------------------------------------------------------------------------

paired_panel <- function(col, delta, xlab) {
  s <- split(level3_deltas[[col]], level3_deltas$method)
  m  <- vapply(s, mean, 0)
  ci <- vapply(s, function(x)
    stats::qt(0.975, length(x) - 1) * stats::sd(x) / sqrt(length(x)), 0)

  yy <- seq_along(m)
  xr <- range(c(m - ci, m + ci, -delta, delta)) * 1.15

  plot(m, yy, pch = 19, xlim = xr, ylim = c(0.5, length(m) + 0.5),
       yaxt = "n", xlab = xlab, ylab = "")
  axis(2, at = yy, labels = names(m), las = 1, cex.axis = 0.8)
  arrows(m - ci, yy, m + ci, yy, angle = 90, code = 3, length = 0.04)
  abline(v = 0, lty = 1)
  abline(v = c(-delta, delta), lty = 2, col = "red")
}

op <- par(mfrow = c(2, 2), mar = c(4, 9, 2.5, 1), mgp = c(2.3, 0.8, 0))

paired_panel("d_pcc",  DELTA_PCC,  "PCC(R) - PCC(Python)")
mtext("A", side = 3, adj = 0, line = 0.8, font = 2, cex = 1.1)

paired_panel("d_rmse", DELTA_RMSE, "RMSE(R) - RMSE(Python)")
mtext("B", side = 3, adj = 0, line = 0.8, font = 2, cex = 1.1)

paired_panel("d_jsd",  DELTA_JSD,  "JSD(R) - JSD(Python)")
mtext("C", side = 3, adj = 0, line = 0.8, font = 2, cex = 1.1)

par(mar = c(8, 4, 2.5, 1))
boxplot(pcc ~ impl + method, level3_metrics, las = 2, cex.axis = 0.6,
        col = c("grey80", "steelblue"), xlab = "", ylab = "PCC vs truth")
mtext("D", side = 3, adj = 0, line = 0.8, font = 2, cex = 1.1)

par(op)

## ---------------------------------------------------------------------------
## Objects left in the workspace
## ---------------------------------------------------------------------------

message("\nData frames created:")
message("  elementwise        : sample x celltype x dataset x seed x method predictions and |diff|")
message("  level2_summary     : median / IQR / p95 / max |diff| per method")
message("  level2_by_celltype : same, split by cell type")
message("  per_celltype       : per-cell-type PCC and RMSE, both implementations")
message("  level3_metrics     : PCC / CCC / RMSE / MAE / JSD vs truth, long format")
message("  level3_deltas      : paired R - Python deltas per method x dataset x seed")
message("  level3_tost        : TOST equivalence result per method x metric")