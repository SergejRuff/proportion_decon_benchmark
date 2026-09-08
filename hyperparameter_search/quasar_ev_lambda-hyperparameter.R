#!/usr/bin/env Rscript

rm(list = ls())
options(stringsAsFactors = FALSE)

suppressPackageStartupMessages({
  library(Matrix)
  library(ggplot2)
})

PROJ <- "/mnt/ceph-hdd/cold/nhr_ni_starter_26854/bulk_deconvolution"

quasar <- list.files(
  file.path(PROJ, "code/quasar_method/quasar_workflow/R"),
  full.names = TRUE
)
invisible(lapply(quasar, source))

source(paste0(PROJ,"/code/quasar_method/quasar_workflow/data-raw/try_new_methods/04_09_quasar_refactor_shapley.R"))

for (fn in c("quasar_train", "quasar_predict", "normalize_bulks", "quasar_prop_metrics")) {
  if (!exists(fn, mode = "function"))
    stop("The sourced QUASAR workflow does not define `", fn, "()`.")
}

set.seed(0)

DATA_DIR <- file.path(PROJ, "data/data_derived/dengue/train_test_split")
OUT_BASE <- file.path(PROJ, "output/quasar_ev_lambda")

RES_DIR  <- file.path(OUT_BASE, "results")
TSV_DIR  <- file.path(OUT_BASE, "tables")
PLOT_DIR <- file.path(OUT_BASE, "plots")
LOG_DIR  <- file.path(OUT_BASE, "logs")
for (d in c(OUT_BASE, RES_DIR, TSV_DIR, PLOT_DIR, LOG_DIR))
  dir.create(d, recursive = TRUE, showWarnings = FALSE)

LAMBDAS <- c(seq(0, 10, by = 0.5), 12, 15)

CI_LEVEL       <- 0.95
COVERAGE_TOL   <- 0.01
EVAL_N_SAMPLES <- 300L
EVAL_N_SIM     <- 2000L
EVAL_SEED      <- 99L
TRAIN_SEED     <- 1L
LEVELS         <- seq(0, 1, by = 0.01)
RARE_QUANTILE  <- 1/3
OVERWRITE      <- FALSE


log_msg <- function(fmt, ...) {
  message("[", format(Sys.time(), "%H:%M:%S"), "] ", sprintf(fmt, ...))
}

find_dir <- function(base, candidates) {
  for (cnd in candidates) {
    p <- file.path(base, cnd)
    if (dir.exists(p) && length(list.files(p, pattern = "\\.rds$", ignore.case = TRUE)))
      return(p)
  }
  hits <- list.dirs(base, recursive = TRUE)
  hits <- hits[basename(hits) %in% basename(candidates)]
  hits <- hits[vapply(hits, function(p)
    length(list.files(p, pattern = "\\.rds$", ignore.case = TRUE)) > 0, logical(1))]
  if (length(hits)) return(hits[1])
  stop("Could not locate any of: ", paste(candidates, collapse = ", "), " under ", base)
}

get_slot <- function(obj, candidates) {
  hit <- intersect(candidates, names(obj))
  if (length(hit)) obj[[hit[1]]] else NULL
}

as_bulk <- function(x, label) {
  e <- get_slot(x, c("bulk_expression_profiles", "bulk", "expression"))
  g <- get_slot(x, c("ground_truth_proportions", "gt_prop", "gt", "proportions"))
  if (is.null(e) || is.null(g))
    stop(label, ": needs bulk_expression_profiles and ground_truth_proportions")
  e <- as.matrix(e); g <- as.matrix(g)
  if (nrow(g) != ncol(e) && ncol(g) == ncol(e)) g <- t(g)
  if (nrow(g) != ncol(e)) stop(label, ": sample counts differ")
  if (is.null(colnames(e))) colnames(e) <- paste0(label, "_s", seq_len(ncol(e)))
  rownames(g) <- colnames(e)
  m <- rowSums(g)
  if (any(m <= 0)) stop(label, ": zero-mass composition")
  list(expr = e, gt = g / m)
}

subsample_stratified <- function(gt, n_keep, seed) {
  N <- nrow(gt)
  if (N <= n_keep) return(seq_len(N))
  set.seed(seed)
  strat <- max.col(gt, ties.method = "first")
  idx <- unlist(lapply(split(seq_len(N), strat), function(ii) {
    k <- max(1L, round(n_keep * length(ii) / N))
    if (length(ii) <= k) ii else sample(ii, k)
  }), use.names = FALSE)
  if (length(idx) > n_keep) idx <- sample(idx, n_keep)
  sort(idx)
}

coverage_at <- function(lo, hi, gt) {
  ok  <- is.finite(lo) & is.finite(hi) & is.finite(gt)
  ins <- gt >= lo & gt <= hi
  ins[!ok] <- FALSE
  list(overall = mean(ins), by_ct = colMeans(ins))
}

picp_curve_gaussian <- function(mean_m, sd_m, gt_m, levels) {
  tstat <- abs(gt_m - mean_m) / sd_m
  r <- 2 * stats::pnorm(tstat) - 1
  zero <- !is.na(sd_m) & sd_m == 0
  r[which(zero & gt_m == mean_m)] <- 0
  r[which(zero & gt_m != mean_m)] <- 1
  r[!is.finite(r)] <- Inf
  vapply(levels, function(cl) mean(r <= cl), numeric(1))
}

mace_from_curve <- function(picp, levels) mean(abs(picp - levels))

miscal_area <- function(picp, levels) {
  err <- abs(picp - levels)
  sum(diff(levels) * (utils::head(err, -1) + utils::tail(err, -1)) / 2)
}


load_panel <- function() {
  train_dir <- find_dir(DATA_DIR, c("train", "pseudobulk/train"))
  test_dir  <- find_dir(DATA_DIR, c("test", "pseudobulk/test"))
  log_msg("train dir: %s", train_dir)
  log_msg("test  dir: %s", test_dir)

  tf <- list.files(train_dir, pattern = "\\.rds$", ignore.case = TRUE, full.names = TRUE)
  if (!length(tf)) stop("No training RDS in ", train_dir)
  log_msg("training file: %s", basename(tf[1]))
  train <- as_bulk(readRDS(tf[1]), "train")
  log_msg("train: %d genes x %d samples, %d cell types",
          nrow(train$expr), ncol(train$expr), ncol(train$gt))

  files <- sort(list.files(test_dir, pattern = "\\.rds$", ignore.case = TRUE,
                           full.names = TRUE))
  if (!length(files)) stop("No test RDS in ", test_dir)
  log_msg("test sets: %d", length(files))

  panel <- lapply(seq_along(files), function(i) {
    nm <- tools::file_path_sans_ext(basename(files[i]))
    b  <- as_bulk(readRDS(files[i]), nm)
    idx <- subsample_stratified(b$gt, EVAL_N_SAMPLES, EVAL_SEED + i)
    out <- list(name = nm,
                expr = b$expr[, idx, drop = FALSE],
                gt   = b$gt[idx, , drop = FALSE])
    rm(b); gc(verbose = FALSE)
    out
  })
  names(panel) <- vapply(panel, function(p) p$name, character(1))
  list(train = train, panel = panel)
}

build_space <- function(dat) {
  train <- dat$train
  panel <- dat$panel
  cts   <- colnames(train$gt)

  shared <- Reduce(intersect, c(list(rownames(train$expr)),
                                lapply(panel, function(p) rownames(p$expr))))
  if (length(shared) < 2L) stop("Fewer than two genes shared between train and test")
  log_msg("shared genes: %d", length(shared))

  pooled <- do.call(cbind, lapply(panel, function(p) p$expr[shared, , drop = FALSE]))
  norm <- normalize_bulks(train$expr[shared, , drop = FALSE], pooled)
  rm(pooled); gc(verbose = FALSE)
  log_msg("genes after variance filtering: %d", length(norm$genes))

  offs <- cumsum(c(0L, vapply(panel, function(p) ncol(p$expr), integer(1))))
  test_norm <- lapply(seq_along(panel), function(i)
    norm$target_norm[, (offs[i] + 1L):offs[i + 1L], drop = FALSE])
  names(test_norm) <- names(panel)

  for (i in seq_along(panel)) {
    g <- panel[[i]]$gt
    miss <- setdiff(cts, colnames(g))
    if (length(miss))
      stop("Test set ", names(panel)[i], " missing cell type(s): ",
           paste(miss, collapse = ", "))
    panel[[i]]$gt <- g[, cts, drop = FALSE]
    panel[[i]]$expr <- NULL
  }
  gc(verbose = FALSE)

  list(pseudobulk_norm = norm$pseudobulk_norm, ground_truth = train$gt,
       test_norm = test_norm, panel = panel, celltypes = cts, genes = norm$genes)
}


evaluate_one <- function(pred, gt, label, lambda) {
  s <- rownames(gt); k <- colnames(gt)
  P <- pred$cell_proportions[s, k, drop = FALSE]

  pm <- suppressMessages(quasar_prop_metrics(P, gt))

  vpi <- pred$model_variance[s, k, drop = FALSE] +
         pred$dirichlet_variance[s, k, drop = FALSE]
  vci <- pred$model_variance[s, k, drop = FALSE]

  cur_pi <- picp_curve_gaussian(P, sqrt(pmax(vpi, 0)), gt, LEVELS)
  cur_ci <- picp_curve_gaussian(P, sqrt(pmax(vci, 0)), gt, LEVELS)

  cov_pi <- coverage_at(pred$pi_lower[s, k, drop = FALSE],
                        pred$pi_upper[s, k, drop = FALSE], gt)
  cov_ci <- coverage_at(pred$ci_lower[s, k, drop = FALSE],
                        pred$ci_upper[s, k, drop = FALSE], gt)

  ab   <- colMeans(gt)
  rare <- names(ab)[ab <= stats::quantile(ab, RARE_QUANTILE)]
  err  <- P - gt

  row <- data.frame(
    reg_lambda   = lambda,
    dataset      = label,
    n            = nrow(gt),
    rmse         = sqrt(mean(err^2)),
    mae          = mean(abs(err)),
    rmse_mean_ct = mean(pm$cell_type_rmse),
    pearson      = mean(pm$pearson_celltype_cor),
    spearman     = mean(pm$spearman_celltype_cor),
    nmae         = mean(pm$cell_type_nmae),
    jsd_sample   = mean(pm$per_sample_jsd),
    rmse_rare    = sqrt(mean(err[, rare, drop = FALSE]^2)),
    pearson_rare = mean(pm$pearson_celltype_cor[rare]),
    picp_pi      = cov_pi$overall,
    picp_ci      = cov_ci$overall,
    picp_pi_rare = mean(cov_pi$by_ct[rare]),
    pi_width     = mean(pred$pi_upper[s, k] - pred$pi_lower[s, k], na.rm = TRUE),
    ci_width     = mean(pred$ci_upper[s, k] - pred$ci_lower[s, k], na.rm = TRUE),
    mean_a0      = mean(vapply(pred$a0_per_member, mean, numeric(1))),
    MACE_pi      = mace_from_curve(cur_pi, LEVELS),
    MACE_ci      = mace_from_curve(cur_ci, LEVELS),
    area_pi      = miscal_area(cur_pi, LEVELS),
    stringsAsFactors = FALSE)

  by_ct <- data.frame(
    reg_lambda = lambda, dataset = label, cell_type = k,
    abundance  = as.numeric(ab),
    rmse       = as.numeric(pm$cell_type_rmse[k]),
    nmae       = as.numeric(pm$cell_type_nmae[k]),
    pearson    = as.numeric(pm$pearson_celltype_cor[k]),
    spearman   = as.numeric(pm$spearman_celltype_cor[k]),
    jsd        = as.numeric(pm$per_celltype_jsd[k]),
    picp_pi    = as.numeric(cov_pi$by_ct[k]),
    picp_ci    = as.numeric(cov_ci$by_ct[k]),
    rare       = k %in% rare,
    stringsAsFactors = FALSE, row.names = NULL)

  curve <- data.frame(
    reg_lambda = lambda, dataset = label,
    level      = rep(LEVELS, 2),
    picp       = c(cur_pi, cur_ci),
    interval   = rep(c("PI", "CI"), each = length(LEVELS)),
    stringsAsFactors = FALSE)

  list(row = row, by_ct = by_ct, curve = curve)
}


run_lambda <- function(lambda, idx) {

  tag <- sprintf("lambda_%05.2f", lambda)
  out_file <- file.path(RES_DIR, paste0(tag, ".rds"))

  if (file.exists(out_file) && !isTRUE(OVERWRITE)) {
    log_msg("%s already done, skipping", tag)
    return(invisible(NULL))
  }

  log_msg("=== reg_lambda = %g  (task %d) ===", lambda, idx)

  dat   <- load_panel()
  space <- build_space(dat)
  rm(dat); gc(verbose = FALSE)

  t0 <- Sys.time()
  model <- quasar_train(
    pseudobulk   = space$pseudobulk_norm,
    ground_truth = space$ground_truth,
    reg_lambda   = lambda,
    ci           = CI_LEVEL,
    n_sim        = EVAL_N_SIM,
    seed         = TRAIN_SEED,
    verbose      = 1,
    keep_training_data = FALSE)
  log_msg("training done in %s", format(Sys.time() - t0))

  rows <- ctl <- curves <- list()

  for (i in seq_along(space$panel)) {
    nm <- space$panel[[i]]$name
    pred <- quasar_predict(model, space$test_norm[[i]], uncertainty = TRUE,
                           ci = CI_LEVEL, n_sim = EVAL_N_SIM, verbose = 0)
    ev <- evaluate_one(pred, space$panel[[i]]$gt, nm, lambda)
    rows[[i]]   <- ev$row
    ctl[[i]]    <- ev$by_ct
    curves[[i]] <- ev$curve
    log_msg("  %-26s rmse %.4f  pearson %.3f  picp_pi %.3f",
            nm, ev$row$rmse, ev$row$pearson, ev$row$picp_pi)
    rm(pred, ev); gc(verbose = FALSE)
  }

  res <- list(
    reg_lambda   = lambda,
    per_dataset  = do.call(rbind, rows),
    per_celltype = do.call(rbind, ctl),
    curve        = do.call(rbind, curves),
    settings     = list(ci = CI_LEVEL, n_sim = EVAL_N_SIM,
                        eval_n_samples = EVAL_N_SAMPLES,
                        train_seed = TRAIN_SEED,
                        n_genes = length(space$genes),
                        celltypes = space$celltypes,
                        train_args = model$train_args))

  saveRDS(res, out_file)
  write.table(res$per_dataset, file.path(TSV_DIR, paste0(tag, "_per_dataset.tsv")),
              sep = "\t", quote = FALSE, row.names = FALSE)
  write.table(res$per_celltype, file.path(TSV_DIR, paste0(tag, "_per_celltype.tsv")),
              sep = "\t", quote = FALSE, row.names = FALSE)

  log_msg("wrote %s", out_file)
  rm(model, space); gc(verbose = FALSE)
  invisible(res)
}


save_plot <- function(p, name, w = 8, h = 5.5) {
  ggsave(file.path(PLOT_DIR, paste0(name, ".pdf")), p, width = w, height = h,
         device = "pdf")
  tif <- file.path(PLOT_DIR, paste0(name, ".tif"))
  ok <- tryCatch({
    ggsave(tif, p, width = w, height = h, dpi = 300, device = "tiff",
           compression = "lzw"); TRUE
  }, error = function(e) FALSE)
  if (!ok) ggsave(tif, p, width = w, height = h, dpi = 300, device = "tiff")
  invisible(p)
}

aggregate_all <- function() {

  fs <- sort(list.files(RES_DIR, pattern = "^lambda_.*\\.rds$", full.names = TRUE))
  if (!length(fs)) stop("No per-lambda results in ", RES_DIR)
  log_msg("aggregating %d lambda result(s)", length(fs))

  res <- lapply(fs, readRDS)
  per_dataset  <- do.call(rbind, lapply(res, function(r) r$per_dataset))
  per_celltype <- do.call(rbind, lapply(res, function(r) r$per_celltype))
  curve        <- do.call(rbind, lapply(res, function(r) r$curve))
  celltypes    <- res[[1]]$settings$celltypes
  rm(res); gc(verbose = FALSE)

  num <- vapply(per_dataset, is.numeric, logical(1))
  agg <- do.call(rbind, lapply(split(per_dataset, per_dataset$reg_lambda), function(d) {
    m <- colMeans(d[, num, drop = FALSE], na.rm = TRUE)
    s <- apply(d[, num, drop = FALSE], 2, stats::sd, na.rm = TRUE)
    out <- as.data.frame(t(m))
    for (nm in c("rmse", "pearson", "picp_pi", "picp_ci", "MACE_pi"))
      out[[paste0(nm, "_sd")]] <- s[[nm]]
    out$n_datasets <- nrow(d)
    out
  }))
  agg <- agg[order(agg$reg_lambda), ]
  rownames(agg) <- NULL

  reached   <- agg[agg$picp_pi >= CI_LEVEL - COVERAGE_TOL, , drop = FALSE]
  best_cov  <- if (nrow(reached)) min(reached$reg_lambda) else NA_real_
  best_mace <- agg$reg_lambda[which.min(agg$MACE_pi)]
  best_rmse <- agg$reg_lambda[which.min(agg$rmse)]
  best_pear <- agg$reg_lambda[which.max(agg$pearson)]

  ref_rmse <- agg$rmse[which.min(agg$reg_lambda)]
  ref_pear <- agg$pearson[which.min(agg$reg_lambda)]

  sel  <- if (!is.na(best_cov)) best_cov else best_mace
  srow <- agg[agg$reg_lambda == sel, , drop = FALSE]

  best <- data.frame(
    criterion = c("smallest lambda reaching nominal PI coverage",
                  "minimum MACE (PI)", "minimum RMSE", "maximum Pearson"),
    reg_lambda = c(best_cov, best_mace, best_rmse, best_pear),
    stringsAsFactors = FALSE)
  best$selected <- !is.na(best$reg_lambda) & best$reg_lambda == sel
  best$note <- ""
  if (is.na(best_cov))
    best$note[1] <- "never reached; check picp_ci, the shortfall may be epistemic"

  summary_txt <- c(
    sprintf("Nominal level                    : %.2f (tolerance %.3f)", CI_LEVEL, COVERAGE_TOL),
    sprintf("Lambdas tested                   : %s", paste(agg$reg_lambda, collapse = ", ")),
    sprintf("Datasets per lambda              : %d", max(agg$n_datasets)),
    sprintf("Samples evaluated per dataset    : %d", max(per_dataset$n)),
    "",
    sprintf("Smallest lambda reaching nominal : %s",
            if (is.na(best_cov)) "NONE" else format(best_cov)),
    sprintf("Minimum MACE (PI) at lambda      : %s", format(best_mace)),
    sprintf("Minimum RMSE at lambda           : %s", format(best_rmse)),
    sprintf("Maximum Pearson at lambda        : %s", format(best_pear)),
    "",
    sprintf("SELECTED lambda                  : %s", format(sel)),
    sprintf("  PI coverage  %.4f (sd %.4f)", srow$picp_pi, srow$picp_pi_sd),
    sprintf("  CI coverage  %.4f", srow$picp_ci),
    sprintf("  RMSE         %.5f (sd %.5f)   [at lambda=%g: %.5f, %+.1f%%]",
            srow$rmse, srow$rmse_sd, min(agg$reg_lambda), ref_rmse,
            100 * (srow$rmse - ref_rmse) / ref_rmse),
    sprintf("  Pearson      %.4f (sd %.4f)   [at lambda=%g: %.4f, %+.1f%%]",
            srow$pearson, srow$pearson_sd, min(agg$reg_lambda), ref_pear,
            100 * (srow$pearson - ref_pear) / abs(ref_pear)),
    sprintf("  MACE (PI)    %.5f", srow$MACE_pi),
    sprintf("  PI width     %.5f", srow$pi_width),
    sprintf("  mean a0      %.2f", srow$mean_a0))

  if (any(diff(agg$picp_pi) < -0.01))
    summary_txt <- c(summary_txt, "",
                     "WARNING: PI coverage is not monotone in lambda; the ranking is noisy.")
  if (!is.na(best_cov) && best_cov == min(agg$reg_lambda))
    summary_txt <- c(summary_txt, "",
                     "NOTE: already calibrated at the smallest lambda tested.")
  if (is.na(best_cov))
    summary_txt <- c(summary_txt, "",
                     "NOTE: nominal coverage never reached. If picp_ci is also short the",
                     "      shortfall is epistemic and reg_lambda cannot fix it.")

  cat("\n", paste(summary_txt, collapse = "\n"), "\n\n", sep = "")
  print(agg[, c("reg_lambda", "picp_pi", "picp_ci", "rmse", "pearson",
                "MACE_pi", "pi_width", "mean_a0")], digits = 4)

  write.csv(agg, file.path(TSV_DIR, "lambda_summary.csv"), row.names = FALSE)
  write.csv(per_dataset, file.path(TSV_DIR, "per_dataset_all.csv"), row.names = FALSE)
  write.csv(per_celltype, file.path(TSV_DIR, "per_celltype_all.csv"), row.names = FALSE)
  write.csv(best, file.path(TSV_DIR, "best_lambda.csv"), row.names = FALSE)
  writeLines(summary_txt, file.path(OUT_BASE, "best_lambda_summary.txt"))

  curve_agg <- do.call(rbind, lapply(
    split(curve, list(curve$reg_lambda, curve$interval, curve$level), drop = TRUE),
    function(d) data.frame(reg_lambda = d$reg_lambda[1], interval = d$interval[1],
                           level = d$level[1], picp = mean(d$picp))))
  rownames(curve_agg) <- NULL

  vline <- if (!is.na(best_cov))
    geom_vline(xintercept = best_cov, linetype = "longdash", colour = "grey20")
  else NULL

  pl <- list()

  pl$coverage <- ggplot(agg, aes(reg_lambda, picp_pi)) +
    geom_hline(yintercept = CI_LEVEL, linetype = "dashed", colour = "grey35") +
    geom_ribbon(aes(ymin = picp_pi - picp_pi_sd, ymax = picp_pi + picp_pi_sd),
                alpha = 0.15, fill = "#0072B2") +
    geom_line(colour = "#0072B2", linewidth = 1) +
    geom_point(colour = "#0072B2", size = 1.8) +
    geom_line(aes(y = picp_ci), colour = "#E69F00", linewidth = 0.9) +
    geom_point(aes(y = picp_ci), colour = "#E69F00", size = 1.8) +
    geom_line(aes(y = picp_pi_rare), colour = "#CC79A7", linetype = "dotted") +
    vline +
    labs(x = "reg_lambda", y = "Estimated coverage (PICP)",
         title = "Coverage vs evidence regularization",
         subtitle = "blue PI, orange CI, dotted PI on rare cell types; dashed nominal") +
    theme_minimal(base_size = 13)

  pl$rmse <- ggplot(agg, aes(reg_lambda, rmse)) +
    geom_ribbon(aes(ymin = rmse - rmse_sd, ymax = rmse + rmse_sd),
                alpha = 0.15, fill = "#009E73") +
    geom_line(colour = "#009E73", linewidth = 1) + geom_point(size = 1.8) +
    geom_line(aes(y = rmse_rare), linetype = "dotted", colour = "#CC79A7") +
    vline +
    labs(x = "reg_lambda", y = "RMSE", title = "Accuracy vs regularization",
         subtitle = "dotted = rare cell types") +
    theme_minimal(base_size = 13)

  pl$pearson <- ggplot(agg, aes(reg_lambda, pearson)) +
    geom_ribbon(aes(ymin = pearson - pearson_sd, ymax = pearson + pearson_sd),
                alpha = 0.15, fill = "#D55E00") +
    geom_line(colour = "#D55E00", linewidth = 1) + geom_point(size = 1.8) +
    geom_line(aes(y = pearson_rare), linetype = "dotted", colour = "#CC79A7") +
    vline +
    labs(x = "reg_lambda", y = "Mean Pearson r (per cell type)",
         title = "Correlation vs regularization",
         subtitle = "dotted = rare cell types") +
    theme_minimal(base_size = 13)

  pl$mace <- ggplot(agg, aes(reg_lambda, MACE_pi)) +
    geom_ribbon(aes(ymin = MACE_pi - MACE_pi_sd, ymax = MACE_pi + MACE_pi_sd),
                alpha = 0.15) +
    geom_line(linewidth = 1) + geom_point(size = 1.8) + vline +
    labs(x = "reg_lambda", y = "MACE (PI)",
         title = "Mean absolute calibration error across all levels") +
    theme_minimal(base_size = 13)

  pl$width_vs_rmse <- ggplot(agg, aes(pi_width, rmse, colour = reg_lambda)) +
    geom_path(linewidth = 0.8) + geom_point(size = 2) +
    scale_colour_viridis_c() +
    labs(x = "Mean PI width", y = "RMSE", colour = "reg_lambda",
         title = "What wider intervals cost in accuracy") +
    theme_minimal(base_size = 13)

  pl$calibration <- ggplot(curve_agg[curve_agg$interval == "PI", ],
                           aes(level, picp, group = reg_lambda, colour = reg_lambda)) +
    geom_abline(slope = 1, intercept = 0, linetype = "dashed", colour = "grey35") +
    geom_line(linewidth = 0.7) +
    scale_colour_viridis_c() +
    coord_equal(xlim = c(0, 1), ylim = c(0, 1)) +
    labs(x = "Desired coverage", y = "Estimated coverage", colour = "reg_lambda",
         title = "Calibration curves by reg_lambda (PI)",
         subtitle = "dashed = perfect calibration") +
    theme_minimal(base_size = 13)

  ct_sel <- per_celltype[per_celltype$reg_lambda == sel, , drop = FALSE]
  ct_agg <- do.call(rbind, lapply(split(ct_sel, ct_sel$cell_type), function(d)
    data.frame(cell_type = d$cell_type[1], abundance = mean(d$abundance),
               picp_pi = mean(d$picp_pi), rmse = mean(d$rmse),
               pearson = mean(d$pearson), stringsAsFactors = FALSE)))
  ct_agg <- ct_agg[order(ct_agg$abundance), ]
  ct_agg$cell_type <- factor(ct_agg$cell_type, levels = ct_agg$cell_type)

  pl$celltype_coverage <- ggplot(ct_agg, aes(cell_type, picp_pi)) +
    geom_hline(yintercept = CI_LEVEL, linetype = "dashed", colour = "grey35") +
    geom_col(fill = "#0072B2", alpha = 0.85) + coord_flip() +
    labs(x = NULL, y = "PI coverage",
         title = sprintf("Per-cell-type coverage at lambda = %g", sel),
         subtitle = "ordered by mean true abundance, rarest at the bottom") +
    theme_minimal(base_size = 13)

  pl$celltype_pearson <- ggplot(ct_agg, aes(cell_type, pearson)) +
    geom_col(fill = "#D55E00", alpha = 0.85) + coord_flip() +
    labs(x = NULL, y = "Pearson r",
         title = sprintf("Per-cell-type correlation at lambda = %g", sel),
         subtitle = "ordered by mean true abundance, rarest at the bottom") +
    theme_minimal(base_size = 13)

  pl$per_dataset <- ggplot(per_dataset, aes(factor(reg_lambda), picp_pi,
                                            group = dataset)) +
    geom_hline(yintercept = CI_LEVEL, linetype = "dashed", colour = "grey35") +
    geom_line(alpha = 0.45, colour = "grey40") +
    geom_point(size = 1.1, alpha = 0.7) +
    labs(x = "reg_lambda", y = "PI coverage",
         title = "Per-test-set trajectories",
         subtitle = "one line per test set; crossing lines mean an unstable ranking") +
    theme_minimal(base_size = 13) +
    theme(axis.text.x = element_text(angle = 90, vjust = 0.5, size = 7))

  for (nm in names(pl)) save_plot(pl[[nm]], paste0("lambda_", nm))
  saveRDS(pl, file.path(PLOT_DIR, "lambda_plots.rds"))

  saveRDS(list(summary = agg, per_dataset = per_dataset,
               per_celltype = per_celltype, curve = curve_agg,
               best = best, selected_lambda = sel, plots = pl,
               settings = list(ci = CI_LEVEL, coverage_tol = COVERAGE_TOL,
                               lambdas = LAMBDAS, celltypes = celltypes,
                               eval_n_samples = EVAL_N_SAMPLES,
                               n_sim = EVAL_N_SIM)),
          file.path(OUT_BASE, "quasar_ev_lambda_results.rds"))

  log_msg("aggregation complete; selected lambda = %g", sel)
  invisible(sel)
}


args <- commandArgs(trailingOnly = TRUE)

mode <- if (length(args) >= 1L && tolower(args[1]) %in% c("aggregate", "agg"))
  "aggregate" else "run"

if (mode == "aggregate") {

  aggregate_all()

} else {

  task_id <- if (length(args) >= 1L) {
    suppressWarnings(as.integer(args[1]))
  } else {
    env <- Sys.getenv("SLURM_ARRAY_TASK_ID", unset = NA_character_)
    if (is.na(env) || !nzchar(env)) NA_integer_ else suppressWarnings(as.integer(env))
  }

  if (is.na(task_id)) {
    log_msg("No array index: running all %d lambdas in sequence", length(LAMBDAS))
    for (i in seq_along(LAMBDAS)) run_lambda(LAMBDAS[i], i - 1L)
    aggregate_all()
  } else {
    if (task_id < 0L || task_id >= length(LAMBDAS))
      stop("Array index ", task_id, " out of range: ", length(LAMBDAS),
           " lambdas (0-", length(LAMBDAS) - 1L, ").")
    run_lambda(LAMBDAS[task_id + 1L], task_id)
  }
}

cat("\nDone.\n")
cat("  results: ", RES_DIR, "\n", sep = "")
cat("  tables:  ", TSV_DIR, "\n", sep = "")
cat("  plots:   ", PLOT_DIR, "\n", sep = "")