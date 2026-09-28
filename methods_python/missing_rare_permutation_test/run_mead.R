rm(list = ls())

suppressPackageStartupMessages({
  library(MEAD)
  library(SingleCellExperiment)
  library(Seurat)
  library(SeuratObject)
})

set.seed(0)

source("bench_helpers.R")

METHOD       <- "mead"
CELLTYPE_COL <- "cell_type"
PATIENT_COL  <- "donor_id"
CI_LEVELS    <- c(0.95, 0.90, 0.80)
N_PSEUDO     <- 3L
OVERWRITE    <- FALSE

task <- read_task()
ds   <- task$dataset

pred_dir <- method_dir(task, METHOD, "mead_predictions")
met_dir  <- method_dir(task, METHOD, "metrics")
tsv_mean <- method_dir(task, METHOD, "predictions", "mean")
tsv_se   <- method_dir(task, METHOD, "predictions", "standard_error")
tsv_base <- dirname(tsv_mean)

for (lv in as.character(CI_LEVELS * 100)) {
  for (side in c("lower", "upper")) method_dir(task, METHOD, "predictions", lv, side)
}

mean_file <- file.path(tsv_mean, paste0(ds, "_mead_mean.tsv"))

if (already_done(mean_file, OVERWRITE)) quit(save = "no", status = 0)

fill_na <- function(ci, p_hat) {
  ci <- as.matrix(ci)
  na_idx <- is.na(ci)
  ci[na_idx] <- as.matrix(p_hat)[na_idx]
  list(mat = ci, n_na = sum(na_idx))
}

complete_design_by_bootstrap <- function(sce, n_pseudo = 3L, seed = 0) {
  ind <- as.character(colData(sce)$individual)
  ct  <- as.character(colData(sce)$cell_type)
  tab <- table(cell_type = ct, individual = ind)
  log_msg("cells per (cell_type x individual) before bootstrap:")
  print(tab)

  set.seed(seed); adds <- list(); gi <- 0L
  for (k in rownames(tab)) for (i in colnames(tab)) {
    have <- tab[k, i]; if (have >= n_pseudo) next
    need <- n_pseudo - have
    pool <- which(ct == k & ind != i)
    if (length(pool) == 0L) {
      warning("cannot complete (", k, " x ", i, "): no '", k, "' cells elsewhere"); next
    }
    pick <- pool[sample.int(length(pool), need, replace = TRUE)]
    a <- sce[, pick]
    colData(a)$individual <- i
    colData(a)$cell_type  <- k
    colnames(a) <- sprintf("pseudo_%s_%s_%02d", i, k, gi + seq_len(need)); gi <- gi + need
    adds[[length(adds) + 1L]] <- a
  }
  if (length(adds)) sce <- do.call(cbind, c(list(sce), adds))

  tab2 <- table(cell_type = as.character(colData(sce)$cell_type),
                individual = as.character(colData(sce)$individual))
  if (any(tab2 < 2L)) stop("design still incomplete after bootstrap (a group has <2 cells).")
  log_msg("added %d pseudo-cell(s); design complete, %d individuals, %d cell types",
          gi, ncol(tab2), nrow(tab2))
  sce
}

mead_ci <- function(p_hat, se, level = 0.95) {
  z <- qnorm(1 - (1 - level) / 2)
  list(level = level, ci_l = pmax(p_hat - z * se, 0), ci_r = p_hat + z * se)
}

unwrap <- function(x) {
  if (isS4(x)) {
    sn <- methods::slotNames(x)
    return(setNames(lapply(sn, function(s) methods::slot(x, s)), sn))
  }
  as.list(x)
}

extract_R1_per_sample <- function(R01, samples) {
  R1 <- unwrap(R01)$R1; n <- length(samples)
  na_vec <- setNames(rep(NA_real_, n), samples)
  named  <- function(v) { v <- as.numeric(v); names(v) <- samples; v }
  if (is.null(R1) || length(R1) == 0L) return(na_vec)
  if (is.null(dim(R1))) {
    if (length(R1) == n)  return(named(R1))
    if (length(R1) == 1L) return(named(rep(R1, n)))
    return(na_vec)
  }
  if (ncol(R1) == n) return(named(colMeans(R1, na.rm = TRUE)))
  if (nrow(R1) == n) return(named(rowMeans(R1, na.rm = TRUE)))
  na_vec
}

mead_metrics <- function(p_hat, gt, ci_list) {
  mets <- prop_metrics(p_hat, gt)
  if (is.null(mets)) return(NULL)

  sm <- mets$samples; ct <- mets$cell_types
  G  <- as.matrix(gt[sm, ct, drop = FALSE])

  mets$ci_coverage <- sapply(ci_list, function(ci)
    mean(G >= ci$ci_l[sm, ct, drop = FALSE] & G <= ci$ci_r[sm, ct, drop = FALSE], na.rm = TRUE))
  mets$mean_ci_width <- sapply(ci_list, function(ci)
    mean(ci$ci_r[sm, ct, drop = FALSE] - ci$ci_l[sm, ct, drop = FALSE], na.rm = TRUE))
  mets
}

res <- tryCatch({

  sc_all <- readRDS(task$sc_rds)

  log_msg("reference before preparation: %d genes x %d cells", nrow(sc_all), ncol(sc_all))

  sc_all <- as_v3_assay(sc_all)

  stopifnot(all(c(CELLTYPE_COL, PATIENT_COL) %in% colnames(sc_all[[]])))

  sc_all$cell_type  <- as.character(sc_all[[CELLTYPE_COL]][, 1])
  sc_all$individual <- as.character(sc_all[[PATIENT_COL]][, 1])

  keep <- !is.na(sc_all$cell_type) & nzchar(sc_all$cell_type)
  if (!all(keep)) {
    log_msg("dropping %d cells without a cell type label", sum(!keep))
    sc_all <- sc_all[, keep]
  }

  bulk <- load_bulk(task$test_rds)
  expr <- bulk$expr
  gt   <- bulk$gt

  log_msg("bulk: %d genes x %d samples", nrow(expr), ncol(expr))

  keep_s <- colSums(expr) > 0
  if (!all(keep_s)) {
    log_msg("dropping %d zero-sum sample(s)", sum(!keep_s))
    expr <- expr[, keep_s, drop = FALSE]
  }

  if (is.null(gt)) {
    common_ct <- sort(unique(sc_all$cell_type))
    gt_common <- NULL
  } else {
    common_ct <- intersect(unique(sc_all$cell_type), colnames(gt))
    if (length(common_ct) < 2) stop("<2 shared cell types between reference and ground truth")
    missing_ct <- setdiff(colnames(gt), common_ct)
    if (length(missing_ct)) {
      log_msg("ground truth cell types absent from reference: %s",
              paste(missing_ct, collapse = ", "))
    }
    gt_common <- gt[, common_ct, drop = FALSE]
  }

  log_msg("cell types used (%d): %s", length(common_ct), paste(common_ct, collapse = ", "))

  sc_d <- sc_all[, sc_all$cell_type %in% common_ct]
  rm(sc_all); gc(verbose = FALSE)

  sce <- as.SingleCellExperiment(sc_d)
  rm(sc_d); gc(verbose = FALSE)

  common_genes <- intersect(rownames(expr), rownames(sce))
  log_msg("shared genes: %d (bulk %d / ref %d)", length(common_genes),
          nrow(expr), nrow(sce))
  if (length(common_genes) < 50) stop("only ", length(common_genes), " shared genes")

  expr <- expr[common_genes, , drop = FALSE]
  sce  <- sce[common_genes, ]

  colData(sce)$cell_type  <- as.character(colData(sce)$cell_type)
  colData(sce)$individual <- as.character(colData(sce)$individual)
  reducedDims(sce) <- list(); altExps(sce) <- list()
  sce <- complete_design_by_bootstrap(sce, n_pseudo = N_PSEUDO, seed = 0)

  R01 <- get_R01(expr, alpha = 0.1)
  fit <- MEAD(expr, sce, R01 = R01)

  F <- unwrap(fit)
  log_msg("MEAD output fields: %s", paste(names(F), collapse = ", "))
  if (is.null(F$p_hat)) stop("MEAD output has no 'p_hat' field")

  p_hat <- t(as.matrix(F$p_hat))
  samp  <- colnames(expr)

  if (!is.null(F$p_hat_se)) {
    p_hat_se <- t(as.matrix(F$p_hat_se))
  } else {
    gc_ci <- tryCatch(unwrap(get_ci(fit)), error = function(e) NULL)
    if (!is.null(gc_ci) && !is.null(gc_ci$ci_r)) {
      cir <- as.matrix(gc_ci$ci_r)
      if (!all(dim(cir) == dim(p_hat)) && all(dim(t(cir)) == dim(p_hat))) cir <- t(cir)
      dimnames(cir) <- dimnames(p_hat)
      p_hat_se <- (cir - p_hat) / qnorm(0.975)
    } else if (!is.null(F$asyV)) {
      se <- sqrt(diag(as.matrix(F$asyV)))
      p_hat_se <- matrix(se, nrow = nrow(p_hat), ncol = ncol(p_hat),
                         byrow = TRUE, dimnames = dimnames(p_hat))
    } else {
      stop("cannot obtain standard errors from MEAD output")
    }
  }
  dimnames(p_hat_se) <- dimnames(p_hat)

  ci_list <- setNames(lapply(CI_LEVELS, function(l) mead_ci(p_hat, p_hat_se, l)),
                      paste0(CI_LEVELS * 100))

  R1_per_sample <- extract_R1_per_sample(R01, samp)

  preds <- list(
    dataset = ds, samples = samp, cell_types = colnames(p_hat),
    p_hat = p_hat, p_hat_se = p_hat_se, ci = ci_list,
    R01 = R01, R1_per_sample = R1_per_sample,
    individuals = levels(factor(colData(sce)$individual)),
    fit = fit)

  saveRDS(preds, file.path(pred_dir, paste0(ds, "_mead_predictions.rds")))

  write_props(p_hat,    mean_file)
  write_props(p_hat_se, file.path(tsv_se, paste0(ds, "_mead_se.tsv")))

  n_na <- 0L
  for (lv in names(ci_list)) {
    lo <- fill_na(ci_list[[lv]]$ci_l, p_hat)
    hi <- fill_na(ci_list[[lv]]$ci_r, p_hat)
    write_props(lo$mat, file.path(tsv_base, lv, "lower", paste0(ds, "_mead_ci", lv, "_lower.tsv")))
    write_props(hi$mat, file.path(tsv_base, lv, "upper", paste0(ds, "_mead_ci", lv, "_upper.tsv")))
    n_na <- n_na + lo$n_na + hi$n_na
  }

  mets <- mead_metrics(p_hat, gt_common, ci_list)
  if (!is.null(mets)) {
    saveRDS(mets, file.path(met_dir, paste0(ds, "_metrics.rds")))
    log_msg("overall r = %.3f | RMSE = %.4f | coverage 95/90/80 = %.2f/%.2f/%.2f",
            mets$overall_r, mets$overall_rmse, mets$ci_coverage[["95"]],
            mets$ci_coverage[["90"]], mets$ci_coverage[["80"]])
  }

  list(dim = dim(p_hat), mets = mets, n_na = n_na)

}, error = function(e) {
  write_status(task, METHOD, "failed", error = conditionMessage(e))
  stop(ds, ": MEAD failed -- ", conditionMessage(e), call. = FALSE)
})

write_status(task, METHOD, "complete", mets = res$mets,
             n_samples = res$dim[1], n_celltypes = res$dim[2],
             n_ci_na_filled = res$n_na)
