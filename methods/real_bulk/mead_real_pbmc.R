rm(list = ls())

suppressPackageStartupMessages({
  library(MEAD)
  library(SingleCellExperiment)
  library(Seurat)   # needed for as.SingleCellExperiment() on a Seurat object
})

if (.Platform$OS.type == "unix") os_prefix <- "/home/ag_bioinf/" else
  os_prefix <- "G:/tiergenomik/AG_bioinf/"

quasar <- list.files(
  paste0(os_prefix, "research/Ruff_Sergej/13_QUASAR/analysis/code/quasar/quasar_workflow/R"),
  full.names = TRUE)
invisible(lapply(quasar, source))

set.seed(0)

cov_gt    <- paste0(os_prefix, "research/Ruff_Sergej/10_compare_deconvolution_methods/analysis/data_derived/real_bulk_pbmc_8k/bulk/rds_files")
cov_train <- paste0(os_prefix, "research/Ruff_Sergej/10_compare_deconvolution_methods/analysis/data_derived/real_bulk_pbmc_8k/ref/processed_seurat/pbmc6k_8k_10k_combined_processed.rds")

# --- output folders (created if missing) -------------------------------------
out_base <- paste0(os_prefix, "research/Ruff_Sergej/10_compare_deconvolution_methods/analysis/output_results_exports/real_bulk")
pred_dir <- file.path(out_base, "predictions")
r1_dir   <- file.path(out_base, "R1")
met_dir  <- file.path(out_base, "metrics")
dir.create(pred_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(r1_dir,   recursive = TRUE, showWarnings = FALSE)
dir.create(met_dir,  recursive = TRUE, showWarnings = FALSE)

CI_LEVELS <- c(0.95, 0.90, 0.80)   # confidence levels to export
N_PSEUDO  <- 3L                    # bootstrap cells used to fill each short reference group

# collapse make.unique'd duplicate gene symbols (A1CF, A1CF.1, ...) into one row
collapse_dupe_genes <- function(m) {
  m    <- as.matrix(m)
  base <- sub("\\.[0-9]+$", "", rownames(m))     # strip .1/.2/... suffix
  if (!anyDuplicated(base)) { rownames(m) <- base; return(m) }
  message("  averaging ", nrow(m) - length(unique(base)),
          " duplicate gene rows -> ", length(unique(base)), " unique symbols")
  agg <- rowsum(m, group = base, na.rm = TRUE)   # sum per symbol
  agg / as.vector(table(base)[rownames(agg)])    # / #rows per symbol = mean
}

# MEAD averages reference cells within each individual x cell_type group and
# needs every group non-empty (>=2 cells); an empty group (here Unknown = 0 in
# pbmc6k) collapses a matrix to a vector ("'x' must be an array with at least
# two dimensions"). Instead of dropping pbmc6k or Unknown, fill each short group
# up to n_pseudo cells by BOOTSTRAP-sampling real cells of that cell type from
# the other individuals and relabelling their individual. Kept small (n_pseudo=3)
# so the imputed cells barely shift the across-individual signature of the other
# cell types.
# NOTE: the imputed group's own between-individual variance is fabricated, so the
# affected cell type's CI (Unknown here) is the least trustworthy output; the
# other cell types are only minimally affected. To document robustness, compare
# the other types against a fabrication-free pbmc8k+pbmc10k run.
complete_design_by_bootstrap <- function(sce, n_pseudo = 3L, seed = 0) {
  ind <- as.character(colData(sce)$individual)
  ct  <- as.character(colData(sce)$cell_type)
  tab <- table(cell_type = ct, individual = ind)
  message("  cells per (cell_type x individual) [before]:"); print(tab)

  set.seed(seed); adds <- list(); gi <- 0L
  for (k in rownames(tab)) for (i in colnames(tab)) {
    have <- tab[k, i]; if (have >= n_pseudo) next
    need <- n_pseudo - have
    pool <- which(ct == k & ind != i)                 # same cell type, other individuals
    if (length(pool) == 0L) {
      warning("  cannot complete (", k, " x ", i, "): no '", k, "' cells elsewhere"); next
    }
    pick <- pool[sample.int(length(pool), need, replace = TRUE)]   # bootstrap
    a <- sce[, pick]
    colData(a)$individual <- i
    colData(a)$cell_type  <- k
    colnames(a) <- sprintf("pseudo_%s_%s_%02d", i, k, gi + seq_len(need)); gi <- gi + need
    adds[[length(adds) + 1L]] <- a
    message("  +", need, " bootstrap '", k, "' cell(s) -> ", i,
            "  (had ", have, "; sampled from ", paste(unique(ind[pick]), collapse = "/"), ")")
  }
  if (length(adds)) sce <- do.call(cbind, c(list(sce), adds))

  tab2 <- table(cell_type = as.character(colData(sce)$cell_type),
                individual = as.character(colData(sce)$individual))
  if (any(tab2 < 2L)) stop("  design still incomplete after bootstrap (a group has <2 cells).")
  message("  added ", gi, " pseudo-cell(s); design complete (all groups >=2), ",
          ncol(tab2), " individuals, ", nrow(tab2), " cell types")
  sce
}

# Normal-approx CI from p_hat +/- z*se, lower floored at 0 (matches MEAD::get_ci).
mead_ci <- function(p_hat, se, level = 0.95) {
  z <- qnorm(1 - (1 - level) / 2)
  list(level = level, ci_l = pmax(p_hat - z * se, 0), ci_r = p_hat + z * se)
}

# MEAD's return is a plain list in the vignette, but some builds return an S4
# object (-> "$ operator not defined for this S4 class"). Unwrap either form to a
# named list so field access is identical. Also used for get_ci()'s result.
unwrap <- function(x) {
  if (isS4(x)) {
    sn <- methods::slotNames(x)
    return(setNames(lapply(sn, function(s) methods::slot(x, s)), sn))
  }
  as.list(x)
}

# Map R01$R1 to one value per bulk sample. Shape is undocumented and can be
# empty (get_R01 returns length-0 R1 on this data), so ALWAYS return a named
# numeric of length n_samples -- NA-filled when R1 is empty or not per-sample.
extract_R1_per_sample <- function(R01, samples) {
  R1 <- unwrap(R01)$R1; n <- length(samples)
  shp <- if (is.null(R1)) "NULL" else if (is.null(dim(R1)))
    paste0("vector(length=", length(R1), ")") else
    paste0("matrix(", paste(dim(R1), collapse = " x "), ")")
  message("  R1 structure: ", shp, "  | n_samples = ", n)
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

# Estimation accuracy + CI coverage/width per level vs. ground truth.
mead_metrics <- function(p_hat, gt, ci_list) {
  ct <- intersect(colnames(p_hat), colnames(gt))
  sm <- intersect(rownames(p_hat), rownames(gt))
  if (length(sm) == 0L && nrow(p_hat) == nrow(gt)) {
    rownames(gt) <- rownames(p_hat); sm <- rownames(p_hat)
  }
  P <- p_hat[sm, ct, drop = FALSE]; G <- as.matrix(gt[sm, ct, drop = FALSE])
  coverage <- sapply(ci_list, function(ci)
    mean(G >= ci$ci_l[sm, ct, drop = FALSE] & G <= ci$ci_r[sm, ct, drop = FALSE], na.rm = TRUE))
  ci_width <- sapply(ci_list, function(ci)
    mean(ci$ci_r[sm, ct, drop = FALSE] - ci$ci_l[sm, ct, drop = FALSE], na.rm = TRUE))
  list(cell_types = ct, samples = sm,
       overall_rmse = sqrt(mean((P - G)^2)),
       overall_r    = suppressWarnings(cor(as.vector(P), as.vector(G))),
       per_ct_r     = sapply(ct, function(k) suppressWarnings(cor(P[, k], G[, k]))),
       per_ct_rmse  = sqrt(colMeans((P - G)^2)),
       per_sample_rmse = sqrt(rowMeans((P - G)^2)),
       ci_coverage  = coverage, mean_ci_width = ci_width)
}

# --- reference (load once): drop Dendritics, keep all individuals -----------
sc_all <- readRDS(cov_train)
sc_all <- sc_all[, sc_all$celltype != "Dendritics"]
sc_all$celltype   <- droplevels(sc_all$celltype)
sc_all$cell_type  <- sc_all$celltype
sc_all$individual <- sc_all$donor_id

message("Reference individuals: ",
        paste(sort(unique(as.character(sc_all$individual))), collapse = ", "))
print(table(sc_all$cell_type, sc_all$individual))

bulk_files  <- list.files(cov_gt, full.names = TRUE)
all_preds   <- list()
all_R1      <- list()
all_metrics <- list()

for (bf in bulk_files) {
  ds <- tools::file_path_sans_ext(basename(bf))
  message("\n==================  ", ds, "  ==================")

  res <- tryCatch({

    bulk <- readRDS(bf)
    expr <- collapse_dupe_genes(bulk$bulk_expression_profiles)  # genes x samples
    gt   <- bulk$ground_truth_proportions                       # samples x celltypes

    # sanitise: MEAD assumes non-negative counts. Drop non-finite gene rows;
    # warn on negatives (typical of microarray data, e.g. GSE65133).
    ok <- is.finite(rowSums(expr))
    if (!all(ok)) { message("  dropping ", sum(!ok), " non-finite gene rows"); expr <- expr[ok, , drop = FALSE] }
    if (any(expr < 0))
      warning(ds, ": bulk contains negative values -- MEAD assumes counts; ",
              "results (if any) are not reliable for non-count data.")

    common_ct <- intersect(as.character(unique(sc_all$celltype)), colnames(gt))
    if (length(common_ct) < 2) { warning(ds, ": <2 shared cell types -- skipping."); return(NULL) }
    message("Shared cell types (", length(common_ct), "): ",
            paste(common_ct, collapse = ", "))

    sc_d <- sc_all[, sc_all$celltype %in% common_ct]
    sc_d$celltype  <- droplevels(sc_d$celltype)
    sc_d$cell_type <- sc_d$celltype
    gt_common <- gt[, common_ct, drop = FALSE]

    # SingleCellExperiment reference; restrict bulk/ref to shared genes
    sce <- as.SingleCellExperiment(sc_d)
    common_genes <- intersect(rownames(expr), rownames(sce))
    message("Shared genes: ", length(common_genes),
            "  (bulk ", nrow(expr), " / ref ", nrow(sce), ")")
    if (length(common_genes) < 50)
      stop(ds, ": only ", length(common_genes), " shared genes -- aborting dataset.")
    expr <- expr[common_genes, , drop = FALSE]
    sce  <- sce[common_genes, ]

    # plain character labels (clean cbind of the bootstrap pseudo-cells), then
    # fill the empty (Unknown x pbmc6k) group so MEAD gets a complete design.
    stopifnot(all(c("cell_type", "individual") %in% colnames(colData(sce))))
    colData(sce)$cell_type  <- as.character(colData(sce)$cell_type)
    colData(sce)$individual <- as.character(colData(sce)$individual)
    reducedDims(sce) <- list(); altExps(sce) <- list()   # MEAD doesn't need these
    sce <- complete_design_by_bootstrap(sce, n_pseudo = N_PSEUDO, seed = 0)

    # ---- MEAD -----------------------------------------------------------------
    R01 <- get_R01(expr, alpha = 0.1)   # takes the bulk MATRIX (vignette), not the list
    fit <- MEAD(expr, sce, R01 = R01)

    # If this line prints, MEAD() returned and any later "$ ... S4" error is in
    # our extraction; if it does NOT print, MEAD() itself threw internally.
    F <- unwrap(fit)
    message("  MEAD output: ", if (isS4(fit)) "S4 object" else "list",
            " | fields: ", paste(names(F), collapse = ", "))
    if (is.null(F$p_hat))
      stop("MEAD output has no 'p_hat' field; available: ", paste(names(F), collapse = ", "))

    # tidy outputs (samples x celltypes) ----------------------------------------
    p_hat <- t(as.matrix(F$p_hat))
    samp  <- colnames(expr)

    # standard errors: prefer the p_hat_se field; otherwise derive from get_ci's
    # 95% upper half-width (the 0-floor only affects the lower bound), or from
    # diag(asyV) as a last resort.
    if (!is.null(F$p_hat_se)) {
      p_hat_se <- t(as.matrix(F$p_hat_se))
    } else {
      gc <- tryCatch(unwrap(get_ci(fit)), error = function(e) NULL)
      if (!is.null(gc) && !is.null(gc$ci_r)) {
        cir <- as.matrix(gc$ci_r)
        if (!all(dim(cir) == dim(p_hat)) && all(dim(t(cir)) == dim(p_hat))) cir <- t(cir)
        dimnames(cir) <- dimnames(p_hat)
        p_hat_se <- (cir - p_hat) / qnorm(0.975)
      } else if (!is.null(F$asyV)) {
        se <- sqrt(diag(as.matrix(F$asyV)))
        p_hat_se <- matrix(se, nrow = nrow(p_hat), ncol = ncol(p_hat),
                           byrow = TRUE, dimnames = dimnames(p_hat))
      } else {
        stop("cannot obtain standard errors from MEAD output; fields: ",
             paste(names(F), collapse = ", "))
      }
    }
    dimnames(p_hat_se) <- dimnames(p_hat)

    ci_list <- setNames(lapply(CI_LEVELS, function(l) mead_ci(p_hat, p_hat_se, l)),
                        paste0(CI_LEVELS * 100))   # "95","90","80"
    ci95 <- ci_list[["95"]]; ci90 <- ci_list[["90"]]; ci80 <- ci_list[["80"]]

    R1_per_sample <- extract_R1_per_sample(R01, samp)

    preds <- list(
      dataset = ds, samples = samp, cell_types = colnames(p_hat),
      p_hat = p_hat, p_hat_se = p_hat_se,
      ci = ci_list,                 # $`95` / $`90` / $`80`, each list(ci_l, ci_r)
      R01 = R01, R1 = unwrap(R01)$R1, R1_per_sample = R1_per_sample,
      individuals = levels(factor(colData(sce)$individual)),
      fit = fit)

    cts <- colnames(p_hat)
    long <- do.call(rbind, lapply(rownames(p_hat), function(s) {
      data.frame(dataset = ds, sample = s, cell_type = cts,
        proportion = p_hat[s, cts], se = p_hat_se[s, cts],
        ci95_l = ci95$ci_l[s, cts], ci95_r = ci95$ci_r[s, cts],
        ci90_l = ci90$ci_l[s, cts], ci90_r = ci90$ci_r[s, cts],
        ci80_l = ci80$ci_l[s, cts], ci80_r = ci80$ci_r[s, cts],
        R1 = unname(R1_per_sample[s]),
        row.names = NULL, check.names = FALSE)
    }))

    mets <- mead_metrics(p_hat, gt_common, ci_list)

    saveRDS(preds,         file.path(pred_dir, paste0(ds, "_mead_predictions.rds")))
    saveRDS(R1_per_sample, file.path(r1_dir,   paste0(ds, "_R1_per_sample.rds")))
    saveRDS(mets,          file.path(met_dir,  paste0(ds, "_metrics.rds")))
    write.csv(long, file.path(pred_dir, paste0(ds, "_mead_long.csv")), row.names = FALSE)

    message("  saved predictions/R1/metrics for ", ds)
    message(sprintf("  overall r = %.3f | RMSE = %.4f | coverage 95/90/80 = %.2f/%.2f/%.2f",
                    mets$overall_r, mets$overall_rmse,
                    mets$ci_coverage[["95"]], mets$ci_coverage[["90"]], mets$ci_coverage[["80"]]))

    list(preds = preds, R1 = R1_per_sample, mets = mets)

  }, error = function(e) {
    warning(ds, ": MEAD failed -- ", conditionMessage(e)); NULL
  })

  if (!is.null(res)) {
    all_preds[[ds]]   <- res$preds
    all_R1[[ds]]      <- res$R1
    all_metrics[[ds]] <- res$mets
  }
}

saveRDS(all_preds,   file.path(out_base, "all_mead_predictions.rds"))
saveRDS(all_R1,      file.path(out_base, "all_R1_per_sample.rds"))
saveRDS(all_metrics, file.path(out_base, "all_mead_metrics_combined.rds"))

cat("\nDone. Output under:\n  ", out_base, "\n",
    "    predictions/<dataset>_mead_predictions.rds  (p_hat, p_hat_se, ci$`95`/`90`/`80`, R01, R1, fit)\n",
    "    predictions/<dataset>_mead_long.csv         (sample x celltype: proportion, se, 95/90/80 CIs, R1)\n",
    "    R1/<dataset>_R1_per_sample.rds              (one R1 value per bulk sample)\n",
    "    metrics/<dataset>_metrics.rds               (r, RMSE, per-level CI coverage + width)\n",
    "    all_mead_predictions.rds | all_R1_per_sample.rds | all_metrics_combined.rds\n",
    sep = "")