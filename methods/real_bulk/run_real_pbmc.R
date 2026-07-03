###############################################################################
# Real-bulk PBMC benchmark: run each bulk dataset through 6 deconvolution
# methods (MuSiC, Scaden, DISSECT, OmicsTweezer, TAPE, BayesPrism), score
# against ground truth, and export predictions + metrics as RDS.
#
# Cell types are restricted PER DATASET to those present in BOTH the single-cell
# reference and that dataset's ground-truth proportions (Dendritics removed).
###############################################################################

rm(list = ls())
library(Seurat)
library(SingleCellExperiment)
library(MuSiC)
library(BayesPrism)

if (.Platform$OS.type == "unix") os_prefix <- "/home/ag_bioinf/" else
  os_prefix <- "G:/tiergenomik/AG_bioinf/"

quasar <- list.files(
  paste0(os_prefix, "research/Ruff_Sergej/13_QUASAR/analysis/code/quasar/quasar_workflow/R"),
  full.names = TRUE)
invisible(lapply(quasar, source))

set.seed(0)

# --- tunables ----------------------------------------------------------------
tape_samplenum <- 5000L    # TAPE training pseudobulks
tape_n         <- 500L
tape_epochs    <- 128L
tape_batch     <- 128L
bp_cores       <- 20L      # BayesPrism cores

cov_gt    <- paste0(os_prefix, "research/Ruff_Sergej/10_compare_deconvolution_methods/analysis/data_derived/real_bulk_pbmc_8k/bulk/rds_files")
cov_train <- paste0(os_prefix, "research/Ruff_Sergej/10_compare_deconvolution_methods/analysis/data_derived/real_bulk_pbmc_8k/ref/processed_seurat/pbmc6k_8k_10k_combined_processed.rds")

# --- output folders (created if missing) -------------------------------------
out_base <- paste0(os_prefix, "research/Ruff_Sergej/10_compare_deconvolution_methods/analysis/output_results_exports/real_bulk")
pred_dir <- file.path(out_base, "predictions")
met_dir  <- file.path(out_base, "metrics")
dir.create(pred_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(met_dir,  recursive = TRUE, showWarnings = FALSE)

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


# --- helpers -----------------------------------------------------------------
cpm_cols <- function(m) { m <- as.matrix(m); cs <- colSums(m); cs[cs == 0] <- 1; sweep(m, 2, cs, "/") * 1e6 }
cpm_rows <- function(m) { m <- as.matrix(m); rs <- rowSums(m); rs[rs == 0] <- 1; sweep(m, 1, rs, "/") * 1e6 }

# BayesPrism fit (raw counts; cells x genes ref, samples x genes mixture)
fit_bulks_bayesPrism <- function(bulks, sccounts, celltype = NULL, n_cores = 20) {
  extract_sc <- validate_and_extract_sc_data(sccounts)
  sc_exprs <- as.matrix(extract_sc$expression)
  meta     <- extract_sc$metadata
  bulks    <- as.matrix(bulks)
  ct_col   <- meta[[celltype]]
  names(ct_col) <- colnames(sc_exprs)
  sc_exprs <- t(sc_exprs)                                   # cells x genes
  myPrism <- new.prism(
    reference = sc_exprs, mixture = t(bulks),
    input.type = "count.matrix",
    cell.type.labels = ct_col, cell.state.labels = ct_col,
    key = NULL, outlier.cut = 0.01, outlier.fraction = 0.1)
  run.prism(prism = myPrism, n.cores = n_cores)
}

# --- reference (load once), drop Dendritics ----------------------------------
sc_all <- readRDS(cov_train)
sc_all <- sc_all[, sc_all$celltype != "Dendritics"]
sc_all$celltype <- droplevels(sc_all$celltype)

bulk_files  <- list.files(cov_gt, full.names = TRUE)
all_metrics <- list()

for (bf in bulk_files) {
  ds <- tools::file_path_sans_ext(basename(bf))
  message("\n==================  ", ds, "  ==================")
  bulk <- readRDS(bf)
  expr <- bulk$bulk_expression_profiles                     # genes x samples
  gt   <- bulk$ground_truth_proportions                     # samples x celltypes

  expr <- collapse_dupe_genes(expr)

  common_ct <- intersect(as.character(unique(sc_all$celltype)), colnames(gt))
  if (length(common_ct) < 2) {
    warning(ds, ": <2 shared cell types -- skipping.\n  sc: ",
            paste(sort(unique(as.character(sc_all$celltype))), collapse = ", "),
            "\n  gt: ", paste(colnames(gt), collapse = ", "))
    next
  }
  message("Shared cell types (", length(common_ct), "): ",
          paste(common_ct, collapse = ", "))

  sc_d <- sc_all[, sc_all$celltype %in% common_ct]
  sc_d$celltype <- droplevels(sc_d$celltype)
  gt_common <- gt[, common_ct, drop = FALSE]

  score <- function(est) {
    est <- as.matrix(est)
    if (is.null(rownames(est)) || !any(rownames(est) %in% rownames(gt_common))) {
      if (nrow(est) == nrow(gt_common)) rownames(est) <- rownames(gt_common)
    }
    est <- est[rownames(gt_common), , drop = FALSE]
    cc  <- intersect(common_ct, colnames(est))
    quasar_prop_metrics(estimated_proportions   = est[, cc, drop = FALSE],
                        ground_truth_proportions = gt_common[, cc, drop = FALSE])
  }

  preds <- list(); mets <- list()

  # --- MuSiC -----------------------------------------------------------------
  tryCatch({
    mus <- MuSiC::music_prop(expr, as.SingleCellExperiment(sc_d),
                             clusters = "celltype", samples = "donor_id")
    p <- mus$Est.prop.weighted
    if (nrow(p) == nrow(gt_common)) rownames(p) <- rownames(gt_common)
    preds$MuSiC <- p; mets$MuSiC <- score(p)
    message("  MuSiC done")
  }, error = function(e) message("  MuSiC FAILED: ", conditionMessage(e)))

  # --- Scaden ----------------------------------------------------------------
  tryCatch({
    pb <- scaden_sim_pb(sc_d, celltype_col = "celltype", slot = "counts")
    #pb$train_x <- sweep(pb$train_x, 1, rowSums(pb$train_x), FUN = "/") * 1e6
    #te <- sweep(expr, 2, colSums(expr), FUN = "/") * 1e6
    te <- expr
    sn <- scaden_process(sim_data = pb, bulk_data = te)
    sm <- scaden(sn$train_x, sn$train_y)
    ps <- scaden_predict(sm, sn$test_x)$average_output
    preds$Scaden <- ps; mets$Scaden <- score(ps)
    message("  Scaden done")
  }, error = function(e) message("  Scaden FAILED: ", conditionMessage(e)))

  # --- DISSECT ---------------------------------------------------------------
  tryCatch({
    dr <- dissect(bulk = expr, sc_data = sc_d, celltype_col = "celltype",
                  save_expr = FALSE)
    preds$DISSECT <- dr$fractions; mets$DISSECT <- score(dr$fractions)
    message("  DISSECT done")
  }, error = function(e) message("  DISSECT FAILED: ", conditionMessage(e)))

  # --- OmicsTweezer ----------------------------------------------------------
  tryCatch({
    otr <- omics_tweezer(sc_d, expr, celltype_col = "celltype")
    preds$OmicsTweezer <- otr$pred; mets$OmicsTweezer <- score(otr$pred)
    message("  OmicsTweezer done")
  }, error = function(e) message("  OmicsTweezer FAILED: ", conditionMessage(e)))

  # --- TAPE (fractions; CPM sims+bulk, per-sample MinMax) --------------------
  tryCatch({
    sim <- tape_simulate(sc_data = sc_d, samplenum = tape_samplenum, n = tape_n,
                         sparse = TRUE, random_state = 0L,
                         celltype_col = "celltype", assay = "RNA", slot = "counts")
    #sim$X    <- cpm_rows(sim$X)            # sims: samples x genes
    #bulk_cpm <- cpm_cols(expr)             # bulk: genes x samples
    bulk_cpm <- expr
    pr <- tape_process(simudata = sim, real_bulk = bulk_cpm,
                       variance_threshold = 0.98, scaler = "mms")
    md <- tape_train(train_x = pr$train_x, train_y = pr$train_y,
                     batch_size = tape_batch, epochs = tape_epochs, seed = 0L)
    tp <- tape_predict(model = md, test_x = pr$test_x, genename = pr$genename,
                       celltypes = pr$celltypes, samplename = pr$samplename,
                       adaptive = FALSE, mode = "overall")
    preds$TAPE <- tp$pred; mets$TAPE <- score(tp$pred)
    message("  TAPE done")
  }, error = function(e) message("  TAPE FAILED: ", conditionMessage(e)))

  # --- BayesPrism (raw counts; proportions via get.fraction) -----------------
  tryCatch({
    bp  <- fit_bulks_bayesPrism(expr, sc_d, celltype = "celltype", n_cores = bp_cores)
    bpf <- get.fraction(bp = bp, which.theta = "final", state.or.type = "type")
    preds$BayesPrism <- bpf; mets$BayesPrism <- score(bpf)
    message("  BayesPrism done")
  }, error = function(e) message("  BayesPrism FAILED: ", conditionMessage(e)))

  # --- export ----------------------------------------------------------------
  saveRDS(preds, file.path(pred_dir, paste0(ds, "_predictions.rds")))
  saveRDS(mets,  file.path(met_dir,  paste0(ds, "_metrics.rds")))
  all_metrics[[ds]] <- mets
  message("  saved: predictions/", ds, "_predictions.rds  |  metrics/", ds, "_metrics.rds")
}

saveRDS(all_metrics, file.path(out_base, "all_metrics_combined.rds"))

cat("\nDone. Output under:\n  ", out_base, "\n",
    "    predictions/<dataset>_predictions.rds  (MuSiC, Scaden, DISSECT, OmicsTweezer, TAPE, BayesPrism)\n",
    "    metrics/<dataset>_metrics.rds\n",
    "    all_metrics_combined.rds\n", sep = "") 