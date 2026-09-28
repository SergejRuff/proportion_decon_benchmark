rm(list = ls())

suppressPackageStartupMessages({
  library(BayesPrism)
  library(Seurat)
  library(SeuratObject)
})

set.seed(0)

HELPERS <- "/mnt/ceph-hdd/cold/nhr_ni_starter_26854/bulk_deconvolution/proportion_decon_benchmark/methods_python/helper_functions.R"

source(HELPERS)

for (fn in c("validate_and_extract_sc_data", "prepare_bayesprism_reference",
             "fit_bulks_bayesPrism")) {
  if (!exists(fn, mode = "function"))
    stop("required function not found after sourcing ", HELPERS, ": ", fn)
}

source("bench_helpers.R")

METHOD       <- "bayesprism"
CELLTYPE_COL <- "cell_type"
GENE_GROUP   <- c("Rb", "Mrp", "MALAT1", "other_Rb", "chrM", "chrX", "chrY")
EXP_CELLS    <- 5
N_CORES      <- as.integer(Sys.getenv("SLURM_CPUS_PER_TASK", unset = "8"))
OVERWRITE    <- FALSE

task <- read_task()
ds   <- task$dataset

pred_dir <- method_dir(task, METHOD, "predictions")
raw_dir  <- method_dir(task, METHOD, "raw")
met_dir  <- method_dir(task, METHOD, "metrics")

tsv_file <- file.path(pred_dir, paste0(ds, "_bayesprism.tsv"))
rds_file <- file.path(pred_dir, paste0(ds, "_bayesprism.rds"))
raw_file <- file.path(raw_dir,  paste0(ds, "_bayesprism_result.rds"))
met_file <- file.path(met_dir,  paste0(ds, "_metrics.rds"))

if (already_done(tsv_file, OVERWRITE)) quit(save = "no", status = 0)

res <- tryCatch({

  ref <- readRDS(task$sc_rds)

  log_msg("reference before preparation: %d genes x %d cells", nrow(ref), ncol(ref))

  ref <- as_v3_assay(ref)

  stopifnot(CELLTYPE_COL %in% colnames(ref[[]]))

  ct_all <- as.character(ref[[CELLTYPE_COL]][, 1])
  keep <- !is.na(ct_all) & nzchar(ct_all)

  if (!all(keep)) {
    log_msg("dropping %d cells without a cell type label", sum(!keep))
    ref <- ref[, keep]
    ct_all <- ct_all[keep]
  }

  print(table(ct_all))

  log_msg("dense reference for BayesPrism: %d x %d (%.1f GB)", nrow(ref), ncol(ref),
          as.numeric(nrow(ref)) * ncol(ref) * 8 / 1024^3)

  prepared <- prepare_bayesprism_reference(
    sccounts   = ref,
    celltype   = CELLTYPE_COL,
    gene.group = GENE_GROUP,
    exp.cells  = EXP_CELLS,
    verbose    = TRUE
  )

  rm(ref); gc(verbose = FALSE)

  log_msg("prepared reference: %d cells x %d genes | cell types: %s",
          nrow(prepared$reference), ncol(prepared$reference),
          paste(sort(unique(prepared$labels)), collapse = ", "))

  bulk <- load_bulk(task$test_rds)
  expr <- bulk$expr

  log_msg("bulk: %d genes x %d samples", nrow(expr), ncol(expr))

  keep_s <- colSums(expr) > 0
  if (!all(keep_s)) {
    log_msg("dropping %d zero-sum sample(s)", sum(!keep_s))
    expr <- expr[, keep_s, drop = FALSE]
  }

  log_msg("cores for run.prism: %d", N_CORES)

  bp <- fit_bulks_bayesPrism(
    bulks    = expr,
    prepared = prepared,
    n.cores  = N_CORES,
    verbose  = TRUE
  )

  theta <- as.matrix(get.fraction(bp = bp, which.theta = "final",
                                  state.or.type = "type"))

  saveRDS(bp,    raw_file)
  saveRDS(theta, rds_file)
  d <- write_props(theta, tsv_file)

  mets <- save_metrics(theta, bulk$gt, met_file)

  log_msg("%s: %d x %d [%s]", ds, d[1], d[2], paste(colnames(theta), collapse = ", "))

  list(dim = d, mets = mets)

}, error = function(e) {
  write_status(task, METHOD, "failed", error = conditionMessage(e))
  stop(ds, ": BayesPrism failed -- ", conditionMessage(e), call. = FALSE)
})

write_status(task, METHOD, "complete", mets = res$mets,
             n_samples = res$dim[1], n_celltypes = res$dim[2])
