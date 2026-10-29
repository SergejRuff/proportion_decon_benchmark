rm(list = ls())

suppressPackageStartupMessages({
  library(BayesPrism)
  library(Seurat)
  library(SeuratObject)
})

set.seed(0)

# A zero-based CLI argument or Slurm task ID selects one bulk dataset.
args <- commandArgs(trailingOnly = TRUE)
task_arg <- if (length(args)) args[1L] else
  Sys.getenv("SLURM_ARRAY_TASK_ID", unset = NA_character_)
task_id <- NA_integer_
if (!is.na(task_arg)) {
  task_id <- suppressWarnings(as.integer(task_arg))
  if (!grepl("^[0-9]+$", task_arg) || is.na(task_id)) {
    stop("Array index must be a non-negative integer: ", task_arg)
  }
}
# Keep standalone output names; array tasks get separate summaries and caches.
task_tag <- if (is.na(task_id)) "" else paste0("_task", task_id)

PROJ <- "/mnt/ceph-hdd/cold/nhr_ni_starter_26854/bulk_deconvolution"

CODE <- file.path(PROJ,
                  "proportion_decon_benchmark/methods_python/covid_healthy_mismatch")

HELPERS <- file.path(PROJ,
                     "proportion_decon_benchmark/methods_python/helper_functions.R")

source(HELPERS)

for (fn in c("validate_and_extract_sc_data", "prepare_bayesprism_reference",
             "fit_bulks_bayesPrism")) {
  if (!exists(fn, mode = "function"))
    stop("required function not found after sourcing ", HELPERS, ": ", fn)
}

bulk_dir <- file.path(PROJ,
                      "data/data_derived/covid_immune_atlas/rdsfiles/test")

sc_ref <- file.path(PROJ,
                    "data/data_derived/covid_immune_atlas/rdsfiles/sc_data/train_healthy_ref.RDS")

CELLTYPE_COL <- "cell_type"

GENE_GROUP <- c("Rb", "Mrp", "MALAT1", "other_Rb", "chrM", "chrX", "chrY")
EXP_CELLS  <- 5

MAX_CELLS_PER_TYPE <- Inf

out_base <- file.path(PROJ, "output/bayesprism_cov_healthy_mismatch")
pred_dir <- file.path(out_base, "predictions")
raw_dir  <- file.path(out_base, "raw")
met_dir  <- file.path(out_base, "metrics")

dir.create(pred_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(raw_dir,  recursive = TRUE, showWarnings = FALSE)
dir.create(met_dir,  recursive = TRUE, showWarnings = FALSE)

N_CORES <- as.integer(Sys.getenv("SLURM_CPUS_PER_TASK", unset = "8"))

# Default: preserve existing results. Set OVERWRITE=TRUE to replace them.
OVERWRITE <- identical(toupper(trimws(Sys.getenv("OVERWRITE", "FALSE"))), "TRUE")

write_output <- function(writer, object, file, ...) {
  if (is.character(file) && length(file) == 1L &&
      file.exists(file) && !OVERWRITE) return(invisible(NULL))
  writer(object, file, ...)
}
CACHE_REFERENCE <- FALSE

prepared_cache <- file.path(out_base, paste0("reference_prepared", task_tag, ".rds"))

stopifnot(file.exists(sc_ref), dir.exists(bulk_dir))

as_v3_assay <- function(obj) {
  layers <- SeuratObject::Layers(obj[["RNA"]])

  if (inherits(obj[["RNA"]], "Assay") && identical(layers, "counts")) {
    cat("  assay already classic Assay with a single counts layer\n")
    return(obj)
  }

  cat("  assay class:", class(obj[["RNA"]])[1],
      "| layers:", paste(layers, collapse = ", "), "\n")

  if (length(grep("^counts", layers)) > 1L) {
    cat("  joining split layers\n")
    obj <- SeuratObject::JoinLayers(obj)
  }

  cnt  <- SeuratObject::LayerData(obj, assay = "RNA", layer = "counts")
  meta <- obj[[]]

  old <- getOption("Seurat.object.assay.version")
  options(Seurat.object.assay.version = "v3")
  on.exit(options(Seurat.object.assay.version = old), add = TRUE)

  out <- SeuratObject::CreateSeuratObject(
    counts = cnt, meta.data = meta, assay = "RNA",
    min.cells = 0, min.features = 0
  )

  for (cn in colnames(meta)) out[[cn]] <- meta[[cn]]

  cat("  converted to:", class(out[["RNA"]])[1],
      "| layers:", paste(SeuratObject::Layers(out[["RNA"]]), collapse = ", "),
      "\n")

  rm(cnt); gc(verbose = FALSE)
  out
}

load_bulk <- function(f) {
  b <- readRDS(f)

  if (is.list(b) && !is.data.frame(b) && !is.matrix(b)) {
    en <- intersect(c("bulk_expression_profiles", "bulk", "expr", "counts"),
                    names(b))
    if (!length(en))
      stop("no expression matrix in ", basename(f),
           "; fields: ", paste(names(b), collapse = ", "))
    expr <- as.matrix(b[[en[1]]])

    gn <- intersect(c("ground_truth_proportions", "proportions",
                      "ground_truth", "true_proportions"), names(b))
    gt <- if (length(gn)) as.matrix(b[[gn[1]]]) else NULL
  } else {
    expr <- as.matrix(b)
    gt   <- NULL
  }

  storage.mode(expr) <- "double"
  expr[!is.finite(expr)] <- 0
  expr[expr < 0] <- 0

  if (!is.null(gt)) {
    storage.mode(gt) <- "double"
    if (!all(rownames(gt) %in% colnames(expr)) &&
        all(colnames(gt) %in% colnames(expr))) gt <- t(gt)
  }

  list(expr = expr, gt = gt)
}

write_props <- function(mat, file) {
  mat <- as.matrix(mat)
  df <- data.frame(sample = rownames(mat), mat, check.names = FALSE,
                   stringsAsFactors = FALSE)
  write_output(write.table, df, file = file, sep = "\t", quote = FALSE,
              row.names = FALSE, col.names = TRUE)
  invisible(dim(mat))
}

report_celltype_mismatch <- function(ref_ct, gt_ct) {
  if (is.null(gt_ct)) return(invisible(NULL))

  miss_ref <- setdiff(gt_ct, ref_ct)
  extra    <- setdiff(ref_ct, gt_ct)

  cat("  cell types shared reference/ground truth: ",
      length(intersect(ref_ct, gt_ct)), "\n", sep = "")
  if (length(miss_ref))
    cat("  ground truth types absent from the healthy reference: ",
        paste(miss_ref, collapse = ", "), "\n", sep = "")
  if (length(extra))
    cat("  reference types absent from the ground truth: ",
        paste(extra, collapse = ", "), "\n", sep = "")

  data.frame(missing_from_reference = paste(miss_ref, collapse = ", "),
             missing_from_ground_truth = paste(extra, collapse = ", "),
             n_shared = length(intersect(ref_ct, gt_ct)),
             stringsAsFactors = FALSE)
}

prop_metrics <- function(p_hat, gt) {
  if (is.null(gt)) return(NULL)

  ct <- intersect(colnames(p_hat), colnames(gt))
  sm <- intersect(rownames(p_hat), rownames(gt))

  if (length(sm) == 0L && nrow(p_hat) == nrow(gt)) {
    rownames(gt) <- rownames(p_hat)
    sm <- rownames(p_hat)
  }
  if (length(ct) < 2L || length(sm) < 1L) return(NULL)

  P <- as.matrix(p_hat[sm, ct, drop = FALSE])
  G <- as.matrix(gt[sm, ct, drop = FALSE])

  list(cell_types = ct, samples = sm,
       n_shared_celltypes = length(ct),
       unmatched_gt_mass = mean(rowSums(as.matrix(gt[sm, , drop = FALSE])) -
                                  rowSums(G)),
       overall_rmse = sqrt(mean((P - G)^2)),
       overall_r    = suppressWarnings(cor(as.vector(P), as.vector(G))),
       per_ct_r     = sapply(ct, function(k) suppressWarnings(cor(P[, k], G[, k]))),
       per_ct_rmse  = sqrt(colMeans((P - G)^2)),
       per_sample_rmse = sqrt(rowMeans((P - G)^2)))
}

downsample_by_type <- function(labels, n_max) {
  if (!is.finite(n_max)) return(seq_along(labels))
  idx <- unlist(lapply(split(seq_along(labels), labels), function(i) {
    if (length(i) <= n_max) i else sample(i, n_max)
  }), use.names = FALSE)
  sort(idx)
}

bulk_files <- list.files(bulk_dir, pattern = "\\.rds$", full.names = TRUE,
                         ignore.case = TRUE)

if (length(bulk_files) != 10L) stop("Expected 10 .rds bulk files in ", bulk_dir, "; found ", length(bulk_files))

bulk_idx <- suppressWarnings(as.numeric(gsub("\\D", "", basename(bulk_files))))
bulk_files <- bulk_files[order(bulk_idx, basename(bulk_files), na.last = TRUE)]
dataset_names <- tools::file_path_sans_ext(basename(bulk_files))

cat("reference:", sc_ref, "\n")
cat("bulk datasets in processing order:\n")
print(data.frame(index = seq_along(dataset_names) - 1L, dataset = dataset_names,
                 row.names = NULL))

if (!is.na(task_id)) {
  if (task_id >= length(bulk_files)) {
    stop("Array index ", task_id, " out of range for ", length(bulk_files),
         " bulk files.")
  }
  bulk_files <- bulk_files[task_id + 1L]
  dataset_names <- dataset_names[task_id + 1L]
  message("Array task ", task_id, ": ", dataset_names)
} else {
  message("No array index set, processing all bulk files sequentially")
}

if (isTRUE(CACHE_REFERENCE) && file.exists(prepared_cache) &&
    !isTRUE(OVERWRITE)) {

  cat("\nloading cached prepared reference:", prepared_cache, "\n")
  prepared <- readRDS(prepared_cache)

} else {

  ref <- readRDS(sc_ref)

  cat("\nreference before preparation:", nrow(ref), "genes x", ncol(ref),
      "cells\n")

  cat("\nchecking assay format\n")
  ref <- as_v3_assay(ref)

  stopifnot(CELLTYPE_COL %in% colnames(ref[[]]))

  ct_all <- as.character(ref[[CELLTYPE_COL]][, 1])
  keep <- !is.na(ct_all) & nzchar(ct_all)

  if (!all(keep)) {
    cat("dropping", sum(!keep), "cells without a cell type label\n")
    ref <- ref[, keep]
    ct_all <- ct_all[keep]
  }

  cat("\ncells per cell type:\n")
  print(table(ct_all))

  if (is.finite(MAX_CELLS_PER_TYPE)) {
    sel <- downsample_by_type(ct_all, MAX_CELLS_PER_TYPE)
    cat("\ndownsampling to at most", MAX_CELLS_PER_TYPE, "cells per type:",
        ncol(ref), "->", length(sel), "cells\n")
    ref <- ref[, sel]
  }

  cat("\ndense reference for BayesPrism:", nrow(ref), "x", ncol(ref),
      sprintf("(%.1f GB)",
              as.numeric(nrow(ref)) * ncol(ref) * 8 / 1024^3), "\n\n")

  prepared <- prepare_bayesprism_reference(
    sccounts   = ref,
    celltype   = CELLTYPE_COL,
    gene.group = GENE_GROUP,
    exp.cells  = EXP_CELLS,
    verbose    = TRUE
  )

  rm(ref); gc(verbose = FALSE)

  if (isTRUE(CACHE_REFERENCE)) {
    write_output(saveRDS, prepared, prepared_cache)
    cat("\nprepared reference cached at:", prepared_cache, "\n")
  }
}

ref_celltypes <- sort(unique(prepared$labels))

cat("\nprepared reference:", nrow(prepared$reference), "cells x",
    ncol(prepared$reference), "genes\n")
cat("cell types (", length(ref_celltypes), "): ",
    paste(ref_celltypes, collapse = ", "), "\n", sep = "")
cat("ref genes e.g.:", paste(head(colnames(prepared$reference), 3),
                             collapse = ", "), "\n")

write_output(saveRDS, list(labels = prepared$labels, genes = colnames(prepared$reference)),
        file.path(out_base, paste0("reference_labels", task_tag, ".rds")))

all_preds    <- list()
all_metrics  <- list()
run_status   <- list()
mismatch_log <- list()

cat("\ncores for run.prism:", N_CORES, "\n")
cat("overwrite existing output:", OVERWRITE, "\n")

for (k in seq_along(bulk_files)) {
  ds <- dataset_names[k]
  cat("\n==================  ", ds, "  ==================\n", sep = "")

  tsv_file <- file.path(pred_dir, paste0(ds, "_bayesprism.tsv"))
  rds_file <- file.path(pred_dir, paste0(ds, "_bayesprism.rds"))
  raw_file <- file.path(raw_dir,  paste0(ds, "_bayesprism_result.rds"))
  met_file <- file.path(met_dir,  paste0(ds, "_metrics.rds"))

  done <- file.exists(tsv_file) && file.exists(rds_file) &&
    !is.na(file.size(tsv_file)) && file.size(tsv_file) > 0

  if (done && !isTRUE(OVERWRITE)) {
    cat("  output already present - skipping\n")
    all_preds[[ds]] <- readRDS(rds_file)
    if (file.exists(met_file)) all_metrics[[ds]] <- readRDS(met_file)
    run_status[[length(run_status) + 1L]] <- data.frame(
      dataset = ds, status = "skipped", n_samples = NA_integer_,
      n_celltypes = NA_integer_, stringsAsFactors = FALSE)
    next
  }

  res <- tryCatch({

    bulk <- load_bulk(bulk_files[k])
    expr <- bulk$expr
    gt   <- bulk$gt

    cat("  bulk: ", nrow(expr), " genes x ", ncol(expr), " samples\n", sep = "")

    mm <- report_celltype_mismatch(ref_celltypes, colnames(gt))
    if (!is.null(mm)) mismatch_log[[ds]] <- cbind(dataset = ds, mm)

    keep_s <- colSums(expr) > 0
    if (!all(keep_s)) {
      cat("  dropping", sum(!keep_s), "zero-sum sample(s)\n")
      expr <- expr[, keep_s, drop = FALSE]
    }

    bp <- fit_bulks_bayesPrism(
      bulks    = expr,
      prepared = prepared,
      n.cores  = N_CORES,
      verbose  = TRUE
    )

    theta <- as.matrix(get.fraction(bp = bp, which.theta = "final",
                                    state.or.type = "type"))

    write_output(saveRDS, bp,    raw_file)
    write_output(saveRDS, theta, rds_file)
    d <- write_props(theta, tsv_file)

    mets <- prop_metrics(theta, gt)
    if (!is.null(mets)) {
      write_output(saveRDS, mets, met_file)
      cat(sprintf("  overall r = %.3f | RMSE = %.4f | shared types = %d\n",
                  mets$overall_r, mets$overall_rmse, mets$n_shared_celltypes))
    } else {
      cat("  no usable ground truth - metrics skipped\n")
    }

    cat(sprintf("  %s: %d x %d  [%s]\n", ds, d[1], d[2],
                paste(colnames(theta), collapse = ", ")))

    rm(bp, expr, bulk); gc(verbose = FALSE)

    list(theta = theta, mets = mets, dim = d)

  }, error = function(e) {
    warning(ds, ": BayesPrism failed - ", conditionMessage(e))
    NULL
  })

  if (!is.null(res)) {
    all_preds[[ds]] <- res$theta
    if (!is.null(res$mets)) all_metrics[[ds]] <- res$mets
  }

  run_status[[length(run_status) + 1L]] <- data.frame(
    dataset = ds,
    status = if (is.null(res)) "failed" else "complete",
    n_samples   = if (is.null(res)) NA_integer_ else res$dim[1],
    n_celltypes = if (is.null(res)) NA_integer_ else res$dim[2],
    stringsAsFactors = FALSE)

  gc(verbose = FALSE)
}

write_output(saveRDS, all_preds,   file.path(out_base, paste0("all_bayesprism_predictions", task_tag, ".rds")))
write_output(saveRDS, all_metrics, file.path(out_base, paste0("all_bayesprism_metrics", task_tag, ".rds")))

if (length(run_status)) {
  run_status <- do.call(rbind, run_status)
  write_output(write.table, run_status, file.path(out_base, paste0("run_status", task_tag, ".tsv")),
              sep = "\t", quote = FALSE, row.names = FALSE)
  cat("\n"); print(run_status, row.names = FALSE)
}

if (length(mismatch_log)) {
  mismatch_log <- do.call(rbind, mismatch_log)
  write_output(write.table, mismatch_log, file.path(out_base, paste0("celltype_mismatch", task_tag, ".tsv")),
              sep = "\t", quote = FALSE, row.names = FALSE)
  cat("\n"); print(mismatch_log, row.names = FALSE)
}

if (length(all_metrics)) {
  summ <- do.call(rbind, lapply(names(all_metrics), function(ds) {
    m <- all_metrics[[ds]]
    data.frame(dataset = ds, overall_r = m$overall_r,
               overall_rmse = m$overall_rmse,
               n_shared_celltypes = m$n_shared_celltypes,
               unmatched_gt_mass = m$unmatched_gt_mass,
               stringsAsFactors = FALSE)
  }))
  write_output(write.table, summ, file.path(out_base, paste0("metrics_summary", task_tag, ".tsv")),
              sep = "\t", quote = FALSE, row.names = FALSE)
  cat("\n"); print(summ, row.names = FALSE)
}

cat("\nDone.\n  results: ", out_base, "\n  tsv:     ", pred_dir, "\n", sep = "")
