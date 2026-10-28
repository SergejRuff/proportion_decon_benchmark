rm(list = ls())

suppressPackageStartupMessages({
  library(MuSiC)
  library(SingleCellExperiment)
  library(Seurat)
  library(SeuratObject)
})

set.seed(0)

# A zero-based CLI argument or Slurm task ID selects one of the eight datasets.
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

bulk_dir <- file.path(PROJ, "data/data_derived/real_bulk/bulk")

sc_ref <- file.path(PROJ,
                    "data/data_derived/real_bulk/pbmc6k_8k_10k_combined_processed.RDS")

CELLTYPE_COL <- "celltype"
PATIENT_COL  <- "donor_id"

DROP_CELLTYPES  <- c("Dendritics")
N_MIN_PER_DONOR <- 3L

out_base <- file.path(PROJ, "output/music_real")

pred_dir <- file.path(out_base, "music_predictions")
raw_dir  <- file.path(out_base, "raw")
met_dir  <- file.path(out_base, "metrics")
tsv_base <- file.path(out_base, "predictions")
tsv_nnls <- file.path(tsv_base, "nnls")

dir.create(pred_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(raw_dir,  recursive = TRUE, showWarnings = FALSE)
dir.create(met_dir,  recursive = TRUE, showWarnings = FALSE)
dir.create(tsv_base, recursive = TRUE, showWarnings = FALSE)
dir.create(tsv_nnls, recursive = TRUE, showWarnings = FALSE)

# Default: preserve existing results. Set OVERWRITE=TRUE to replace them.
OVERWRITE <- identical(toupper(trimws(Sys.getenv("OVERWRITE", "FALSE"))), "TRUE")

write_output <- function(writer, object, file, ...) {
  if (is.character(file) && length(file) == 1L &&
      file.exists(file) && !OVERWRITE) return(invisible(NULL))
  writer(object, file, ...)
}

stopifnot(file.exists(sc_ref), dir.exists(bulk_dir))

write_props <- function(mat, file) {
  mat <- as.matrix(mat)
  df <- data.frame(sample = rownames(mat), mat, check.names = FALSE,
                   stringsAsFactors = FALSE)
  write_output(write.table, df, file = file, sep = "\t", quote = FALSE,
              row.names = FALSE, col.names = TRUE)
  invisible(dim(mat))
}

expected_tsv <- function(ds) {
  c(weighted = file.path(tsv_base, paste0(ds, "_music.tsv")),
    nnls     = file.path(tsv_nnls, paste0(ds, "_music_nnls.tsv")))
}

tsv_status <- function(ds) {
  f  <- expected_tsv(ds)
  sz <- file.size(f)
  ok <- file.exists(f) & !is.na(sz) & sz > 0
  names(ok) <- names(f)
  attr(ok, "files") <- f
  ok
}

collapse_dupe_genes <- function(m) {
  m    <- as.matrix(m)
  base <- sub("\\.[0-9]+$", "", rownames(m))
  if (!anyDuplicated(base)) { rownames(m) <- base; return(m) }
  message("  averaging ", nrow(m) - length(unique(base)),
          " duplicate gene rows -> ", length(unique(base)), " unique symbols")
  agg <- rowsum(m, group = base, na.rm = TRUE)
  agg / as.vector(table(base)[rownames(agg)])
}

sanitise_bulk <- function(X, ds) {
  X <- collapse_dupe_genes(X)
  storage.mode(X) <- "double"

  n_bad <- sum(!is.finite(X))
  if (n_bad) {
    message("  zeroing ", n_bad, " non-finite value(s)")
    X[!is.finite(X)] <- 0
  }

  n_neg <- sum(X < 0)
  if (n_neg) {
    message("  clipping ", n_neg, " negative value(s) to zero")
    X[X < 0] <- 0
  }

  keep_g <- rowSums(X) > 0
  if (!all(keep_g)) {
    message("  dropping ", sum(!keep_g), " all-zero gene(s)")
    X <- X[keep_g, , drop = FALSE]
  }

  keep_s <- colSums(X) > 0
  if (!all(keep_s)) {
    message("  dropping ", sum(!keep_s), " zero-sum sample(s): ",
            paste(colnames(X)[!keep_s], collapse = ", "))
    X <- X[, keep_s, drop = FALSE]
  }

  message("  bulk after cleaning: ", nrow(X), " genes x ", ncol(X), " samples",
          "  range ", sprintf("%.2f", min(X)), " to ", sprintf("%.2f", max(X)))

  X
}

as_v3_assay <- function(obj) {
  layers <- SeuratObject::Layers(obj[["RNA"]])

  if (inherits(obj[["RNA"]], "Assay") && identical(layers, "counts")) {
    message("  assay already classic Assay with a single counts layer")
    return(obj)
  }

  message("  assay class: ", class(obj[["RNA"]])[1],
          " | layers: ", paste(layers, collapse = ", "))

  if (length(grep("^counts", layers)) > 1L) {
    message("  joining split layers")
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

  message("  converted to: ", class(out[["RNA"]])[1],
          " | layers: ",
          paste(SeuratObject::Layers(out[["RNA"]]), collapse = ", "))

  rm(cnt); gc(verbose = FALSE)
  out
}

fill_missing_donor_cells <- function(obj, ct_col, donor_col, n_min = 3L,
                                     seed = 0) {
  ct  <- as.character(obj[[ct_col]][, 1])
  don <- as.character(obj[[donor_col]][, 1])
  tab <- table(ct, don)

  need <- which(tab < n_min, arr.ind = TRUE)

  if (!nrow(need)) {
    message("  all cell type x donor combinations already have at least ",
            n_min, " cells")
    return(obj)
  }

  set.seed(seed)
  add_idx <- integer(0)
  add_don <- character(0)

  for (r in seq_len(nrow(need))) {
    k <- rownames(tab)[need[r, 1]]
    d <- colnames(tab)[need[r, 2]]
    have <- tab[k, d]

    pool <- which(ct == k & don != d)

    if (!length(pool)) {
      warning("cannot fill ", k, " x ", d,
              ": no cells of this type in any other donor")
      next
    }

    pick <- sample(pool, n_min - have, replace = TRUE)
    add_idx <- c(add_idx, pick)
    add_don <- c(add_don, rep(d, length(pick)))

    message("  +", n_min - have, " cell(s) of ", k, " -> donor ", d,
            "  (had ", have, "; sampled from ", length(pool), " cells)")
  }

  if (!length(add_idx)) return(obj)

  cnt  <- SeuratObject::LayerData(obj, assay = "RNA", layer = "counts")
  meta <- obj[[]]

  extra_cnt  <- cnt[, add_idx, drop = FALSE]
  extra_meta <- meta[add_idx, , drop = FALSE]
  extra_meta[[donor_col]] <- add_don

  new_names <- paste0("pseudo_", seq_along(add_idx), "_", colnames(extra_cnt))
  colnames(extra_cnt)  <- new_names
  rownames(extra_meta) <- new_names

  cnt  <- cbind(cnt, extra_cnt)
  meta <- rbind(meta, extra_meta)

  old <- getOption("Seurat.object.assay.version")
  options(Seurat.object.assay.version = "v3")
  on.exit(options(Seurat.object.assay.version = old), add = TRUE)

  out <- SeuratObject::CreateSeuratObject(
    counts = cnt, meta.data = meta, assay = "RNA",
    min.cells = 0, min.features = 0
  )

  for (cn in colnames(meta)) out[[cn]] <- meta[[cn]]

  message("  added ", length(add_idx), " pseudo-cell(s)")

  rm(cnt, extra_cnt, meta, extra_meta); gc(verbose = FALSE)
  out
}

music_metrics <- function(p_hat, gt) {
  ct <- intersect(colnames(p_hat), colnames(gt))
  sm <- intersect(rownames(p_hat), rownames(gt))
  if (length(sm) == 0L && nrow(p_hat) == nrow(gt)) {
    rownames(gt) <- rownames(p_hat); sm <- rownames(p_hat)
  }
  P <- as.matrix(p_hat[sm, ct, drop = FALSE])
  G <- as.matrix(gt[sm, ct, drop = FALSE])
  list(cell_types = ct, samples = sm,
       overall_rmse = sqrt(mean((P - G)^2)),
       overall_r    = suppressWarnings(cor(as.vector(P), as.vector(G))),
       per_ct_r     = sapply(ct, function(k) suppressWarnings(cor(P[, k], G[, k]))),
       per_ct_rmse  = sqrt(colMeans((P - G)^2)),
       per_sample_rmse = sqrt(rowMeans((P - G)^2)))
}

sc_all <- readRDS(sc_ref)

sc_all$cell_type <- as.character(sc_all[[CELLTYPE_COL]][, 1])
sc_all$individual <- as.character(sc_all[[PATIENT_COL]][, 1])

message("Reference before filtering: ", nrow(sc_all), " genes x ",
        ncol(sc_all), " cells")
print(table(sc_all$cell_type, sc_all$individual))

message("\nchecking assay format")
sc_all <- as_v3_assay(sc_all)

if (length(DROP_CELLTYPES)) {
  present <- intersect(DROP_CELLTYPES, unique(sc_all$cell_type))

  if (length(present)) {
    n_before <- ncol(sc_all)
    sc_all <- sc_all[, !(sc_all$cell_type %in% present)]
    sc_all$cell_type <- as.character(droplevels(factor(sc_all$cell_type)))

    message("\nRemoved cell type(s): ", paste(present, collapse = ", "),
            "  (", n_before - ncol(sc_all), " cells dropped)")
  } else {
    message("\nNone of ", paste(DROP_CELLTYPES, collapse = ", "),
            " present in the reference")
  }
}

message("Reference after filtering: ", nrow(sc_all), " genes x ",
        ncol(sc_all), " cells")
message("Reference individuals: ",
        paste(sort(unique(sc_all$individual)), collapse = ", "))

ct_tab <- table(sc_all$cell_type, sc_all$individual)
print(ct_tab)

thin <- which(ct_tab < N_MIN_PER_DONOR, arr.ind = TRUE)
if (nrow(thin)) {
  message("\ncell type x individual combinations with fewer than ",
          N_MIN_PER_DONOR, " cells (these will be bootstrapped):")
  print(data.frame(cell_type = rownames(ct_tab)[thin[, 1]],
                   individual = colnames(ct_tab)[thin[, 2]],
                   n = ct_tab[thin],
                   row.names = NULL))
}

message("\nfilling sparse cell type x donor combinations")
sc_all <- fill_missing_donor_cells(sc_all, "cell_type", "individual",
                                   n_min = N_MIN_PER_DONOR)

sc_all$cell_type  <- as.character(sc_all$cell_type)
sc_all$individual <- as.character(sc_all$individual)

message("\nReference after filling: ", nrow(sc_all), " genes x ",
        ncol(sc_all), " cells")
ct_tab <- table(sc_all$cell_type, sc_all$individual)
print(ct_tab)

if (any(ct_tab < N_MIN_PER_DONOR)) {
  zp <- which(ct_tab < N_MIN_PER_DONOR, arr.ind = TRUE)
  message("\nWARNING: combinations still below ", N_MIN_PER_DONOR, " cells:")
  print(data.frame(cell_type = rownames(ct_tab)[zp[, 1]],
                   individual = colnames(ct_tab)[zp[, 2]],
                   n = ct_tab[zp],
                   row.names = NULL))
}

message("\nfinal assay class: ", class(sc_all[["RNA"]])[1])
message("final layers: ",
        paste(SeuratObject::Layers(sc_all[["RNA"]]), collapse = ", "))

sce_all <- tryCatch(as.SingleCellExperiment(sc_all),
                    error = function(e) {
                      stop("as.SingleCellExperiment failed: ",
                           conditionMessage(e))
                    })

reducedDims(sce_all) <- list()
altExps(sce_all)     <- list()
colData(sce_all)$cell_type  <- as.character(colData(sce_all)$cell_type)
colData(sce_all)$individual <- as.character(colData(sce_all)$individual)

message("as.SingleCellExperiment check passed: ", ncol(sce_all), " cells")

rm(sc_all); gc(verbose = FALSE)

bulk_files <- list.files(bulk_dir, pattern = "\\.rds$", full.names = TRUE,
                         ignore.case = TRUE)
if (length(bulk_files) != 8L) {
  stop("Expected 8 real-bulk RDS files in ", bulk_dir,
       "; found ", length(bulk_files))
}

if (length(bulk_files) == 0L) stop("No .rds bulk files found in: ", bulk_dir)

bulk_files <- sort(bulk_files)

message("\nBulk datasets: ",
        paste(tools::file_path_sans_ext(basename(bulk_files)), collapse = ", "))

if (!is.na(task_id)) {
  if (task_id >= length(bulk_files)) {
    stop("Array index ", task_id, " out of range for ", length(bulk_files),
         " bulk files.")
  }
  bulk_files <- bulk_files[task_id + 1L]
  message("Array task ", task_id, ": ", basename(bulk_files))
} else {
  message("No array index set, processing all bulk files sequentially")
}

all_preds   <- list()
all_metrics <- list()
run_status  <- list()

message("\nOverwrite existing output: ", OVERWRITE)

for (bf in bulk_files) {
  ds <- tools::file_path_sans_ext(basename(bf))
  message("\n==================  ", ds, "  ==================")

  st <- tsv_status(ds)

  if (all(st) && !isTRUE(OVERWRITE)) {
    message("  all ", length(st), " TSVs present (weighted, nnls) -- skipping")

    pred_file <- file.path(pred_dir, paste0(ds, "_music_predictions.rds"))
    met_file  <- file.path(met_dir,  paste0(ds, "_metrics.rds"))

    if (file.exists(pred_file)) all_preds[[ds]]   <- readRDS(pred_file)
    if (file.exists(met_file))  all_metrics[[ds]] <- readRDS(met_file)

    run_status[[length(run_status) + 1L]] <- data.frame(
      dataset = ds, status = "skipped",
      n_tsv_present = sum(st), n_tsv_expected = length(st),
      stringsAsFactors = FALSE)

    next
  }

  if (any(st) && !all(st)) {
    message("  partial output found (", sum(st), "/", length(st),
            " TSVs) -- recomputing")
    message("    missing: ", paste(names(st)[!st], collapse = ", "))
  }

  res <- tryCatch({

    bulk <- readRDS(bf)
    expr <- sanitise_bulk(bulk$bulk_expression_profiles, ds)
    gt   <- as.matrix(bulk$ground_truth_proportions)

    message("  gt cell types: ", paste(colnames(gt), collapse = ", "))

    common_ct <- intersect(unique(colData(sce_all)$cell_type), colnames(gt))
    if (length(common_ct) < 2) {
      warning(ds, ": <2 shared cell types -- skipping."); return(NULL)
    }
    message("Shared cell types (", length(common_ct), "): ",
            paste(common_ct, collapse = ", "))

    missing_ct <- setdiff(colnames(gt), common_ct)
    if (length(missing_ct))
      message("  gt cell types absent from reference: ",
              paste(missing_ct, collapse = ", "))

    gt_common <- gt[, common_ct, drop = FALSE]

    sce <- sce_all[, colData(sce_all)$cell_type %in% common_ct]

    common_genes <- intersect(rownames(expr), rownames(sce))
    message("Shared genes: ", length(common_genes),
            "  (bulk ", nrow(expr), " / ref ", nrow(sce), ")")
    if (length(common_genes) < 50)
      stop(ds, ": only ", length(common_genes), " shared genes -- aborting dataset.")
    expr <- expr[common_genes, , drop = FALSE]
    sce  <- sce[common_genes, ]

    est <- music_prop(bulk.mtx = expr, sc.sce = sce,
                      clusters = "cell_type", samples = "individual",
                      select.ct = common_ct, verbose = TRUE)

    p_hat <- as.matrix(est$Est.prop.weighted)
    p_nnls <- if (!is.null(est$Est.prop.allgene))
      as.matrix(est$Est.prop.allgene) else NULL

    cts <- colnames(p_hat)
    long <- do.call(rbind, lapply(rownames(p_hat), function(s) {
      data.frame(dataset = ds, sample = s, cell_type = cts,
                 proportion = p_hat[s, cts],
                 proportion_nnls = if (is.null(p_nnls)) NA_real_ else
                   p_nnls[s, cts],
                 row.names = NULL, check.names = FALSE)
    }))

    mets <- music_metrics(p_hat, gt_common)

    preds <- list(
      dataset = ds, samples = rownames(p_hat), cell_types = cts,
      p_hat = p_hat, p_hat_nnls = p_nnls,
      individuals = sort(unique(colData(sce)$individual)),
      fit = est)

    write_output(saveRDS, preds, file.path(pred_dir, paste0(ds, "_music_predictions.rds")))
    write_output(saveRDS, est,   file.path(raw_dir,  paste0(ds, "_music_result.rds")))
    write_output(saveRDS, mets,  file.path(met_dir,  paste0(ds, "_metrics.rds")))
    write_output(write.csv, long, file.path(pred_dir, paste0(ds, "_music_long.csv")),
              row.names = FALSE)

    write_props(p_hat, file.path(tsv_base, paste0(ds, "_music.tsv")))
    if (!is.null(p_nnls))
      write_props(p_nnls, file.path(tsv_nnls, paste0(ds, "_music_nnls.tsv")))

    message("  saved predictions/metrics/tsv for ", ds)
    message(sprintf("  overall r = %.3f | RMSE = %.4f", mets$overall_r,
                    mets$overall_rmse))
    message(sprintf("  %s: %d x %d  [%s]", ds, nrow(p_hat), ncol(p_hat),
                    paste(cts, collapse = ", ")))

    rm(sce, expr, bulk); gc(verbose = FALSE)

    list(preds = preds, mets = mets)

  }, error = function(e) {
    warning(ds, ": MuSiC failed -- ", conditionMessage(e)); NULL
  })

  if (!is.null(res)) {
    all_preds[[ds]]   <- res$preds
    all_metrics[[ds]] <- res$mets
  }

  st_after <- tsv_status(ds)

  run_status[[length(run_status) + 1L]] <- data.frame(
    dataset = ds,
    status = if (is.null(res)) "failed" else "complete",
    n_tsv_present = sum(st_after), n_tsv_expected = length(st_after),
    stringsAsFactors = FALSE)

  gc(verbose = FALSE)
}

write_output(saveRDS, all_preds,   file.path(out_base, paste0("all_music_predictions", task_tag, ".rds")))
write_output(saveRDS, all_metrics, file.path(out_base, paste0("all_music_metrics_combined", task_tag, ".rds")))

if (length(run_status)) {
  run_status <- do.call(rbind, run_status)
  write_output(write.table, run_status, file.path(out_base, paste0("run_status", task_tag, ".tsv")),
              sep = "\t", quote = FALSE, row.names = FALSE)
  cat("\n"); print(run_status, row.names = FALSE)
}

if (length(all_metrics)) {
  summ <- do.call(rbind, lapply(names(all_metrics), function(ds) {
    m <- all_metrics[[ds]]
    data.frame(dataset = ds, overall_r = m$overall_r,
               overall_rmse = m$overall_rmse,
               n_celltypes = length(m$cell_types),
               n_samples = length(m$samples),
               stringsAsFactors = FALSE)
  }))
  write_output(write.table, summ, file.path(out_base, paste0("metrics_summary", task_tag, ".tsv")),
              sep = "\t", quote = FALSE, row.names = FALSE)
  cat("\n"); print(summ, row.names = FALSE)
}

cat("\nDone.\n  results: ", out_base, "\n  tsv:     ", tsv_base, "\n", sep = "")
