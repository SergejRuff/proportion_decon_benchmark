rm(list = ls())

suppressPackageStartupMessages({
  library(MuSiC)
  library(SingleCellExperiment)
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

bulk_dir <- file.path(PROJ,
                      "data/data_derived/covid_immune_atlas/rdsfiles/test")

sc_ref <- file.path(PROJ,
                    "data/data_derived/covid_immune_atlas/rdsfiles/sc_data/train_healthy_ref.RDS")

CELLTYPE_COL <- "cell_type"
PATIENT_COL  <- "donor_id"

N_MIN_PER_DONOR <- 3L

out_base <- file.path(PROJ, "output/music_cov_healthy_mismatch")
pred_dir <- file.path(out_base, "predictions")
raw_dir  <- file.path(out_base, "raw")
met_dir  <- file.path(out_base, "metrics")

dir.create(pred_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(raw_dir,  recursive = TRUE, showWarnings = FALSE)
dir.create(met_dir,  recursive = TRUE, showWarnings = FALSE)

# Default: preserve existing results. Set OVERWRITE=TRUE to replace them.
OVERWRITE <- identical(toupper(trimws(Sys.getenv("OVERWRITE", "FALSE"))), "TRUE")

write_output <- function(writer, object, file, ...) {
  if (is.character(file) && length(file) == 1L &&
      file.exists(file) && !OVERWRITE) return(invisible(NULL))
  writer(object, file, ...)
}

stopifnot(file.exists(sc_ref), dir.exists(bulk_dir))

collapse_dupe_genes <- function(m) {
  m <- as.matrix(m)
  base <- sub("\\.[0-9]+$", "", rownames(m))
  n_dup <- sum(duplicated(base))
  if (n_dup == 0L) {
    rownames(m) <- base
    return(m)
  }
  cat("    collapsing", n_dup, "duplicate symbol rows ->",
      length(unique(base)), "unique\n")
  v <- apply(m, 1, function(x) var(x, na.rm = TRUE))
  v[!is.finite(v)] <- -Inf
  ord <- order(base, -v)
  m <- m[ord, , drop = FALSE]
  base <- base[ord]
  m <- m[!duplicated(base), , drop = FALSE]
  rownames(m) <- base[!duplicated(base)]
  m
}

sanitise_bulk <- function(X, ds) {
  X <- as.matrix(X)
  storage.mode(X) <- "double"

  cat("  ", ds, ": ", nrow(X), " genes x ", ncol(X), " samples\n", sep = "")

  n_bad <- sum(!is.finite(X))
  if (n_bad) {
    cat("    zeroing", n_bad, "non-finite value(s)\n")
    X[!is.finite(X)] <- 0
  }

  n_neg <- sum(X < 0)
  if (n_neg) {
    cat("    clipping", n_neg, "negative value(s) to zero\n")
    X[X < 0] <- 0
  }

  X <- collapse_dupe_genes(X)

  keep_g <- rowSums(X) > 0
  if (!all(keep_g)) {
    cat("    dropping", sum(!keep_g), "all-zero gene(s)\n")
    X <- X[keep_g, , drop = FALSE]
  }

  keep_s <- colSums(X) > 0
  if (!all(keep_s)) {
    cat("    dropping", sum(!keep_s), "zero-sum sample(s):",
        paste(colnames(X)[!keep_s], collapse = ", "), "\n")
    X <- X[, keep_s, drop = FALSE]
  }

  cat("    after cleaning: ", nrow(X), " genes x ", ncol(X), " samples",
      "  range ", sprintf("%.2f", min(X)), " to ", sprintf("%.2f", max(X)),
      "\n", sep = "")

  X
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

  if (!is.null(gt)) {
    storage.mode(gt) <- "double"
    if (!all(rownames(gt) %in% colnames(expr)) &&
        all(colnames(gt) %in% colnames(expr))) gt <- t(gt)
  }

  list(expr = expr, gt = gt)
}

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

fill_missing_donor_cells <- function(obj, ct_col, donor_col, n_min = 3L,
                                     seed = 0) {
  ct  <- as.character(obj[[ct_col]][, 1])
  don <- as.character(obj[[donor_col]][, 1])
  tab <- table(ct, don)

  need <- which(tab < n_min, arr.ind = TRUE)

  if (!nrow(need)) {
    cat("all cell type x donor combinations already have at least",
        n_min, "cells\n")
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

    cat("  +", n_min - have, "cell(s) of", k, "-> donor", d,
        "(had", have, ", sampled from", length(pool), "cells)\n")
  }

  if (!length(add_idx)) return(obj)

  cnt  <- SeuratObject::LayerData(obj, assay = "RNA", layer = "counts")
  meta <- obj[[]]

  extra_cnt  <- cnt[, add_idx, drop = FALSE]
  extra_meta <- meta[add_idx, , drop = FALSE]
  extra_meta[[donor_col]] <- add_don

  new_names <- paste0("pseudo_", seq_along(add_idx), "_", colnames(extra_cnt))
  colnames(extra_cnt) <- new_names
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

  rm(cnt, extra_cnt, meta, extra_meta); gc(verbose = FALSE)
  out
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
  if (is.null(gt_ct)) return(NULL)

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

sc_d <- readRDS(sc_ref)

cat("\nreference before preparation:", nrow(sc_d), "genes x", ncol(sc_d), "cells\n")

cat("\nchecking assay format\n")
sc_d <- as_v3_assay(sc_d)

stopifnot(all(c(CELLTYPE_COL, PATIENT_COL) %in% colnames(sc_d[[]])))

sc_d$cell_type <- as.character(sc_d[[CELLTYPE_COL]][, 1])
sc_d$donor_id  <- as.character(sc_d[[PATIENT_COL]][, 1])

keep <- !is.na(sc_d$cell_type) & nzchar(sc_d$cell_type)
if (!all(keep)) {
  cat("dropping", sum(!keep), "cells without a cell type label\n")
  sc_d <- sc_d[, keep]
}

cat("\ncells per cell type x donor:\n")
print(table(sc_d$cell_type, sc_d$donor_id))

cat("\nfilling sparse cell type x donor combinations\n")
sc_d <- fill_missing_donor_cells(sc_d, "cell_type", "donor_id",
                                 n_min = N_MIN_PER_DONOR)

sc_d$cell_type <- as.character(sc_d$cell_type)
sc_d$donor_id  <- as.character(sc_d$donor_id)

cat("\nreference after filling:", nrow(sc_d), "genes x", ncol(sc_d), "cells\n")
ct_tab <- table(sc_d$cell_type, sc_d$donor_id)
print(ct_tab)

if (any(ct_tab < N_MIN_PER_DONOR)) {
  zp <- which(ct_tab < N_MIN_PER_DONOR, arr.ind = TRUE)
  cat("\nWARNING: combinations still below", N_MIN_PER_DONOR, "cells:\n")
  print(data.frame(cell_type = rownames(ct_tab)[zp[, 1]],
                   donor_id = colnames(ct_tab)[zp[, 2]],
                   n = ct_tab[zp],
                   row.names = NULL))
}

cat("\nfinal assay class:", class(sc_d[["RNA"]])[1], "\n")
cat("final layers:", paste(SeuratObject::Layers(sc_d[["RNA"]]), collapse = ", "),
    "\n")

sce <- tryCatch(Seurat::as.SingleCellExperiment(sc_d),
                error = function(e) {
                  stop("as.SingleCellExperiment failed: ", conditionMessage(e))
                })

reducedDims(sce) <- list()
altExps(sce)     <- list()
colData(sce)$cell_type <- as.character(colData(sce)$cell_type)
colData(sce)$donor_id  <- as.character(colData(sce)$donor_id)

cat("as.SingleCellExperiment check passed:", ncol(sce), "cells\n")

rm(sc_d); gc(verbose = FALSE)

select_ct <- sort(unique(colData(sce)$cell_type))
cat("cell types (", length(select_ct), "): ",
    paste(select_ct, collapse = ", "), "\n", sep = "")

cat("ref genes e.g.:", paste(head(rownames(sce), 3), collapse = ", "), "\n")

all_preds    <- list()
all_metrics  <- list()
run_status   <- list()
mismatch_log <- list()

cat("\noverwrite existing output:", OVERWRITE, "\n")

for (k in seq_along(bulk_files)) {
  ds <- dataset_names[k]
  cat("\n==================  ", ds, "  ==================\n", sep = "")

  tsv_file <- file.path(pred_dir, paste0(ds, "_music.tsv"))
  rds_file <- file.path(pred_dir, paste0(ds, "_music.rds"))
  raw_file <- file.path(raw_dir,  paste0(ds, "_music_result.rds"))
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
    expr <- sanitise_bulk(bulk$expr, ds)
    gt   <- bulk$gt

    mm <- report_celltype_mismatch(select_ct, colnames(gt))
    if (!is.null(mm)) mismatch_log[[ds]] <- cbind(dataset = ds, mm)

    common_genes <- intersect(rownames(expr), rownames(sce))
    cat("  shared genes: ", length(common_genes), "  (bulk ", nrow(expr),
        " / ref ", nrow(sce), ")\n", sep = "")
    if (length(common_genes) < 50)
      stop(ds, ": only ", length(common_genes), " shared genes")

    expr_k <- expr[common_genes, , drop = FALSE]
    sce_k  <- sce[common_genes, ]

    est <- music_prop(bulk.mtx = expr_k, sc.sce = sce_k,
                      clusters = "cell_type", samples = "donor_id",
                      select.ct = select_ct, verbose = TRUE)

    m <- as.matrix(est$Est.prop.weighted)

    write_output(saveRDS, est, raw_file)
    write_output(saveRDS, m,   rds_file)
    d <- write_props(m, tsv_file)

    if (!is.null(est$Est.prop.allgene))
      write_props(as.matrix(est$Est.prop.allgene),
                  file.path(pred_dir, paste0(ds, "_music_nnls.tsv")))

    mets <- prop_metrics(m, gt)
    if (!is.null(mets)) {
      write_output(saveRDS, mets, met_file)
      cat(sprintf("  overall r = %.3f | RMSE = %.4f | shared types = %d\n",
                  mets$overall_r, mets$overall_rmse, mets$n_shared_celltypes))
    } else {
      cat("  no usable ground truth - metrics skipped\n")
    }

    cat(sprintf("  %s: %d x %d  [%s]\n", ds, d[1], d[2],
                paste(colnames(m), collapse = ", ")))

    rm(est, expr, expr_k, sce_k, bulk); gc(verbose = FALSE)

    list(prop = m, mets = mets, dim = d)

  }, error = function(e) {
    warning(ds, ": MuSiC failed - ", conditionMessage(e))
    NULL
  })

  if (!is.null(res)) {
    all_preds[[ds]] <- res$prop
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

write_output(saveRDS, all_preds,   file.path(out_base, paste0("all_music_predictions", task_tag, ".rds")))
write_output(saveRDS, all_metrics, file.path(out_base, paste0("all_music_metrics", task_tag, ".rds")))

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
