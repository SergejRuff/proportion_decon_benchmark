rm(list = ls())

suppressPackageStartupMessages({
  library(MuSiC)
  library(SingleCellExperiment)
  library(Seurat)
  library(SeuratObject)
})

set.seed(0)

source("bench_helpers.R")

METHOD          <- "music"
CELLTYPE_COL    <- "cell_type"
PATIENT_COL     <- "donor_id"
N_MIN_PER_DONOR <- 3L
OVERWRITE       <- FALSE

task <- read_task()
ds   <- task$dataset

pred_dir <- method_dir(task, METHOD, "predictions")
raw_dir  <- method_dir(task, METHOD, "raw")
met_dir  <- method_dir(task, METHOD, "metrics")

tsv_file <- file.path(pred_dir, paste0(ds, "_music.tsv"))
rds_file <- file.path(pred_dir, paste0(ds, "_music.rds"))
raw_file <- file.path(raw_dir,  paste0(ds, "_music_result.rds"))
met_file <- file.path(met_dir,  paste0(ds, "_metrics.rds"))

if (already_done(tsv_file, OVERWRITE)) quit(save = "no", status = 0)

collapse_dupe_genes <- function(m) {
  m <- as.matrix(m)
  base <- sub("\\.[0-9]+$", "", rownames(m))
  n_dup <- sum(duplicated(base))
  if (n_dup == 0L) {
    rownames(m) <- base
    return(m)
  }
  log_msg("collapsing %d duplicate symbol rows -> %d unique", n_dup,
          length(unique(base)))
  v <- apply(m, 1, function(x) var(x, na.rm = TRUE))
  v[!is.finite(v)] <- -Inf
  ord <- order(base, -v)
  m <- m[ord, , drop = FALSE]
  base <- base[ord]
  m <- m[!duplicated(base), , drop = FALSE]
  rownames(m) <- base[!duplicated(base)]
  m
}

sanitise_bulk <- function(X) {
  X <- collapse_dupe_genes(X)

  keep_g <- rowSums(X) > 0
  if (!all(keep_g)) {
    log_msg("dropping %d all-zero gene(s)", sum(!keep_g))
    X <- X[keep_g, , drop = FALSE]
  }

  keep_s <- colSums(X) > 0
  if (!all(keep_s)) {
    log_msg("dropping %d zero-sum sample(s): %s", sum(!keep_s),
            paste(colnames(X)[!keep_s], collapse = ", "))
    X <- X[, keep_s, drop = FALSE]
  }

  log_msg("after cleaning: %d genes x %d samples, range %.2f to %.2f",
          nrow(X), ncol(X), min(X), max(X))

  X
}

fill_missing_donor_cells <- function(obj, ct_col, donor_col, n_min = 3L,
                                     seed = 0) {
  ct  <- as.character(obj[[ct_col]][, 1])
  don <- as.character(obj[[donor_col]][, 1])
  tab <- table(ct, don)

  need <- which(tab < n_min, arr.ind = TRUE)

  if (!nrow(need)) {
    log_msg("all cell type x donor combinations already have at least %d cells",
            n_min)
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

    pick <- pool[sample.int(length(pool), n_min - have, replace = TRUE)]
    add_idx <- c(add_idx, pick)
    add_don <- c(add_don, rep(d, length(pick)))
  }

  if (!length(add_idx)) return(obj)

  log_msg("adding %d pseudo-cells to sparse cell type x donor combinations",
          length(add_idx))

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

res <- tryCatch({

  sc_d <- readRDS(task$sc_rds)

  log_msg("reference before preparation: %d genes x %d cells", nrow(sc_d), ncol(sc_d))

  sc_d <- as_v3_assay(sc_d)

  stopifnot(all(c(CELLTYPE_COL, PATIENT_COL) %in% colnames(sc_d[[]])))

  sc_d$cell_type <- as.character(sc_d[[CELLTYPE_COL]][, 1])
  sc_d$donor_id  <- as.character(sc_d[[PATIENT_COL]][, 1])

  keep <- !is.na(sc_d$cell_type) & nzchar(sc_d$cell_type)
  if (!all(keep)) {
    log_msg("dropping %d cells without a cell type label", sum(!keep))
    sc_d <- sc_d[, keep]
  }

  sc_d <- fill_missing_donor_cells(sc_d, "cell_type", "donor_id",
                                   n_min = N_MIN_PER_DONOR)

  sc_d$cell_type <- as.character(sc_d$cell_type)
  sc_d$donor_id  <- as.character(sc_d$donor_id)

  ct_tab <- table(sc_d$cell_type, sc_d$donor_id)
  print(ct_tab)

  if (any(ct_tab < N_MIN_PER_DONOR)) {
    log_msg("WARNING: %d cell type x donor combinations still below %d cells",
            sum(ct_tab < N_MIN_PER_DONOR), N_MIN_PER_DONOR)
  }

  sce <- Seurat::as.SingleCellExperiment(sc_d)

  reducedDims(sce) <- list()
  altExps(sce)     <- list()
  colData(sce)$cell_type <- as.character(colData(sce)$cell_type)
  colData(sce)$donor_id  <- as.character(colData(sce)$donor_id)

  rm(sc_d); gc(verbose = FALSE)

  select_ct <- sort(unique(colData(sce)$cell_type))
  log_msg("cell types (%d): %s", length(select_ct), paste(select_ct, collapse = ", "))

  bulk <- load_bulk(task$test_rds)
  expr <- sanitise_bulk(bulk$expr)

  common_genes <- intersect(rownames(expr), rownames(sce))
  log_msg("shared genes: %d (bulk %d / ref %d)", length(common_genes),
          nrow(expr), nrow(sce))

  if (length(common_genes) < 50) stop("only ", length(common_genes), " shared genes")

  est <- music_prop(bulk.mtx = expr[common_genes, , drop = FALSE],
                    sc.sce = sce[common_genes, ],
                    clusters = "cell_type", samples = "donor_id",
                    select.ct = select_ct, verbose = TRUE)

  m <- as.matrix(est$Est.prop.weighted)

  saveRDS(est, raw_file)
  saveRDS(m,   rds_file)
  d <- write_props(m, tsv_file)

  if (!is.null(est$Est.prop.allgene)) {
    write_props(as.matrix(est$Est.prop.allgene),
                file.path(pred_dir, paste0(ds, "_music_nnls.tsv")))
  }

  mets <- save_metrics(m, bulk$gt, met_file)

  log_msg("%s: %d x %d [%s]", ds, d[1], d[2], paste(colnames(m), collapse = ", "))

  list(dim = d, mets = mets)

}, error = function(e) {
  write_status(task, METHOD, "failed", error = conditionMessage(e))
  stop(ds, ": MuSiC failed -- ", conditionMessage(e), call. = FALSE)
})

write_status(task, METHOD, "complete", mets = res$mets,
             n_samples = res$dim[1], n_celltypes = res$dim[2])
