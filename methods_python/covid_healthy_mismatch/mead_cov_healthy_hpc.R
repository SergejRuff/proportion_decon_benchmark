rm(list = ls())

suppressPackageStartupMessages({
  library(MEAD)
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

out_base <- file.path(PROJ, "output/mead_cov_healthy_mismatch")

pred_dir <- file.path(out_base, "mead_predictions")
r1_dir   <- file.path(out_base, "R1")
met_dir  <- file.path(out_base, "metrics")
tsv_base <- file.path(out_base, "predictions")
tsv_mean <- file.path(tsv_base, "mean")
tsv_se   <- file.path(tsv_base, "standard_error")

dir.create(pred_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(r1_dir,   recursive = TRUE, showWarnings = FALSE)
dir.create(met_dir,  recursive = TRUE, showWarnings = FALSE)
dir.create(tsv_mean, recursive = TRUE, showWarnings = FALSE)
dir.create(tsv_se,   recursive = TRUE, showWarnings = FALSE)

CI_LEVELS <- c(0.95, 0.90, 0.80)
N_PSEUDO  <- 3L
# Default: preserve existing results. Set OVERWRITE=TRUE to replace them.
OVERWRITE <- identical(toupper(trimws(Sys.getenv("OVERWRITE", "FALSE"))), "TRUE")

write_output <- function(writer, object, file, ...) {
  if (is.character(file) && length(file) == 1L &&
      file.exists(file) && !OVERWRITE) return(invisible(NULL))
  writer(object, file, ...)
}

for (lv in as.character(CI_LEVELS * 100)) {
  dir.create(file.path(tsv_base, lv, "lower"), recursive = TRUE, showWarnings = FALSE)
  dir.create(file.path(tsv_base, lv, "upper"), recursive = TRUE, showWarnings = FALSE)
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

fill_na <- function(ci, p_hat) {
  ci <- as.matrix(ci)
  na_idx <- is.na(ci)
  ci[na_idx] <- as.matrix(p_hat)[na_idx]
  list(mat = ci, n_na = sum(na_idx))
}

expected_tsv <- function(ds) {
  ci_paths <- unlist(lapply(as.character(CI_LEVELS * 100), function(lv) {
    setNames(
      c(file.path(tsv_base, lv, "lower", paste0(ds, "_mead_ci", lv, "_lower.tsv")),
        file.path(tsv_base, lv, "upper", paste0(ds, "_mead_ci", lv, "_upper.tsv"))),
      c(paste0("ci", lv, "_lower"), paste0("ci", lv, "_upper"))
    )
  }))

  c(mean = file.path(tsv_mean, paste0(ds, "_mead_mean.tsv")),
    standard_error = file.path(tsv_se, paste0(ds, "_mead_se.tsv")),
    ci_paths)
}

tsv_status <- function(ds) {
  f  <- expected_tsv(ds)
  sz <- file.size(f)
  ok <- file.exists(f) & !is.na(sz) & sz > 0
  names(ok) <- names(f)
  attr(ok, "files") <- f
  ok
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

complete_design_by_bootstrap <- function(sce, n_pseudo = 3L, seed = 0) {
  ind <- as.character(colData(sce)$individual)
  ct  <- as.character(colData(sce)$cell_type)
  tab <- table(cell_type = ct, individual = ind)
  message("  cells per (cell_type x individual) [before]:"); print(tab)

  set.seed(seed); adds <- list(); gi <- 0L
  for (k in rownames(tab)) for (i in colnames(tab)) {
    have <- tab[k, i]; if (have >= n_pseudo) next
    need <- n_pseudo - have
    pool <- which(ct == k & ind != i)
    if (length(pool) == 0L) {
      warning("  cannot complete (", k, " x ", i, "): no '", k, "' cells elsewhere"); next
    }
    pick <- pool[sample.int(length(pool), need, replace = TRUE)]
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

mead_metrics <- function(p_hat, gt_full, ci_list) {
  if (is.null(gt_full)) return(NULL)

  ct <- intersect(colnames(p_hat), colnames(gt_full))
  sm <- intersect(rownames(p_hat), rownames(gt_full))
  if (length(sm) == 0L && nrow(p_hat) == nrow(gt_full)) {
    rownames(gt_full) <- rownames(p_hat); sm <- rownames(p_hat)
  }
  if (length(ct) < 2L || length(sm) < 1L) return(NULL)

  P <- p_hat[sm, ct, drop = FALSE]
  G <- as.matrix(gt_full[sm, ct, drop = FALSE])

  coverage <- sapply(ci_list, function(ci)
    mean(G >= ci$ci_l[sm, ct, drop = FALSE] & G <= ci$ci_r[sm, ct, drop = FALSE], na.rm = TRUE))
  ci_width <- sapply(ci_list, function(ci)
    mean(ci$ci_r[sm, ct, drop = FALSE] - ci$ci_l[sm, ct, drop = FALSE], na.rm = TRUE))

  list(cell_types = ct, samples = sm,
       n_shared_celltypes = length(ct),
       unmatched_gt_mass = mean(rowSums(as.matrix(gt_full[sm, , drop = FALSE])) -
                                  rowSums(G)),
       overall_rmse = sqrt(mean((P - G)^2)),
       overall_r    = suppressWarnings(cor(as.vector(P), as.vector(G))),
       per_ct_r     = sapply(ct, function(k) suppressWarnings(cor(P[, k], G[, k]))),
       per_ct_rmse  = sqrt(colMeans((P - G)^2)),
       per_sample_rmse = sqrt(rowMeans((P - G)^2)),
       ci_coverage  = coverage, mean_ci_width = ci_width)
}

sc_all <- readRDS(sc_ref)

message("reference: ", sc_ref)
message("Reference before preparation: ", nrow(sc_all), " genes x ",
        ncol(sc_all), " cells")

message("\nchecking assay format")
sc_all <- as_v3_assay(sc_all)

stopifnot(all(c(CELLTYPE_COL, PATIENT_COL) %in% colnames(sc_all[[]])))

sc_all$cell_type  <- as.character(sc_all[[CELLTYPE_COL]][, 1])
sc_all$individual <- as.character(sc_all[[PATIENT_COL]][, 1])

keep <- !is.na(sc_all$cell_type) & nzchar(sc_all$cell_type)
if (!all(keep)) {
  message("dropping ", sum(!keep), " cells without a cell type label")
  sc_all <- sc_all[, keep]
}

message("Reference: ", nrow(sc_all), " genes x ", ncol(sc_all), " cells")
message("Reference individuals: ",
        paste(sort(unique(sc_all$individual)), collapse = ", "))

ct_tab <- table(sc_all$cell_type, sc_all$individual)
print(ct_tab)

ref_celltypes <- sort(unique(sc_all$cell_type))

thin <- which(ct_tab < N_PSEUDO, arr.ind = TRUE)
if (nrow(thin)) {
  message("\ncell type x individual combinations with fewer than ", N_PSEUDO,
          " cells (these will be bootstrapped):")
  print(data.frame(cell_type = rownames(ct_tab)[thin[, 1]],
                   individual = colnames(ct_tab)[thin[, 2]],
                   n = ct_tab[thin],
                   row.names = NULL))
}

bulk_files <- list.files(bulk_dir, pattern = "\\.rds$", full.names = TRUE,
                         ignore.case = TRUE)

if (length(bulk_files) != 10L) stop("Expected 10 .rds bulk files in ", bulk_dir, "; found ", length(bulk_files))

bulk_idx <- suppressWarnings(as.numeric(gsub("\\D", "", basename(bulk_files))))
bulk_files <- bulk_files[order(bulk_idx, basename(bulk_files), na.last = TRUE)]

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

all_preds    <- list()
all_R1       <- list()
all_metrics  <- list()
na_report    <- list()
run_status   <- list()
mismatch_log <- list()

message("\nOverwrite existing output: ", OVERWRITE)

for (bf in bulk_files) {
  ds <- tools::file_path_sans_ext(basename(bf))
  message("\n==================  ", ds, "  ==================")

  st <- tsv_status(ds)

  if (all(st) && !isTRUE(OVERWRITE)) {
    message("  all ", length(st), " TSVs present -- skipping")

    pred_file <- file.path(pred_dir, paste0(ds, "_mead_predictions.rds"))
    r1_file   <- file.path(r1_dir,   paste0(ds, "_R1_per_sample.rds"))
    met_file  <- file.path(met_dir,  paste0(ds, "_metrics.rds"))

    if (file.exists(pred_file)) all_preds[[ds]]   <- readRDS(pred_file)
    if (file.exists(r1_file))   all_R1[[ds]]      <- readRDS(r1_file)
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

    bulk <- load_bulk(bf)
    expr <- bulk$expr
    gt   <- bulk$gt

    message("  bulk: ", nrow(expr), " genes x ", ncol(expr), " samples")

    keep_s <- colSums(expr) > 0
    if (!all(keep_s)) {
      message("  dropping ", sum(!keep_s), " zero-sum sample(s)")
      expr <- expr[, keep_s, drop = FALSE]
    }

    if (is.null(gt)) {
      use_ct <- ref_celltypes
      message("  no ground truth in file; using all ", length(use_ct),
              " reference cell types")
    } else {
      shared   <- intersect(ref_celltypes, colnames(gt))
      miss_ref <- setdiff(colnames(gt), ref_celltypes)
      extra    <- setdiff(ref_celltypes, colnames(gt))

      message("  cell types shared reference/ground truth: ", length(shared))
      if (length(miss_ref))
        message("  ground truth types absent from the healthy reference: ",
                paste(miss_ref, collapse = ", "))
      if (length(extra))
        message("  reference types absent from the ground truth: ",
                paste(extra, collapse = ", "))

      mismatch_log[[ds]] <- data.frame(
        dataset = ds,
        missing_from_reference = paste(miss_ref, collapse = ", "),
        missing_from_ground_truth = paste(extra, collapse = ", "),
        n_shared = length(shared), stringsAsFactors = FALSE)

      if (length(shared) < 2)
        stop(ds, ": <2 shared cell types between reference and ground truth")

      use_ct <- ref_celltypes
    }

    message("  reference cell types used (", length(use_ct), "): ",
            paste(use_ct, collapse = ", "))

    sc_d <- sc_all[, sc_all$cell_type %in% use_ct]
    sc_d$cell_type <- as.character(sc_d$cell_type)

    sce <- as.SingleCellExperiment(sc_d)
    common_genes <- intersect(rownames(expr), rownames(sce))
    message("Shared genes: ", length(common_genes),
            "  (bulk ", nrow(expr), " / ref ", nrow(sce), ")")
    if (length(common_genes) < 50)
      stop(ds, ": only ", length(common_genes), " shared genes -- aborting dataset.")
    expr <- expr[common_genes, , drop = FALSE]
    sce  <- sce[common_genes, ]

    stopifnot(all(c("cell_type", "individual") %in% colnames(colData(sce))))
    colData(sce)$cell_type  <- as.character(colData(sce)$cell_type)
    colData(sce)$individual <- as.character(colData(sce)$individual)
    reducedDims(sce) <- list(); altExps(sce) <- list()
    sce <- complete_design_by_bootstrap(sce, n_pseudo = N_PSEUDO, seed = 0)

    R01 <- get_R01(expr, alpha = 0.1)
    fit <- MEAD(expr, sce, R01 = R01)

    F <- unwrap(fit)
    message("  MEAD output: ", if (isS4(fit)) "S4 object" else "list",
            " | fields: ", paste(names(F), collapse = ", "))
    if (is.null(F$p_hat))
      stop("MEAD output has no 'p_hat' field; available: ", paste(names(F), collapse = ", "))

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
        stop("cannot obtain standard errors from MEAD output; fields: ",
             paste(names(F), collapse = ", "))
      }
    }
    dimnames(p_hat_se) <- dimnames(p_hat)

    ci_list <- setNames(lapply(CI_LEVELS, function(l) mead_ci(p_hat, p_hat_se, l)),
                        paste0(CI_LEVELS * 100))
    ci95 <- ci_list[["95"]]; ci90 <- ci_list[["90"]]; ci80 <- ci_list[["80"]]

    R1_per_sample <- extract_R1_per_sample(R01, samp)

    preds <- list(
      dataset = ds, samples = samp, cell_types = colnames(p_hat),
      p_hat = p_hat, p_hat_se = p_hat_se,
      ci = ci_list,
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

    mets <- mead_metrics(p_hat, gt, ci_list)

    write_output(saveRDS, preds,         file.path(pred_dir, paste0(ds, "_mead_predictions.rds")))
    write_output(saveRDS, R1_per_sample, file.path(r1_dir,   paste0(ds, "_R1_per_sample.rds")))
    if (!is.null(mets))
      write_output(saveRDS, mets, file.path(met_dir, paste0(ds, "_metrics.rds")))
    write_output(write.csv, long, file.path(pred_dir, paste0(ds, "_mead_long.csv")), row.names = FALSE)

    write_props(p_hat,    file.path(tsv_mean, paste0(ds, "_mead_mean.tsv")))
    write_props(p_hat_se, file.path(tsv_se,   paste0(ds, "_mead_se.tsv")))

    for (lv in names(ci_list)) {
      lo <- fill_na(ci_list[[lv]]$ci_l, p_hat)
      hi <- fill_na(ci_list[[lv]]$ci_r, p_hat)
      write_props(lo$mat, file.path(tsv_base, lv, "lower",
                                    paste0(ds, "_mead_ci", lv, "_lower.tsv")))
      write_props(hi$mat, file.path(tsv_base, lv, "upper",
                                    paste0(ds, "_mead_ci", lv, "_upper.tsv")))
      na_report[[length(na_report) + 1L]] <- data.frame(
        dataset = ds, ci_level = lv,
        n_samples = nrow(p_hat), n_celltypes = ncol(p_hat),
        n_cells = prod(dim(p_hat)),
        na_ci_l = lo$n_na, na_ci_r = hi$n_na,
        na_p_hat = sum(is.na(p_hat)), na_se = sum(is.na(p_hat_se)),
        stringsAsFactors = FALSE)
    }

    message("  saved predictions/R1/metrics/tsv for ", ds)
    if (!is.null(mets))
      message(sprintf("  overall r = %.3f | RMSE = %.4f | shared types = %d | coverage 95/90/80 = %.2f/%.2f/%.2f",
                      mets$overall_r, mets$overall_rmse, mets$n_shared_celltypes,
                      mets$ci_coverage[["95"]], mets$ci_coverage[["90"]],
                      mets$ci_coverage[["80"]]))

    rm(sce, sc_d, expr); gc(verbose = FALSE)

    list(preds = preds, R1 = R1_per_sample, mets = mets)

  }, error = function(e) {
    warning(ds, ": MEAD failed -- ", conditionMessage(e)); NULL
  })

  if (!is.null(res)) {
    all_preds[[ds]]   <- res$preds
    all_R1[[ds]]      <- res$R1
    if (!is.null(res$mets)) all_metrics[[ds]] <- res$mets
  }

  st_after <- tsv_status(ds)

  run_status[[length(run_status) + 1L]] <- data.frame(
    dataset = ds,
    status = if (is.null(res)) "failed" else "complete",
    n_tsv_present = sum(st_after), n_tsv_expected = length(st_after),
    stringsAsFactors = FALSE)

  gc(verbose = FALSE)
}

write_output(saveRDS, all_preds,   file.path(out_base, paste0("all_mead_predictions", task_tag, ".rds")))
write_output(saveRDS, all_R1,      file.path(out_base, paste0("all_R1_per_sample", task_tag, ".rds")))
write_output(saveRDS, all_metrics, file.path(out_base, paste0("all_mead_metrics_combined", task_tag, ".rds")))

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
               cov95 = m$ci_coverage[["95"]], cov90 = m$ci_coverage[["90"]],
               cov80 = m$ci_coverage[["80"]], stringsAsFactors = FALSE)
  }))
  write_output(write.table, summ, file.path(out_base, paste0("metrics_summary", task_tag, ".tsv")),
              sep = "\t", quote = FALSE, row.names = FALSE)
  cat("\n"); print(summ, row.names = FALSE)
}

if (length(na_report)) {
  na_report <- do.call(rbind, na_report)
  na_file <- file.path(tsv_base, paste0("na_report", task_tag, ".txt"))
  header_needed <- !file.exists(na_file)

  con <- file(na_file, open = if (header_needed) "wt" else "at")
  if (header_needed) {
    writeLines(c("MEAD covid bulk / healthy reference mismatch run - NA report",
                 paste0("reference: ", sc_ref),
                 "NA values in ci_l / ci_r were replaced with the corresponding p_hat estimate.",
                 ""), con)
  }
  writeLines(paste0("# session ", format(Sys.time(), "%Y-%m-%d %H:%M:%S")), con)
  write_output(write.table, na_report, con, sep = "\t", quote = FALSE, row.names = FALSE,
              col.names = header_needed)
  close(con)
  print(na_report)
} else {
  message("\nNo datasets recomputed, NA report unchanged.")
}

cat("\nDone.\n  results: ", out_base, "\n  tsv:     ", tsv_base, "\n", sep = "")
