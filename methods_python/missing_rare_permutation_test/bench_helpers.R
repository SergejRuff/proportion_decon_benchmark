PROJ <- "/mnt/ceph-hdd/cold/nhr_ni_starter_26854/bulk_deconvolution"

COVID_ROOT <- file.path(PROJ, "data/data_derived/covid_immune_atlas")

TRAIN_RDS     <- file.path(COVID_ROOT, "rdsfiles/train_bulk.rds")
TEST_RDS_DIR  <- file.path(COVID_ROOT, "rdsfiles/test")
SC_TRAIN      <- file.path(COVID_ROOT, "rdsfiles/sc_data/train_cov_imm.RDS")
SC_TEST       <- file.path(COVID_ROOT, "rdsfiles/sc_data/test_cov_imm.RDS")
TRAIN_H5AD    <- file.path(COVID_ROOT, "train_test_data/train_bulk.h5ad")
TEST_H5AD_DIR <- file.path(COVID_ROOT, "train_test_data/test")

BENCH_DATA <- file.path(COVID_ROOT, "missing_rare_permutation")
BENCH_OUT  <- file.path(PROJ, "output/missing_rare_permutation")

BENCHMARKS <- c("noise", "missing", "rare")

# Completed benchmark results are immutable, including on noise reruns.
OVERWRITE <- FALSE

manifest_path <- function(benchmark) {
  name <- if (benchmark == "noise") "manifest_noise_decode.tsv" else
    paste0("manifest_", benchmark, ".tsv")
  file.path(BENCH_DATA, name)
}

PATH_COLS     <- c("train_rds", "train_h5ad", "sc_rds", "test_rds", "test_h5ad")
MANIFEST_COLS <- c("task_id", "benchmark", "scenario", "run", "dataset", PATH_COLS)

log_msg <- function(fmt, ...) {
  message("[", format(Sys.time(), "%H:%M:%S"), "] ", sprintf(fmt, ...))
}

source_quasar_io <- function() {
  files <- list.files(file.path(PROJ, "code/quasar_method/quasar_workflow/R"),
                      pattern = "\\.R$", full.names = TRUE)
  invisible(lapply(files, source))
  for (fn in c("quasar_sim_bulk", "quasar_h5adexporter")) {
    if (!exists(fn, mode = "function"))
      stop(fn, "() was not found in the QUASAR workflow")
  }
}

list_test_runs <- function() {
  f <- list.files(TEST_RDS_DIR, pattern = "\\.rds$", full.names = TRUE,
                  ignore.case = TRUE)
  if (!length(f)) stop("No .rds test files found in: ", TEST_RDS_DIR)
  idx <- suppressWarnings(as.numeric(gsub("\\D", "", basename(f))))
  f[order(idx, basename(f), na.last = TRUE)]
}

export_bulk_h5ad <- function(bulk, file, with_fractions = FALSE) {
  m <- bulk$bulk_expression_profiles

  if (is.null(colnames(m))) stop("Bulk matrix has no sample names: ", file)

  obs <- data.frame(sample = colnames(m), row.names = colnames(m),
                    check.names = FALSE)

  fr <- NULL
  if (with_fractions) {
    fr <- as.matrix(bulk$ground_truth_proportions)
    if (nrow(fr) != ncol(m) && ncol(fr) == ncol(m)) fr <- t(fr)
    if (!all(colnames(m) %in% rownames(fr)))
      stop("Not all bulk sample names are present in ground_truth_proportions: ",
           file)
    fr <- fr[colnames(m), , drop = FALSE]
  }

  quasar_h5adexporter(
    object           = m,
    filename         = file,
    obs              = obs,
    fractions        = fr,
    fractions_to     = "obs",
    bulk_orientation = "genes_x_samples",
    overwrite        = TRUE
  )

  invisible(file)
}

write_manifest <- function(rows, benchmark) {
  m <- do.call(rbind, lapply(rows, as.data.frame, stringsAsFactors = FALSE))
  m$task_id   <- seq_len(nrow(m)) - 1L
  m$benchmark <- benchmark
  m <- m[, MANIFEST_COLS]

  f <- manifest_path(benchmark)
  if (benchmark == "noise" && file.exists(f)) {
    old <- read.delim(f, stringsAsFactors = FALSE, check.names = FALSE)
    same <- identical(names(old), names(m)) && nrow(old) == nrow(m) &&
      all(vapply(names(m), function(k) identical(as.character(old[[k]]),
                                               as.character(m[[k]])), logical(1)))
    if (!same) stop("Existing noise manifest differs; refusing to replace task IDs: ", f)
    log_msg("unchanged noise manifest retained: %s", f)
    return(invisible(m))
  }
  write.table(m, f, sep = "\t", quote = FALSE, row.names = FALSE)
  log_msg("manifest with %d tasks written: %s", nrow(m), f)
  invisible(m)
}

read_task <- function(args = commandArgs(trailingOnly = TRUE)) {
  if (!length(args) || !args[1] %in% BENCHMARKS)
    stop("first argument must be one of: ", paste(BENCHMARKS, collapse = ", "))

  benchmark <- args[1]

  task_id <- if (length(args) >= 2L) args[2] else
    Sys.getenv("SLURM_ARRAY_TASK_ID", unset = "")
  task_id <- suppressWarnings(as.integer(task_id))
  if (is.na(task_id)) stop("no array task id given")

  f <- manifest_path(benchmark)
  if (!file.exists(f)) stop("manifest not found: ", f)

  m <- read.delim(f, stringsAsFactors = FALSE, check.names = FALSE)
  row <- m[m$task_id == task_id, , drop = FALSE]
  if (nrow(row) != 1L)
    stop("task ", task_id, " not in ", f, " (", nrow(m), " tasks, 0-",
         nrow(m) - 1L, ")")

  task <- as.list(row)

  log_msg("benchmark %s | task %d | dataset %s", benchmark, task_id,
          task$dataset)
  for (k in PATH_COLS) log_msg("  %-10s %s", k, task[[k]])

  task
}

method_dir <- function(task, method, ...) {
  d <- file.path(BENCH_OUT, task$benchmark, method, ...)
  dir.create(d, recursive = TRUE, showWarnings = FALSE)
  d
}

already_done <- function(file, overwrite = OVERWRITE) {
  done <- file.exists(file)
  if (done) log_msg("output already present, skipping without overwrite: %s", file)
  done
}

outputs_exist <- function(..., label = NULL, overwrite = OVERWRITE) {
  f <- c(...)
  sz <- file.size(f)
  done <- all(file.exists(f) & !is.na(sz) & sz > 0)
  if (done) log_msg("output already present, skipping%s",
                    if (is.null(label)) "" else paste0(": ", label))
  done
}

write_props <- function(mat, file) {
  mat <- as.matrix(mat)
  df <- data.frame(sample = rownames(mat), mat, check.names = FALSE,
                   stringsAsFactors = FALSE)
  write.table(df, file = file, sep = "\t", quote = FALSE,
              row.names = FALSE, col.names = TRUE)
  invisible(dim(mat))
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

as_v3_assay <- function(obj) {
  layers <- SeuratObject::Layers(obj[["RNA"]])

  if (inherits(obj[["RNA"]], "Assay") && identical(layers, "counts")) {
    log_msg("assay already classic Assay with a single counts layer")
    return(obj)
  }

  log_msg("assay class: %s | layers: %s", class(obj[["RNA"]])[1],
          paste(layers, collapse = ", "))

  if (length(grep("^counts", layers)) > 1L) {
    log_msg("joining split layers")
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

  log_msg("converted to: %s | layers: %s", class(out[["RNA"]])[1],
          paste(SeuratObject::Layers(out[["RNA"]]), collapse = ", "))

  rm(cnt); gc(verbose = FALSE)
  out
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
       missing_in_prediction = setdiff(colnames(gt), colnames(p_hat)),
       overall_rmse = sqrt(mean((P - G)^2)),
       overall_r    = suppressWarnings(cor(as.vector(P), as.vector(G))),
       per_ct_r     = sapply(ct, function(k) suppressWarnings(cor(P[, k], G[, k]))),
       per_ct_rmse  = sqrt(colMeans((P - G)^2)),
       per_sample_rmse = sqrt(rowMeans((P - G)^2)))
}

save_metrics <- function(p_hat, gt, file) {
  mets <- prop_metrics(p_hat, gt)
  if (is.null(mets)) {
    log_msg("no usable ground truth, metrics skipped")
    return(NULL)
  }
  saveRDS(mets, file)
  log_msg("overall r = %.3f | RMSE = %.4f", mets$overall_r, mets$overall_rmse)
  mets
}

write_status <- function(task, method, status, mets = NULL, ...) {
  extra <- lapply(list(...), function(v) gsub("[\t\r\n]+", " ", as.character(v)))
  row <- data.frame(task_id = task$task_id, benchmark = task$benchmark,
                    scenario = task$scenario, run = task$run,
                    dataset = task$dataset, method = method, status = status,
                    overall_r = if (is.null(mets)) NA_real_ else mets$overall_r,
                    overall_rmse = if (is.null(mets)) NA_real_ else mets$overall_rmse,
                    stringsAsFactors = FALSE)
  if (length(extra)) row <- cbind(row, as.data.frame(extra, stringsAsFactors = FALSE))

  f <- file.path(method_dir(task, method, "logs"),
                 paste0(task$dataset, "_status.tsv"))
  write.table(row, f, sep = "\t", quote = FALSE, row.names = FALSE)
  print(row, row.names = FALSE)
  invisible(row)
}
