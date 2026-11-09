PROJ <- "/mnt/ceph-hdd/cold/nhr_ni_starter_26854/bulk_deconvolution"

COVID_ROOT <- file.path(PROJ, "data/data_derived/covid_immune_atlas")

# Source single-cell references. All pseudobulks of this benchmark are
# simulated from these with the fixed quasar_sim_bulk (see assert_fixed_simulator).
SC_TRAIN <- file.path(COVID_ROOT, "rdsfiles/sc_data/train_cov_imm.RDS")
SC_TEST  <- file.path(COVID_ROOT, "rdsfiles/sc_data/test_cov_imm.RDS")

# v2: regenerated after fixing the length-1 pool bug in quasar_sim_bulk.
# Old data/results under missing_rare_permutation/ are left untouched.
BENCH_DATA <- file.path(COVID_ROOT, "missing_rare_permutation_v2")
BENCH_OUT  <- file.path(PROJ, "output/missing_rare_permutation_v2")

BENCHMARKS <- c("baseline", "noise", "missing", "rare", "shift")

# Shared base data (written by 00_make_base_data.R)
BASE_DIR        <- file.path(BENCH_DATA, "base")
BASE_SC_TRAIN   <- file.path(BASE_DIR, "sc_train.RDS")
BASE_SC_TEST    <- file.path(BASE_DIR, "sc_test.RDS")
BASE_TRAIN_RDS  <- file.path(BASE_DIR, "train_bulk.rds")
BASE_TRAIN_H5AD <- file.path(BASE_DIR, "train_bulk.h5ad")
BASE_TEST_RDS   <- file.path(BASE_DIR, "baseline_test.rds")
BASE_TEST_H5AD  <- file.path(BASE_DIR, "baseline_test.h5ad")
RARE_BASE_RDS   <- file.path(BASE_DIR, "baseline_rare.rds")
RARE_BASE_H5AD  <- file.path(BASE_DIR, "baseline_rare.h5ad")

CELLTYPE_COL <- "cell_type"
PATIENT_COL  <- "donor_id"

# Simulation settings shared by all benchmarks (one run each)
SEED                     <- 100L
TRAIN_CELLS_PER_BULK     <- 500L   # same as the missing-reference training sets
TEST_N_SAMPLES           <- 1000L
TEST_CELLS_PER_BULK      <- 100L
RARE_N_SAMPLES           <- 1000L
RARE_CELLS_PER_BULK      <- 1000L
MIN_CELLS_PER_DONOR_TYPE <- 10L    # smaller donor x cell-type pools are dropped

# Completed benchmark results are immutable.
OVERWRITE <- FALSE

manifest_path <- function(benchmark) {
  file.path(BENCH_DATA, paste0("manifest_", benchmark, ".tsv"))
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
  assert_fixed_simulator()
}

# quasar_sim_bulk used sample(pool, n) which, for a donor with exactly one
# cell of a type, draws from 1:pool (random cells of any type) while the
# ground truth still counts them as that type. Refuse to simulate with an
# unfixed copy of the simulator.
assert_fixed_simulator <- function() {
  # The single "A" cell sits in column 4: an unfixed simulator draws from 1:4
  # (mostly "B" cells) or returns unnamed picks, and the check below fails.
  counts <- Matrix::sparseMatrix(i = 1:4, j = 1:4, x = 10, dims = c(4L, 4L),
                                 dimnames = list(paste0("g", 1:4), paste0("c", 1:4)))
  meta <- data.frame(cell_type = c("B", "B", "B", "A"),
                     donor_id  = c("d1", "d1", "d1", "d1"),
                     row.names = colnames(counts))
  sim <- suppressMessages(quasar_sim_bulk(
    counts, meta, n_bulk_samples = 20L, cells_per_bulk = 50L,
    cell_type_column = "cell_type", patient_id_column = "donor_id",
    sparse = FALSE, seet = 1L, return_used_samples = TRUE, verbose = FALSE))
  ok <- tryCatch({
    check_pseudobulk(sim, counts, setNames(meta$cell_type, rownames(meta)), "simulator self-test")
    TRUE
  }, error = function(e) FALSE)
  if (!ok) stop("quasar_sim_bulk in ", file.path(PROJ, "code/quasar_method/quasar_workflow/R"),
                " still has the length-1 pool sampling bug. Copy the fixed ",
                "quasar_sim_bulk.R (pool[sample.int(length(pool), nct, replace = TRUE)]) first.")
  invisible(TRUE)
}

# Remove cells of donor x cell-type groups smaller than min_cells. In donor
# mode, quasar_sim_bulk would otherwise build pseudobulks from a handful of
# cells repeated many times; it falls back to other donors' cells instead.
filter_small_donor_groups <- function(sc, min_cells = MIN_CELLS_PER_DONOR_TYPE) {
  ct    <- as.character(sc[[CELLTYPE_COL]][, 1])
  donor <- as.character(sc[[PATIENT_COL]][, 1])
  keep  <- !is.na(ct) & nzchar(ct)
  group <- paste(donor, ct, sep = " | ")
  size  <- table(group[keep])
  small <- names(size)[size < min_cells]
  if (length(small)) {
    log_msg("dropping %d cells in %d donor x cell-type groups with < %d cells",
            sum(group %in% small & keep), length(small), min_cells)
  }
  sc[, keep & !group %in% small]
}

# Every generated pseudobulk must (1) equal the summed counts of its logged
# cells and (2) have ground-truth proportions that match the true cell types
# of those cells.
pseudobulk_cell_ids <- function(pb) {
  lapply(pb$used_samples_by_ct, function(x) {
    ids <- unlist(lapply(x, names), use.names = FALSE)
    if (length(ids) != sum(lengths(x))) stop("used_samples_by_ct has unnamed picks")
    ids
  })
}

check_pseudobulk <- function(pb, counts, cell_types, label) {
  Y   <- pb$bulk_expression_profiles
  gt  <- as.matrix(pb$ground_truth_proportions)
  ids <- pseudobulk_cell_ids(pb)
  n   <- length(ids)
  if (n != ncol(Y) || n != nrow(gt)) stop(label, ": sample counts disagree")
  claimed <- lapply(pb$used_samples_by_ct, function(x) rep(names(x), lengths(x)))
  true_ct <- lapply(ids, function(i) unname(cell_types[i]))
  bad <- sum(mapply(function(a, b) any(a != b), claimed, true_ct))
  if (bad) stop(label, ": ", bad, " samples contain cells of a different type than labelled")
  observed <- t(vapply(true_ct, function(t) as.numeric(table(factor(t, levels = colnames(gt)))),
                       numeric(ncol(gt))))
  if (max(abs(observed / rowSums(observed) - gt)) > 1e-12) {
    stop(label, ": ground-truth proportions differ from the sampled cell types")
  }
  S <- Matrix::sparseMatrix(i = match(unlist(ids), colnames(counts)),
                            j = rep.int(seq_len(n), lengths(ids)), x = 1,
                            dims = c(ncol(counts), n))
  rebuilt <- as.matrix(counts[rownames(Y), , drop = FALSE] %*% S)
  diff <- max(abs(rebuilt - Y))
  if (diff != 0) stop(label, ": bulk differs from summed counts of its cells (max ", diff, ")")
  log_msg("%s: %d pseudobulks verified (cell types and summed counts)", label, n)
  invisible(TRUE)
}

sc_counts <- function(sc) SeuratObject::LayerData(sc, assay = "RNA", layer = "counts")
sc_celltypes <- function(sc) setNames(as.character(sc[[CELLTYPE_COL]][, 1]), colnames(sc))

# Rarity simulator. With level = NULL it draws an ordinary Dirichlet mixture
# over all cell types (rarity baseline); otherwise one randomly designated
# cell type per sample is fixed at `level`.
sim_rare_bulk <- function(counts, cell_types, donors, level, n_samples,
                          cells_per_bulk, seed, dirich_alpha = 1) {
  set.seed(seed)
  cts <- sort(unique(cell_types))
  K   <- length(cts)
  rare_ct <- sample(rep_len(cts, n_samples))
  chosen  <- sample(unique(donors), n_samples, replace = TRUE)

  if (!is.null(level)) {
    n_rare <- round(level * cells_per_bulk)
    if (n_rare < 1L || abs(n_rare - level * cells_per_bulk) > 1e-8) {
      stop("level ", level, " is not a whole number of cells at ", cells_per_bulk, " cells per bulk")
    }
  }

  idx_ct       <- split(seq_along(cell_types), factor(cell_types, levels = cts))
  idx_ct_donor <- lapply(idx_ct, function(i) split(i, donors[i]))

  alloc <- matrix(0L, nrow = K, ncol = n_samples, dimnames = list(cts, NULL))
  picks <- vector("list", n_samples)
  used  <- vector("list", n_samples)

  for (s in seq_len(n_samples)) {
    if (is.null(level)) {
      w <- rgamma(K, shape = dirich_alpha)
      alloc[, s] <- rmultinom(1L, cells_per_bulk, w / sum(w))[, 1]
    } else {
      r <- match(rare_ct[s], cts)
      w <- rgamma(K - 1L, shape = dirich_alpha)
      alloc[r, s]  <- n_rare
      alloc[-r, s] <- rmultinom(1L, cells_per_bulk - n_rare, w / sum(w))[, 1]
    }
    used[[s]] <- lapply(setNames(seq_len(K), cts), function(k) {
      if (alloc[k, s] == 0L) return(integer(0))
      pool <- idx_ct_donor[[k]][[chosen[s]]]
      if (is.null(pool) || !length(pool)) pool <- idx_ct[[k]]
      pool[sample.int(length(pool), alloc[k, s], replace = TRUE)]
    })
    picks[[s]] <- unlist(used[[s]], use.names = FALSE)
  }

  S <- Matrix::sparseMatrix(i = unlist(picks, use.names = FALSE),
                            j = rep.int(seq_len(n_samples), lengths(picks)),
                            x = 1, dims = c(ncol(counts), n_samples))
  ids  <- paste0("sample_", seq_len(n_samples))
  bulk <- as.matrix(counts %*% S)
  dimnames(bulk) <- list(rownames(counts), ids)
  gt <- t(sweep(alloc, 2, colSums(alloc), "/"))
  rownames(gt) <- ids
  used <- lapply(used, function(u) lapply(u, function(i) setNames(i, colnames(counts)[i])))

  list(
    bulk_expression_profiles = bulk,
    ground_truth_proportions = gt,
    cells_per_sample         = setNames(colSums(alloc), ids),
    used_samples_by_ct       = used,
    rare_celltype            = setNames(rare_ct, ids),
    rare_level               = if (is.null(level)) NA_real_ else level,
    bulk_patient_metadata    = data.frame(sample_id = ids, patient_id = chosen,
                                          rare_celltype = rare_ct,
                                          rare_level = if (is.null(level)) NA_real_ else level)
  )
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

# Writes the manifest once. An existing manifest is kept if identical and
# never silently replaced, because task IDs map to finished results.
write_manifest <- function(rows, benchmark) {
  m <- do.call(rbind, lapply(rows, as.data.frame, stringsAsFactors = FALSE))
  m$task_id   <- seq_len(nrow(m)) - 1L
  m$benchmark <- benchmark
  m <- m[, MANIFEST_COLS]

  f <- manifest_path(benchmark)
  if (file.exists(f)) {
    old <- read.delim(f, stringsAsFactors = FALSE, check.names = FALSE)
    same <- identical(names(old), names(m)) && nrow(old) == nrow(m) &&
      all(vapply(names(m), function(k) identical(as.character(old[[k]]),
                                               as.character(m[[k]])), logical(1)))
    if (same) {
      log_msg("unchanged %s manifest retained: %s", benchmark, f)
      return(invisible(m))
    }
    if (!OVERWRITE) stop("Existing ", benchmark, " manifest differs; refusing to replace task IDs: ", f)
  }
  write.table(m, f, sep = "\t", quote = FALSE, row.names = FALSE)
  log_msg("manifest with %d tasks written: %s", nrow(m), f)
  invisible(m)
}

manifest_row <- function(scenario, dataset, test_rds, test_h5ad,
                         train_rds = BASE_TRAIN_RDS, train_h5ad = BASE_TRAIN_H5AD,
                         sc_rds = BASE_SC_TRAIN) {
  list(scenario = scenario, run = 1L, dataset = dataset,
       train_rds = train_rds, train_h5ad = train_h5ad, sc_rds = sc_rds,
       test_rds = test_rds, test_h5ad = test_h5ad)
}

require_base_data <- function() {
  need <- c(BASE_SC_TRAIN, BASE_SC_TEST, BASE_TRAIN_RDS, BASE_TRAIN_H5AD,
            BASE_TEST_RDS, BASE_TEST_H5AD)
  if (!all(file.exists(need))) {
    stop("Base data missing; run 00_make_base_data.R first:\n  ",
         paste(need[!file.exists(need)], collapse = "\n  "))
  }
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
