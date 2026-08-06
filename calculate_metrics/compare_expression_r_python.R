#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(data.table)
  library(Matrix)
  library(ragg)
})

# data.table's per-thread buffers inflate RSS well beyond what R reports as
# used. Two threads is plenty here: the cost is dominated by file reads.
data.table::setDTthreads(2L)

PROJ <- "/mnt/ceph-hdd/cold/nhr_ni_starter_26854"

OUT_DIR <- file.path(PROJ, "bulk_deconvolution/output/expression_r_impplots")
OUT_NAME <- "expression_r_python_comparison"

CACHE_DIR <- file.path(OUT_DIR, "cache")

dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)
dir.create(CACHE_DIR, recursive = TRUE, showWarnings = FALSE)

SIG_DIR <- file.path(
  PROJ,
  "bulk_deconvolution/data/data_derived/covid_immune_atlas/sign_matrix"
)
SIG_GLOBAL     <- file.path(SIG_DIR, "global")
SIG_PER_SAMPLE <- file.path(SIG_DIR, "per_sample")

SOURCES <- list(
  tape_overall = list(
    label = "tape_overall",
    layout = "overall",
    truth_mode = "global",
    python = file.path(
      PROJ,
      "bulk_deconvolution/output/tape_cov_10seeds_expr_prop/expression/overall"
    ),
    r = file.path(
      PROJ,
      "bulk_deconvolution/output/r_implementations/tape_10seeds_expr_prop/expression/overall"
    )
  ),
  tape_persample = list(
    label = "tape_persample",
    layout = "per_sample",
    truth_mode = "per_sample",
    python = file.path(
      PROJ,
      "bulk_deconvolution/output/tape_cov_10seeds_expr_prop/expression/per_sample"
    ),
    r = file.path(
      PROJ,
      "bulk_deconvolution/output/r_implementations/tape_10seeds_expr_prop/expression/per_sample"
    )
  ),
  dissect = list(
    label = "dissect",
    layout = "per_sample",
    truth_mode = "per_sample",
    python = file.path(
      PROJ,
      "bulk_deconvolution/output/dissect_cov_10seeds_expr/expression"
    ),
    r = file.path(
      PROJ,
      "bulk_deconvolution/output/r_implementations/dissect_10seeds_default5/expression"
    )
  )
)

MAX_ROWS <- 300L
MAX_GENES <- 4000L
MAX_SCATTER_PER_METHOD <- 40000L

# The ground-truth stage re-reads every prediction file twice, so it uses a
# tighter row cap than the paired comparison.
GT_MAX_ROWS <- 100L
GT_MAX_GENES <- 3000L

# The variability block holds n_seeds^2 difference vectors in memory at once.
VAR_MAX_ROWS <- 100L
VAR_MAX_GENES <- 2000L

# Set TRUE to ignore any cached stage output and recompute from scratch.
FORCE_RECOMPUTE <- FALSE

FIG_W <- 16
FIG_H <- 15
FIG_DPI <- 300

COL_PY <- "#BBBBBB"
COL_R <- "#E69F00"
COL_CROSS <- "#0072B2"
COL_CT <- "#f24d71"
COL_POINT <- "#E69F00"
COL_GRID <- "#E4E4E4"
COL_EDGE <- "#404040"
COL_REF <- "#000000"
COL_SEP <- "#555555"

CEX_AX <- 1.00
CEX_LAB <- 1.15
CEX_XLAB <- 0.95
CEX_TAG <- 1.30
CEX_ANN <- 1.00

set.seed(1)

timestamp <- function() format(Sys.time(), "%Y-%m-%d %H:%M:%S")

log_msg <- function(fmt, ...) {
  message("[", timestamp(), "] ", sprintf(fmt, ...))
}

#' Peak resident memory of this process, in GB, read from /proc.
rss_gb <- function() {
  f <- "/proc/self/status"
  if (!file.exists(f)) return(NA_real_)
  l <- grep("^VmHWM:", readLines(f), value = TRUE)
  if (!length(l)) return(NA_real_)
  as.numeric(gsub("\\D", "", l)) / 1024^2
}

log_mem <- function(tag) {
  log_msg("  [mem] %s: peak RSS %.1f GB", tag, rss_gb())
}

#' Aggressive collection. full = TRUE lets the allocator return pages to the OS,
#' which matters because RSS otherwise grows monotonically across thousands of
#' large transient allocations.
gc_hard <- function() invisible(gc(full = TRUE, verbose = FALSE))

celltype_from_file <- function(path) {
  base <- sub("\\.tsv$", "", basename(path))
  sub(".*_expression_", "", base)
}

list_expression_files <- function(root) {
  if (!dir.exists(root)) return(NULL)

  seed_dirs <- list.files(root, pattern = "^seed_", full.names = TRUE)
  if (length(seed_dirs) == 0L) return(NULL)

  rows <- lapply(seed_dirs, function(sd) {
    seed <- as.integer(sub("^seed_", "", basename(sd)))
    ds_dirs <- list.files(sd, full.names = TRUE)
    ds_dirs <- ds_dirs[file.info(ds_dirs)$isdir]

    if (length(ds_dirs) == 0L) return(NULL)

    data.table::rbindlist(lapply(ds_dirs, function(dd) {
      files <- list.files(dd, full.names = TRUE, pattern = "\\.tsv$")
      files <- files[!grepl("_expression_combined\\.tsv$", files)]
      files <- files[grepl("_expression_", basename(files))]

      if (length(files) == 0L) return(NULL)

      data.frame(
        seed = seed,
        dataset = basename(dd),
        celltype = celltype_from_file(files),
        path = files,
        stringsAsFactors = FALSE
      )
    }))
  })

  out <- data.table::rbindlist(rows)
  if (is.null(out) || nrow(out) == 0L) return(NULL)
  as.data.frame(out, stringsAsFactors = FALSE)
}

read_expression <- function(path) {
  dt <- data.table::fread(path, sep = "\t", header = TRUE,
                          showProgress = FALSE, nThread = 1L)
  ids <- as.character(dt[[1]])
  dt[, 1 := NULL]
  m <- as.matrix(dt)
  storage.mode(m) <- "double"
  rownames(m) <- ids
  rm(dt)
  m
}

#' Read a prediction file and immediately subsample it, so the full matrix is
#' never held longer than necessary.
read_expression_capped <- function(path, max_rows, max_genes) {
  m <- read_expression(path)

  if (nrow(m) > max_rows) {
    m <- m[sort(sample.int(nrow(m), max_rows)), , drop = FALSE]
  }
  if (ncol(m) > max_genes) {
    m <- m[, sort(sample.int(ncol(m), max_genes)), drop = FALSE]
  }

  m
}

# --- row-wise min-max scaling to [0, 1] -------------------------------------
# Applied to every matrix before any metric, so R, Python and the signature
# ground truth sit on one common scale regardless of the units each produced.
normalise01 <- function(M) {
  if (requireNamespace("matrixStats", quietly = TRUE)) {
    mn <- matrixStats::rowMins(M, na.rm = TRUE)
    mx <- matrixStats::rowMaxs(M, na.rm = TRUE)
  } else {
    mn <- apply(M, 1, min, na.rm = TRUE)
    mx <- apply(M, 1, max, na.rm = TRUE)
  }
  d <- mx - mn
  d[!is.finite(d) | d <= 0] <- 1
  out <- (M - mn) / d
  out[!is.finite(out)] <- 0
  out
}

align_pair <- function(A, B) {
  rows <- intersect(rownames(A), rownames(B))
  cols <- intersect(colnames(A), colnames(B))

  if (length(rows) == 0L || length(cols) == 0L) return(NULL)

  list(A = A[rows, cols, drop = FALSE], B = B[rows, cols, drop = FALSE])
}

subsample_pair <- function(pair, max_rows, max_genes) {
  rows <- seq_len(nrow(pair$A))
  cols <- seq_len(ncol(pair$A))

  if (length(rows) > max_rows) rows <- sort(sample(rows, max_rows))
  if (length(cols) > max_genes) cols <- sort(sample(cols, max_genes))

  list(
    A = pair$A[rows, cols, drop = FALSE],
    B = pair$B[rows, cols, drop = FALSE]
  )
}

safe_cor <- function(x, y) {
  if (length(x) < 3L) return(NA_real_)
  if (stats::sd(x) == 0 || stats::sd(y) == 0) return(NA_real_)
  stats::cor(x, y)
}

row_cor <- function(A, B) {
  vapply(seq_len(nrow(A)), function(i) safe_cor(A[i, ], B[i, ]), numeric(1))
}

paired_metrics <- function(A, B, method, layout, dataset, seed, celltype) {
  data.table::data.table(
    method = method, dataset = dataset, seed = seed, celltype = celltype,
    row_id = rownames(A),
    row_type = if (identical(layout, "overall")) "celltype" else "sample",
    cor = row_cor(A, B),
    mae = rowMeans(abs(A - B)),
    rmse = sqrt(rowMeans((A - B)^2))
  )
}

row_medians <- function(M) {
  if (requireNamespace("matrixStats", quietly = TRUE)) {
    matrixStats::rowMedians(M)
  } else {
    apply(M, 1, stats::median)
  }
}

within_pairs <- function(M) {
  if (ncol(M) < 2L) return(rep(NA_real_, nrow(M)))
  ij <- utils::combn(ncol(M), 2)
  D <- matrix(NA_real_, nrow(M), ncol(ij))
  for (k in seq_len(ncol(ij))) {
    D[, k] <- abs(M[, ij[1, k]] - M[, ij[2, k]])
  }
  out <- row_medians(D)
  rm(D)
  out
}

cross_pairs <- function(A, B) {
  D <- matrix(NA_real_, nrow(A), ncol(A) * ncol(B))
  k <- 0L
  for (i in seq_len(ncol(A))) {
    for (j in seq_len(ncol(B))) {
      k <- k + 1L
      D[, k] <- abs(A[, i] - B[, j])
    }
  }
  out <- row_medians(D)
  rm(D)
  out
}

# =============================================================================
# Signature matrices (ground truth)
# =============================================================================

load_signature <- function(dataset, mode) {
  if (identical(mode, "global")) {
    f <- file.path(SIG_GLOBAL,
                   sprintf("%s_global_signature_counts.rds", dataset))
    if (!file.exists(f)) return(NULL)
    return(list(mode = "global", sig = readRDS(f)))
  }

  f <- file.path(SIG_PER_SAMPLE,
                 sprintf("%s_per_sample_signature.rds", dataset))
  if (!file.exists(f)) return(NULL)
  list(mode = "per_sample", sig = readRDS(f))
}

#' Build the truth matrix matching a prediction matrix, row for row.
#'
#' global mode : prediction rows are matched to signature columns by name when
#'               the rows are cell types, otherwise every row is scored against
#'               the file's own cell-type column.
#' per_sample  : each prediction row is a sample; the truth is that sample's
#'               signature column for this cell type.
truth_for_prediction <- function(pred, sigobj, celltype) {
  if (identical(sigobj$mode, "global")) {
    S <- sigobj$sig

    ct <- if (all(rownames(pred) %in% colnames(S))) {
      rownames(pred)
    } else if (celltype %in% colnames(S)) {
      rep(celltype, nrow(pred))
    } else {
      return(NULL)
    }

    genes <- intersect(colnames(pred), rownames(S))
    if (length(genes) < 3L) return(NULL)

    Tm <- t(as.matrix(S[genes, ct, drop = FALSE]))
    rownames(Tm) <- rownames(pred)
    colnames(Tm) <- genes

    return(list(pred = pred[, genes, drop = FALSE], truth = Tm))
  }

  sl <- sigobj$sig$signatures
  ids <- rownames(pred)
  keep <- ids %in% names(sl)
  if (!any(keep)) return(NULL)

  ids <- ids[keep]
  example <- sl[[ids[1]]]

  if (!(celltype %in% colnames(example))) return(NULL)

  genes <- intersect(colnames(pred), rownames(example))
  if (length(genes) < 3L) return(NULL)

  Tm <- matrix(NA_real_, nrow = length(ids), ncol = length(genes),
               dimnames = list(ids, genes))
  for (k in seq_along(ids)) {
    Tm[k, ] <- as.numeric(sl[[ids[k]]][genes, celltype])
  }

  list(pred = pred[ids, genes, drop = FALSE], truth = Tm)
}

truth_metrics <- function(pred, truth, method, impl, dataset, seed, celltype) {
  P <- normalise01(pred)
  G <- normalise01(truth)

  data.table::data.table(
    method = method, impl = impl, dataset = dataset, seed = seed,
    celltype = celltype, row_id = rownames(P),
    cor = row_cor(P, G),
    mae = rowMeans(abs(P - G))
  )
}

# =============================================================================
# Index the available output
# =============================================================================

log_msg("Scanning expression outputs")

available <- list()

for (key in names(SOURCES)) {
  src <- SOURCES[[key]]

  py_index <- list_expression_files(src$python)
  r_index <- list_expression_files(src$r)

  n_py <- if (is.null(py_index)) 0L else nrow(py_index)
  n_r <- if (is.null(r_index)) 0L else nrow(r_index)

  log_msg("%-16s Python: %5d files | R: %5d files", src$label, n_py, n_r)

  if (n_py == 0L || n_r == 0L) {
    log_msg("  skipping %s, one implementation has no output", src$label)
    next
  }

  key_py <- paste(py_index$seed, py_index$dataset, py_index$celltype, sep = "|")
  key_r <- paste(r_index$seed, r_index$dataset, r_index$celltype, sep = "|")

  shared <- intersect(key_py, key_r)

  if (length(shared) == 0L) {
    log_msg("  skipping %s, no matching seed/dataset/celltype pairs", src$label)
    next
  }

  available[[key]] <- list(
    label = src$label,
    layout = src$layout,
    truth_mode = src$truth_mode,
    python = py_index[match(shared, key_py), , drop = FALSE],
    r = r_index[match(shared, key_r), , drop = FALSE]
  )

  log_msg("  %d paired files | %d datasets | %d seeds | %d cell types",
          length(shared),
          length(unique(available[[key]]$python$dataset)),
          length(unique(available[[key]]$python$seed)),
          length(unique(available[[key]]$python$celltype)))
}

if (length(available) == 0L) {
  stop("No method has paired R and Python expression output.")
}

log_msg("Methods available: %s", paste(names(available), collapse = ", "))

# =============================================================================
# Stage caching
#
# Each stage writes its result to an RDS as soon as it completes. A rerun after
# a walltime kill skips whatever already finished, so progress is never lost.
# =============================================================================

cache_path <- function(stage) file.path(CACHE_DIR, paste0(stage, ".rds"))

stage_cached <- function(stage) {
  !FORCE_RECOMPUTE && file.exists(cache_path(stage))
}

read_stage <- function(stage) {
  log_msg("Loading cached stage '%s'", stage)
  readRDS(cache_path(stage))
}

write_stage <- function(obj, stage) {
  saveRDS(obj, cache_path(stage))
  log_msg("Cached stage '%s'", stage)
  invisible(obj)
}

# =============================================================================
# Stage 1: R vs Python, all seeds
# =============================================================================

if (stage_cached("paired")) {
  cached <- read_stage("paired")
  rowwise <- cached$rowwise
  scatter <- cached$scatter
  rm(cached)
} else {
  log_msg("Stage 1: R vs Python")

  rowwise_parts <- list()
  scatter_parts <- list()

  for (key in names(available)) {
    src <- available[[key]]

    py_sel <- src$python
    r_sel <- src$r

    log_msg("  %s: %d file pairs, seeds %s",
            src$label, nrow(py_sel),
            paste(sort(unique(py_sel$seed)), collapse = ", "))

    per_file_scatter <- max(
      100L,
      as.integer(MAX_SCATTER_PER_METHOD / max(1L, nrow(py_sel)))
    )

    rw <- vector("list", nrow(py_sel))
    sc <- vector("list", nrow(py_sel))

    for (i in seq_len(nrow(py_sel))) {
      P <- read_expression(py_sel$path[i])
      R <- read_expression(r_sel$path[i])

      pair <- align_pair(P, R)
      rm(P, R)

      if (is.null(pair)) next

      sub <- subsample_pair(pair, MAX_ROWS, MAX_GENES)
      rm(pair)

      An <- normalise01(sub$A)
      Bn <- normalise01(sub$B)
      rm(sub)

      rw[[i]] <- paired_metrics(
        A = An, B = Bn,
        method = src$label, layout = src$layout,
        dataset = py_sel$dataset[i], seed = py_sel$seed[i],
        celltype = py_sel$celltype[i]
      )

      n_cells <- length(An)
      take <- if (n_cells > per_file_scatter) {
        sample.int(n_cells, per_file_scatter)
      } else {
        seq_len(n_cells)
      }

      sc[[i]] <- data.table::data.table(
        method = src$label,
        py = as.vector(Bn)[take],
        r = as.vector(An)[take]
      )

      rm(An, Bn)

      if (i %% 50 == 0) {
        gc_hard()
        log_msg("    %s: %d/%d (RSS %.1f GB)",
                src$label, i, nrow(py_sel), rss_gb())
      }
    }

    # Bind per method rather than accumulating thousands of fragments.
    rowwise_parts[[key]] <- data.table::rbindlist(rw)
    scatter_parts[[key]] <- data.table::rbindlist(sc)
    rm(rw, sc)
    gc_hard()

    log_mem(src$label)
  }

  rowwise <- data.table::rbindlist(rowwise_parts)
  scatter <- data.table::rbindlist(scatter_parts)
  rm(rowwise_parts, scatter_parts)
  gc_hard()

  write_stage(list(rowwise = rowwise, scatter = scatter), "paired")
}

log_msg("Stage 1 complete: %d rows, %d scatter points",
        nrow(rowwise), nrow(scatter))

# =============================================================================
# Stage 2: predictions vs signature ground truth
# =============================================================================

if (stage_cached("groundtruth")) {
  gt <- read_stage("groundtruth")
} else {
  log_msg("Stage 2: ground truth vs signature matrices")

  gt_parts <- list()

  for (key in names(available)) {
    src <- available[[key]]

    py_sel <- src$python
    r_sel <- src$r

    datasets <- sort(unique(py_sel$dataset))

    log_msg("  %s: %s signature, %d dataset(s), %d file pairs",
            src$label, src$truth_mode, length(datasets), nrow(py_sel))

    ds_parts <- list()

    for (ds in datasets) {
      sigobj <- load_signature(ds, src$truth_mode)

      if (is.null(sigobj)) {
        log_msg("    no %s signature for %s, skipping", src$truth_mode, ds)
        next
      }

      idx <- which(py_sel$dataset == ds)
      n_ok <- 0L
      acc <- vector("list", 2L * length(idx))
      slot <- 0L

      for (i in idx) {
        ct <- py_sel$celltype[i]

        for (impl in c("R", "Python")) {
          path <- if (identical(impl, "R")) r_sel$path[i] else py_sel$path[i]

          M <- read_expression_capped(path, GT_MAX_ROWS, GT_MAX_GENES)

          matched <- truth_for_prediction(M, sigobj, ct)
          rm(M)

          if (is.null(matched)) next

          slot <- slot + 1L
          acc[[slot]] <- truth_metrics(
            pred = matched$pred, truth = matched$truth,
            method = src$label, impl = impl, dataset = ds,
            seed = py_sel$seed[i], celltype = ct
          )

          n_ok <- n_ok + 1L
          rm(matched)
        }
      }

      ds_parts[[ds]] <- data.table::rbindlist(acc[seq_len(slot)])
      rm(acc, sigobj)
      gc_hard()

      log_msg("    %s: %d/%d comparisons (RSS %.1f GB)",
              ds, n_ok, 2L * length(idx), rss_gb())
    }

    gt_parts[[key]] <- data.table::rbindlist(ds_parts)
    rm(ds_parts)
    gc_hard()
  }

  gt <- data.table::rbindlist(gt_parts)
  rm(gt_parts)
  gc_hard()

  if (nrow(gt) == 0L) gt <- NULL

  write_stage(gt, "groundtruth")
}

if (is.null(gt)) {
  log_msg("WARNING: no ground-truth comparisons could be made")
} else {
  log_msg("Stage 2 complete: %d rows", nrow(gt))
}

# =============================================================================
# Stage 3: seed variability
# =============================================================================

if (stage_cached("variability")) {
  variability <- read_stage("variability")
} else {
  log_msg("Stage 3: seed variability")

  var_parts <- list()

  for (key in names(available)) {
    src <- available[[key]]

    seeds_here <- sort(unique(src$python$seed))

    if (length(seeds_here) < 2L) {
      log_msg("  %s: fewer than two seeds, skipping", src$label)
      next
    }

    datasets <- sort(unique(src$python$dataset))

    log_msg("  %s: %d dataset(s), seeds %s",
            src$label, length(datasets), paste(seeds_here, collapse = ", "))

    ds_parts <- list()

    for (ds in datasets) {
      cts <- sort(unique(src$python$celltype[src$python$dataset == ds]))
      ct_parts <- list()

      for (ct in cts) {
        py_paths <- vapply(seeds_here, function(s) {
          hit <- src$python$path[
            src$python$seed == s & src$python$dataset == ds &
              src$python$celltype == ct
          ]
          if (length(hit) == 0L) NA_character_ else hit[1]
        }, character(1))

        r_paths <- vapply(seeds_here, function(s) {
          hit <- src$r$path[
            src$r$seed == s & src$r$dataset == ds & src$r$celltype == ct
          ]
          if (length(hit) == 0L) NA_character_ else hit[1]
        }, character(1))

        if (anyNA(py_paths) || anyNA(r_paths)) next

        PY <- NULL
        RR <- NULL
        ref_rows <- NULL
        ref_cols <- NULL
        ok <- TRUE

        for (s in seq_along(seeds_here)) {
          pair <- align_pair(
            read_expression(py_paths[s]),
            read_expression(r_paths[s])
          )

          if (is.null(pair)) { ok <- FALSE; break }

          if (is.null(ref_rows)) {
            rows <- seq_len(nrow(pair$A))
            cols <- seq_len(ncol(pair$A))
            if (length(rows) > VAR_MAX_ROWS) {
              rows <- sort(sample(rows, VAR_MAX_ROWS))
            }
            if (length(cols) > VAR_MAX_GENES) {
              cols <- sort(sample(cols, VAR_MAX_GENES))
            }
            ref_rows <- rownames(pair$A)[rows]
            ref_cols <- colnames(pair$A)[cols]
            n_cells <- length(ref_rows) * length(ref_cols)
            PY <- matrix(NA_real_, n_cells, length(seeds_here))
            RR <- matrix(NA_real_, n_cells, length(seeds_here))
          }

          if (!all(ref_rows %in% rownames(pair$A)) ||
              !all(ref_cols %in% colnames(pair$A))) {
            ok <- FALSE
            break
          }

          PY[, s] <- as.vector(
            normalise01(pair$B[ref_rows, ref_cols, drop = FALSE])
          )
          RR[, s] <- as.vector(
            normalise01(pair$A[ref_rows, ref_cols, drop = FALSE])
          )

          rm(pair)
        }

        if (!ok || is.null(PY)) next

        d_py <- within_pairs(PY)
        d_r <- within_pairs(RR)
        d_cross <- cross_pairs(RR, PY)

        ct_parts[[ct]] <- data.table::data.table(
          method = src$label, dataset = ds, celltype = ct,
          d_py = d_py, d_r = d_r, d_cross = d_cross,
          q = d_cross / (d_py + 1e-8)
        )

        rm(PY, RR, d_py, d_r, d_cross)
        gc_hard()
      }

      ds_parts[[ds]] <- data.table::rbindlist(ct_parts)
      rm(ct_parts)
      gc_hard()

      log_msg("    %s done (RSS %.1f GB)", ds, rss_gb())
    }

    var_parts[[key]] <- data.table::rbindlist(ds_parts)
    rm(ds_parts)
    gc_hard()
  }

  variability <- data.table::rbindlist(var_parts)
  rm(var_parts)
  gc_hard()

  if (nrow(variability) == 0L) variability <- NULL

  write_stage(variability, "variability")
}

if (!is.null(variability)) {
  log_msg("Stage 3 complete: %d rows", nrow(variability))
}

# =============================================================================
# Summaries
# =============================================================================

rowwise <- as.data.frame(rowwise, stringsAsFactors = FALSE)
scatter <- as.data.frame(scatter, stringsAsFactors = FALSE)
if (!is.null(gt)) gt <- as.data.frame(gt, stringsAsFactors = FALSE)
if (!is.null(variability)) {
  variability <- as.data.frame(variability, stringsAsFactors = FALSE)
}

summarise_by <- function(d, value, group_cols) {
  s <- split(d[[value]], d[group_cols], drop = TRUE)
  keys <- strsplit(names(s), "\\.")

  data.table::rbindlist(lapply(seq_along(s), function(i) {
    x <- s[[i]][is.finite(s[[i]])]
    if (length(x) == 0L) return(NULL)
    out <- as.data.frame(
      as.list(setNames(keys[[i]], group_cols)),
      stringsAsFactors = FALSE
    )
    out$n <- length(x)
    out$mean <- mean(x)
    out$median <- stats::median(x)
    out$q25 <- stats::quantile(x, 0.25, names = FALSE)
    out$q75 <- stats::quantile(x, 0.75, names = FALSE)
    out
  }), fill = TRUE)
}

method_stats <- data.table::rbindlist(
  lapply(split(rowwise, rowwise$method), function(d) {
    data.frame(
      method = d$method[1],
      n_rows = nrow(d),
      n_seeds = length(unique(d$seed)),
      cor_mean = mean(d$cor, na.rm = TRUE),
      cor_median = stats::median(d$cor, na.rm = TRUE),
      mae_mean = mean(d$mae, na.rm = TRUE),
      mae_median = stats::median(d$mae, na.rm = TRUE),
      rmse_median = stats::median(d$rmse, na.rm = TRUE),
      row.names = NULL, stringsAsFactors = FALSE
    )
  }))
method_stats <- as.data.frame(method_stats, stringsAsFactors = FALSE)

summary_cor_ct <- summarise_by(rowwise, "cor", c("method", "celltype"))
summary_mae_ct <- summarise_by(rowwise, "mae", c("method", "celltype"))
summary_cor_seed <- summarise_by(rowwise, "cor", c("method", "seed"))

gt_overall <- if (!is.null(gt)) {
  as.data.frame(data.table::rbindlist(lapply(
    split(gt, list(gt$method, gt$impl), drop = TRUE),
    function(d) {
      data.frame(
        method = d$method[1], impl = d$impl[1],
        n_rows = nrow(d), n_seeds = length(unique(d$seed)),
        cor_mean = mean(d$cor, na.rm = TRUE),
        cor_median = stats::median(d$cor, na.rm = TRUE),
        mae_mean = mean(d$mae, na.rm = TRUE),
        mae_median = stats::median(d$mae, na.rm = TRUE),
        row.names = NULL, stringsAsFactors = FALSE
      )
    })), stringsAsFactors = FALSE)
} else NULL

gt_cor_ct <- if (!is.null(gt)) {
  summarise_by(gt, "cor", c("method", "impl", "celltype"))
} else NULL

gt_mae_ct <- if (!is.null(gt)) {
  summarise_by(gt, "mae", c("method", "impl", "celltype"))
} else NULL

gt_cor_seed <- if (!is.null(gt)) {
  summarise_by(gt, "cor", c("method", "impl", "seed"))
} else NULL

summary_variability <- if (!is.null(variability)) {
  as.data.frame(data.table::rbindlist(
    lapply(split(variability, variability$method), function(d) {
      data.frame(
        method = d$method[1],
        n = nrow(d),
        median_d_py = stats::median(d$d_py, na.rm = TRUE),
        median_d_r = stats::median(d$d_r, na.rm = TRUE),
        median_d_cross = stats::median(d$d_cross, na.rm = TRUE),
        median_Q = stats::median(d$q, na.rm = TRUE),
        frac_Q_lt_1 = mean(d$q < 1, na.rm = TRUE),
        row.names = NULL, stringsAsFactors = FALSE
      )
    })), stringsAsFactors = FALSE)
} else {
  NULL
}

cat("\n", strrep("=", 78), "\nAGREEMENT BETWEEN IMPLEMENTATIONS (0-1 scaled)\n",
    strrep("=", 78), "\n", sep = "")
print(method_stats, row.names = FALSE, digits = 4)

cat("\n", strrep("=", 78), "\nR vs PYTHON CORRELATION BY CELL TYPE\n",
    strrep("=", 78), "\n", sep = "")
print(summary_cor_ct, row.names = FALSE, digits = 4)

if (!is.null(gt_overall)) {
  cat("\n", strrep("=", 78), "\nAGREEMENT WITH SIGNATURE GROUND TRUTH\n",
      strrep("=", 78), "\n", sep = "")
  print(gt_overall, row.names = FALSE, digits = 4)

  cat("\n", strrep("=", 78), "\nGROUND-TRUTH CORRELATION BY CELL TYPE\n",
      strrep("=", 78), "\n", sep = "")
  print(gt_cor_ct, row.names = FALSE, digits = 4)

  cat("\n", strrep("=", 78), "\nGROUND-TRUTH MAE BY CELL TYPE\n",
      strrep("=", 78), "\n", sep = "")
  print(gt_mae_ct, row.names = FALSE, digits = 4)
}

if (!is.null(summary_variability)) {
  cat("\n", strrep("=", 78), "\nSEED VARIABILITY\n",
      strrep("=", 78), "\n", sep = "")
  print(summary_variability, row.names = FALSE, digits = 4)
}

data.table::fwrite(rowwise, file.path(OUT_DIR, paste0(OUT_NAME, "_rowwise.csv")))
data.table::fwrite(method_stats,
                   file.path(OUT_DIR, paste0(OUT_NAME, "_method_summary.csv")))
data.table::fwrite(summary_cor_ct,
                   file.path(OUT_DIR, paste0(OUT_NAME, "_cor_by_celltype.csv")))
data.table::fwrite(summary_mae_ct,
                   file.path(OUT_DIR, paste0(OUT_NAME, "_mae_by_celltype.csv")))
data.table::fwrite(summary_cor_seed,
                   file.path(OUT_DIR, paste0(OUT_NAME, "_cor_by_seed.csv")))

if (!is.null(gt)) {
  data.table::fwrite(gt,
    file.path(OUT_DIR, paste0(OUT_NAME, "_groundtruth_rowwise.csv")))
  data.table::fwrite(gt_overall,
    file.path(OUT_DIR, paste0(OUT_NAME, "_groundtruth_summary.csv")))
  data.table::fwrite(gt_cor_ct,
    file.path(OUT_DIR, paste0(OUT_NAME, "_groundtruth_cor_by_celltype.csv")))
  data.table::fwrite(gt_mae_ct,
    file.path(OUT_DIR, paste0(OUT_NAME, "_groundtruth_mae_by_celltype.csv")))
  data.table::fwrite(gt_cor_seed,
    file.path(OUT_DIR, paste0(OUT_NAME, "_groundtruth_cor_by_seed.csv")))
}

if (!is.null(variability)) {
  data.table::fwrite(summary_variability,
    file.path(OUT_DIR, paste0(OUT_NAME, "_variability_summary.csv")))
}

log_msg("CSV files written to %s", normalizePath(OUT_DIR))
log_mem("after summaries")

# =============================================================================
# Figure
# =============================================================================

meths <- names(available)
meths <- meths[meths %in% unique(rowwise$method)]

rowwise$method <- factor(rowwise$method, levels = meths)
scatter$method <- factor(scatter$method, levels = meths)
if (!is.null(variability)) {
  variability$method <- factor(variability$method, levels = meths)
}
if (!is.null(gt)) {
  gt$method <- factor(gt$method, levels = meths)
  gt$impl <- factor(gt$impl, levels = c("R", "Python"))
}

has_variability <- !is.null(variability) && nrow(variability) > 0L
has_gt <- !is.null(gt) && nrow(gt) > 0L

tag <- function(i) {
  mtext(LETTERS[i], side = 3, adj = 0, line = 0.6, font = 2, cex = CEX_TAG)
}

rot_labels <- function(at, labels, cex) {
  usr <- par("usr")
  text(x = at, y = usr[3] - 0.045 * diff(usr[3:4]),
       labels = labels, srt = 45, adj = 1, xpd = TRUE, cex = cex)
}

styled_box <- function(values, groups, fills, ylab, ref = NULL,
                       boxwex = 0.62, vsep = NULL, labels = NULL,
                       label_at = NULL) {
  keep <- is.finite(values)
  values <- values[keep]
  groups <- droplevels(as.factor(groups[keep]))

  if (!length(values)) { plot.new(); return(invisible(NULL)) }

  bs <- boxplot(values ~ groups, plot = FALSE)
  ylim <- range(bs$stats, na.rm = TRUE)
  if (!all(is.finite(ylim)) || diff(ylim) == 0) ylim <- ylim + c(-0.01, 0.01)
  ylim <- ylim + c(-1, 1) * 0.06 * diff(ylim)
  nb <- ncol(bs$stats)

  plot(NA, xlim = c(0.4, nb + 0.6), ylim = ylim,
       axes = FALSE, xlab = "", ylab = ylab, cex.lab = CEX_LAB)

  at <- pretty(ylim, 6)
  abline(h = at, col = COL_GRID, lwd = 1.1)

  boxplot(values ~ groups, add = TRUE, axes = FALSE,
          col = fills, border = "white", medcol = "white", medlwd = 2.4,
          whiskcol = fills, whisklty = 1, whisklwd = 1.5,
          staplecol = fills, staplelwd = 1.5, staplewex = 0.45,
          boxwex = boxwex, outline = FALSE)

  if (!is.null(ref)) abline(h = ref, col = COL_REF, lwd = 2, lty = 2)

  if (!is.null(vsep)) {
    abline(v = vsep, col = COL_SEP, lwd = 1.8, lty = 2)
  }

  axis(2, at = at, las = 1, cex.axis = CEX_AX,
       col = NA, col.ticks = COL_EDGE, tcl = -0.3)
  box(col = COL_EDGE)

  rot_labels(
    if (is.null(label_at)) seq_len(nb) else label_at,
    if (is.null(labels)) bs$names else labels,
    CEX_XLAB
  )

  invisible(bs)
}

ct_levels <- sort(unique(as.character(rowwise$celltype)))
rowwise$ct_group <- factor(
  paste(rowwise$method, rowwise$celltype, sep = "|"),
  levels = unlist(lapply(meths, function(m) paste(m, ct_levels, sep = "|")))
)
rowwise$ct_group <- droplevels(rowwise$ct_group)

ct_labels <- sub(".*\\|", "", levels(rowwise$ct_group))
ct_method <- sub("\\|.*", "", levels(rowwise$ct_group))
ct_counts <- as.integer(table(factor(ct_method, levels = meths)))
ct_counts <- ct_counts[ct_counts > 0]
ct_sep <- if (length(ct_counts) > 1L) {
  utils::head(cumsum(ct_counts), -1) + 0.5
} else {
  NULL
}
ct_mid <- cumsum(ct_counts) - ct_counts / 2 + 0.5

if (has_gt) {
  gt_ct_levels <- sort(unique(as.character(gt$celltype)))
  gt$ct_group <- factor(
    paste(gt$method, gt$celltype, sep = "|"),
    levels = unlist(lapply(meths, function(m) paste(m, gt_ct_levels, sep = "|")))
  )
  gt$ct_group <- droplevels(gt$ct_group)

  gtct_labels <- sub(".*\\|", "", levels(gt$ct_group))
  gtct_method <- sub("\\|.*", "", levels(gt$ct_group))
  gtct_counts <- as.integer(table(factor(gtct_method, levels = meths)))
  gtct_counts <- gtct_counts[gtct_counts > 0]
  gtct_sep <- if (length(gtct_counts) > 1L) {
    utils::head(cumsum(gtct_counts), -1) + 0.5
  } else NULL
  gtct_mid <- cumsum(gtct_counts) - gtct_counts / 2 + 0.5
}

draw_figure <- function() {
  layout_matrix <- rbind(
    c(1, 1, 2, 2, 3, 3),
    c(4, 4, 4, 5, 5, 5),
    c(6, 6, 6, 7, 7, 7)
  )

  layout(layout_matrix, heights = c(1, 1.25, 1.25))

  par(mgp = c(2.7, 0.8, 0))

  panel <- 1L

  for (m in meths) {
    d <- scatter[scatter$method == m, ]
    st <- method_stats[method_stats$method == m, ]

    lim <- range(c(d$py, d$r), finite = TRUE)

    par(mar = c(4.6, 4.8, 3.0, 0.8))
    plot(d$py, d$r, pch = 16, cex = 0.25,
         col = grDevices::adjustcolor(COL_POINT, 0.22),
         xlim = lim, ylim = lim, xlab = "Python estimate (0-1)",
         ylab = "R estimate (0-1)", cex.axis = CEX_AX, cex.lab = CEX_LAB)
    abline(0, 1, col = COL_REF, lwd = 1.8)

    usr <- par("usr")
    text(usr[1] + 0.04 * diff(usr[1:2]), usr[4] - 0.05 * diff(usr[3:4]),
         paste0(m, "\nr = ", sprintf("%.4f", st$cor_mean),
                "\nMAE = ", sprintf("%.4f", st$mae_mean)),
         adj = c(0, 1), font = 2, cex = CEX_ANN)

    tag(panel)
    panel <- panel + 1L
  }

  par(mar = c(10.5, 5.0, 3.0, 0.8))

  styled_box(rowwise$cor, rowwise$ct_group,
             fills = COL_CT,
             ylab = "R vs Python correlation",
             boxwex = 0.68, vsep = ct_sep, labels = ct_labels)

  usr <- par("usr")
  text(x = ct_mid, y = usr[4] + 0.02 * diff(usr[3:4]),
       labels = meths[seq_along(ct_mid)], font = 2, cex = 0.95, xpd = TRUE)

  tag(panel); panel <- panel + 1L

  par(mar = c(10.5, 5.0, 3.0, 0.8))

  if (has_variability) {
    dl <- rbind(
      data.frame(method = variability$method, kind = "Py-Py", d = variability$d_py),
      data.frame(method = variability$method, kind = "R-R", d = variability$d_r),
      data.frame(method = variability$method, kind = "R-Py", d = variability$d_cross)
    )
    dl$kind <- factor(dl$kind, levels = c("Py-Py", "R-R", "R-Py"))
    dl$method <- droplevels(dl$method)

    nm <- nlevels(dl$method)

    styled_box(dl$d, interaction(dl$kind, dl$method, drop = TRUE),
               fills = rep(c(COL_PY, COL_R, COL_CROSS), nm),
               ylab = "median pairwise |difference|",
               boxwex = 0.68,
               vsep = if (nm > 1) seq(3.5, by = 3, length.out = nm - 1) else NULL,
               labels = levels(dl$method),
               label_at = seq(2, by = 3, length.out = nm))

    legend("topleft", c("Py-Py", "R-R", "R-Py"),
           fill = c(COL_PY, COL_R, COL_CROSS), border = NA, bty = "n", cex = 0.9)
  } else {
    plot.new()
  }

  tag(panel); panel <- panel + 1L

  par(mar = c(10.5, 5.0, 3.0, 0.8))

  if (has_gt) {
    nm <- nlevels(droplevels(gt$method))

    styled_box(gt$cor, interaction(gt$impl, gt$method, drop = TRUE),
               fills = rep(c(COL_R, COL_PY), nm),
               ylab = "correlation with signature truth",
               boxwex = 0.68,
               vsep = if (nm > 1) seq(2.5, by = 2, length.out = nm - 1) else NULL,
               labels = levels(droplevels(gt$method)),
               label_at = seq(1.5, by = 2, length.out = nm))

    legend("bottomleft", c("R", "Python"),
           fill = c(COL_R, COL_PY), border = NA, bty = "n", cex = 0.9)
  } else {
    plot.new()
  }

  tag(panel); panel <- panel + 1L

  par(mar = c(10.5, 5.0, 3.0, 0.8))

  if (has_gt) {
    styled_box(gt$cor, gt$ct_group,
               fills = COL_CROSS,
               ylab = "correlation with signature truth",
               boxwex = 0.68, vsep = gtct_sep, labels = gtct_labels)

    usr <- par("usr")
    text(x = gtct_mid, y = usr[4] + 0.02 * diff(usr[3:4]),
         labels = meths[seq_along(gtct_mid)], font = 2, cex = 0.95, xpd = TRUE)
  } else {
    plot.new()
  }

  tag(panel)

  layout(1)
}

pdf_path <- file.path(OUT_DIR, paste0(OUT_NAME, ".pdf"))
tif_path <- file.path(OUT_DIR, paste0(OUT_NAME, ".tif"))

pdf(pdf_path, width = FIG_W, height = FIG_H, useDingbats = FALSE)
draw_figure()
dev.off()

log_msg("wrote %s (%.1f MB)", pdf_path, file.info(pdf_path)$size / 1024^2)

# This R build has capabilities("tiff") == FALSE, so ragg supplies the encoder.
ragg::agg_tiff(
  filename = tif_path,
  width = FIG_W, height = FIG_H, units = "in",
  res = FIG_DPI, compression = "lzw", background = "white"
)
draw_figure()
dev.off()

if (!file.exists(tif_path) || file.info(tif_path)$size == 0) {
  stop("ragg::agg_tiff produced no output at ", tif_path)
}

log_msg("wrote %s (%.1f MB)", tif_path, file.info(tif_path)$size / 1024^2)

log_msg("Figures written to %s", normalizePath(OUT_DIR))
log_mem("final")
log_msg("Methods compared: %s", paste(meths, collapse = ", "))
log_msg("Done.")