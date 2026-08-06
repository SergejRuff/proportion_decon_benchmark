#!/usr/bin/env Rscript

rm(list = ls())

suppressPackageStartupMessages({
  library(Matrix)
  library(Seurat)
})

PROJ <- "/mnt/ceph-hdd/cold/nhr_ni_starter_26854"

PBULK_DIR <- file.path(
  PROJ,
  "bulk_deconvolution/data/data_derived/covid_immune_atlas/pbulk"
)

SC_PATH <- file.path(
  PROJ,
  "bulk_deconvolution/data/data_derived/covid_immune_atlas/sc_ref/test_cov_imm.RDS"
)

OUT_DIR <- file.path(
  PROJ,
  "bulk_deconvolution/data/data_derived/covid_immune_atlas/sign_matrix"
)

OUT_GLOBAL     <- file.path(OUT_DIR, "global")
OUT_PER_SAMPLE <- file.path(OUT_DIR, "per_sample")

dir.create(OUT_GLOBAL,     recursive = TRUE, showWarnings = FALSE)
dir.create(OUT_PER_SAMPLE, recursive = TRUE, showWarnings = FALSE)

CELLTYPE_COL <- "cell_type"

timestamp <- function() format(Sys.time(), "%Y-%m-%d %H:%M:%S")
log_msg <- function(fmt, ...) message("[", timestamp(), "] ", sprintf(fmt, ...))

# ---------------------------------------------------------------------------
# Single-cell reference
# ---------------------------------------------------------------------------

if (!file.exists(SC_PATH)) stop("Single-cell reference not found: ", SC_PATH)

log_msg("Reading single-cell reference: %s", SC_PATH)
sc <- readRDS(SC_PATH)

counts <- LayerData(sc, assay = "RNA", layer = "counts")
counts <- as(counts, "dgCMatrix")

sc_celltype <- as.character(sc[[CELLTYPE_COL]][, 1])
sc_cells    <- colnames(counts)
genes       <- rownames(counts)

log_msg("Reference: %d genes x %d cells", nrow(counts), ncol(counts))
print(table(sc_celltype))

rm(sc); gc(verbose = FALSE)

# ---------------------------------------------------------------------------
# Discover pseudo-bulk files
# ---------------------------------------------------------------------------

pb_files <- list.files(PBULK_DIR, pattern = "\\.rds$", full.names = TRUE)

if (length(pb_files) == 0L) stop("No .rds files found in: ", PBULK_DIR)

run_num <- suppressWarnings(as.integer(gsub("\\D", "", basename(pb_files))))
pb_files <- pb_files[order(run_num, na.last = TRUE)]

log_msg("Found %d pseudo-bulk file(s)", length(pb_files))

# ---------------------------------------------------------------------------
# Cell-type vocabulary
#
# The ground-truth proportions define the authoritative set of cell types.
# Any cell type appearing only in `used_samples_by_ct` is dropped: those cells
# were drawn by the simulator but are not part of the benchmark's ground truth,
# so a signature column for them would have nothing to be scored against.
# ---------------------------------------------------------------------------

log_msg("Scanning for the cell-type vocabulary")

gt_levels    <- character(0)
usage_levels <- character(0)

for (f in pb_files) {
  bulk <- readRDS(f)

  if (is.null(bulk$used_samples_by_ct)) {
    stop("No 'used_samples_by_ct' in: ", f)
  }
  if (is.null(bulk$ground_truth_proportions)) {
    stop("No 'ground_truth_proportions' in: ", f)
  }

  gt_cols <- colnames(bulk$ground_truth_proportions)
  if (is.null(gt_cols)) {
    stop("'ground_truth_proportions' has no column names in: ", f)
  }

  gt_levels    <- union(gt_levels, gt_cols)
  usage_levels <- union(
    usage_levels,
    unique(unlist(lapply(bulk$used_samples_by_ct, names), use.names = FALSE))
  )

  rm(bulk); gc(verbose = FALSE)
}

celltype_levels <- gt_levels

dropped <- setdiff(usage_levels, celltype_levels)
if (length(dropped)) {
  log_msg("Dropping %d cell type(s) present in usage records but absent from ground truth: %s",
          length(dropped), paste(dropped, collapse = ", "))
}

missing_from_usage <- setdiff(celltype_levels, usage_levels)
if (length(missing_from_usage)) {
  warning("cell types in ground truth but never drawn in usage records: ",
          paste(missing_from_usage, collapse = ", "), call. = FALSE)
}

log_msg("Cell types retained (%d): %s",
        length(celltype_levels), paste(celltype_levels, collapse = ", "))

not_in_ref <- setdiff(celltype_levels, unique(sc_celltype))
if (length(not_in_ref)) {
  warning("retained cell types not present in the reference metadata: ",
          paste(not_in_ref, collapse = ", "), call. = FALSE)
}

# ---------------------------------------------------------------------------
# Helpers
# ---------------------------------------------------------------------------

flatten_usage <- function(entry) {
  entry <- entry[names(entry) %in% celltype_levels]

  if (!length(entry)) {
    return(list(idx = integer(0), grp = character(0)))
  }

  cts <- names(entry)
  idx <- unlist(entry, use.names = FALSE)
  grp <- rep(cts, times = vapply(entry, length, integer(1)))

  keep <- !is.na(idx) & idx >= 1L & idx <= ncol(counts)
  if (!all(keep)) {
    warning("dropping ", sum(!keep), " out-of-range cell indices", call. = FALSE)
  }

  list(idx = as.integer(idx[keep]), grp = grp[keep])
}

profile_by_celltype <- function(idx, grp, celltype_levels) {
  f <- factor(grp, levels = celltype_levels)

  n_per_ct <- as.vector(table(f))
  w <- ifelse(n_per_ct[as.integer(f)] > 0, 1 / n_per_ct[as.integer(f)], 0)

  S <- sparseMatrix(
    i = seq_along(idx),
    j = as.integer(f),
    x = w,
    dims = c(length(idx), length(celltype_levels)),
    dimnames = list(NULL, celltype_levels)
  )

  prof <- counts[, idx, drop = FALSE] %*% S
  list(profile = prof, n_cells = n_per_ct)
}

write_matrix_tsv <- function(m, path) {
  df <- as.data.frame(as.matrix(m), check.names = FALSE)
  write.table(df, file = path, sep = "\t", quote = FALSE,
              row.names = TRUE, col.names = NA)
}

cpm_normalise <- function(m) {
  s <- Matrix::colSums(m)
  s[s == 0] <- NA_real_
  out <- sweep(as.matrix(m), 2, s, "/") * 1e6
  out[is.na(out)] <- 0
  out
}

# ---------------------------------------------------------------------------
# Per-file: per-sample signatures + one global signature per file
# ---------------------------------------------------------------------------

pooled_sum   <- matrix(0, nrow = length(genes), ncol = length(celltype_levels),
                       dimnames = list(genes, celltype_levels))
pooled_count <- setNames(numeric(length(celltype_levels)), celltype_levels)
n_samples_total <- 0L
n_dropped_cells_total <- 0

file_summary <- list()

for (f in pb_files) {
  run_id <- tools::file_path_sans_ext(basename(f))
  log_msg("Processing %s", run_id)

  bulk <- readRDS(f)
  usage <- bulk$used_samples_by_ct

  sample_names <- colnames(bulk$bulk_expression_profiles)
  if (is.null(sample_names)) sample_names <- paste0("sample_", seq_along(usage))
  if (length(sample_names) != length(usage)) {
    stop("sample count mismatch in ", run_id, ": ",
         length(sample_names), " bulk samples vs ",
         length(usage), " usage records")
  }

  gt_cols_here <- colnames(bulk$ground_truth_proportions)

  rm(bulk); gc(verbose = FALSE)

  n_dropped_cells <- sum(vapply(usage, function(u) {
    off <- u[!(names(u) %in% celltype_levels)]
    if (!length(off)) 0L else sum(vapply(off, length, integer(1)))
  }, integer(1)))

  if (n_dropped_cells > 0) {
    log_msg("  ignoring %d cell draw(s) from non-ground-truth cell types",
            n_dropped_cells)
  }

  per_sample <- vector("list", length(usage))
  names(per_sample) <- sample_names

  n_cells_mat <- matrix(0, nrow = length(usage), ncol = length(celltype_levels),
                        dimnames = list(sample_names, celltype_levels))

  run_sum   <- matrix(0, nrow = length(genes), ncol = length(celltype_levels),
                      dimnames = list(genes, celltype_levels))
  run_count <- setNames(numeric(length(celltype_levels)), celltype_levels)

  for (s in seq_along(usage)) {
    fl <- flatten_usage(usage[[s]])

    if (length(fl$idx) == 0L) {
      per_sample[[s]] <- Matrix(0, nrow = length(genes),
                                ncol = length(celltype_levels), sparse = TRUE,
                                dimnames = list(genes, celltype_levels))
      next
    }

    res <- profile_by_celltype(fl$idx, fl$grp, celltype_levels)

    per_sample[[s]]  <- as(res$profile, "dgCMatrix")
    n_cells_mat[s, ] <- res$n_cells

    present <- res$n_cells > 0
    run_sum[, present] <- run_sum[, present] +
                          as.matrix(res$profile[, present, drop = FALSE])
    run_count[present] <- run_count[present] + 1

    if (s %% 200 == 0) log_msg("  %s: %d/%d samples", run_id, s, length(usage))
  }

  # ---- per-sample output --------------------------------------------------

  saveRDS(
    list(signatures  = per_sample,
         n_cells     = n_cells_mat,
         celltypes   = celltype_levels,
         genes       = genes,
         source_file = f),
    file.path(OUT_PER_SAMPLE, sprintf("%s_per_sample_signature.rds", run_id))
  )

  write.table(as.data.frame(n_cells_mat, check.names = FALSE),
              file = file.path(OUT_PER_SAMPLE, sprintf("%s_n_cells.tsv", run_id)),
              sep = "\t", quote = FALSE, row.names = TRUE, col.names = NA)

  # ---- per-file global signature ------------------------------------------

  nz <- run_count > 0
  run_mean <- run_sum
  run_mean[, nz]  <- sweep(run_sum[, nz, drop = FALSE], 2, run_count[nz], "/")
  run_mean[, !nz] <- 0

  saveRDS(run_mean,
          file.path(OUT_GLOBAL, sprintf("%s_global_signature_counts.rds", run_id)))
  write_matrix_tsv(run_mean,
          file.path(OUT_GLOBAL, sprintf("%s_global_signature_counts.tsv", run_id)))

  run_cpm <- cpm_normalise(run_mean)
  saveRDS(run_cpm,
          file.path(OUT_GLOBAL, sprintf("%s_global_signature_cpm.rds", run_id)))
  write_matrix_tsv(run_cpm,
          file.path(OUT_GLOBAL, sprintf("%s_global_signature_cpm.tsv", run_id)))

  write.table(
    data.frame(celltype = celltype_levels,
               n_samples_used = as.numeric(run_count),
               mean_cells_per_sample = colMeans(n_cells_mat),
               stringsAsFactors = FALSE),
    file = file.path(OUT_GLOBAL, sprintf("%s_celltype_summary.tsv", run_id)),
    sep = "\t", quote = FALSE, row.names = FALSE
  )

  log_msg("  wrote %d per-sample signatures + global for %s",
          length(per_sample), run_id)

  file_summary[[length(file_summary) + 1L]] <- data.frame(
    run_id            = run_id,
    n_samples         = length(usage),
    n_celltypes_gt    = length(gt_cols_here),
    n_celltypes_used  = sum(run_count > 0),
    n_cells_ignored   = n_dropped_cells,
    source_file       = f,
    stringsAsFactors  = FALSE
  )

  # ---- accumulate into the pooled global ----------------------------------

  pooled_sum      <- pooled_sum + run_sum
  pooled_count    <- pooled_count + run_count
  n_samples_total <- n_samples_total + length(usage)
  n_dropped_cells_total <- n_dropped_cells_total + n_dropped_cells

  rm(usage, per_sample, n_cells_mat, run_sum, run_mean, run_cpm)
  gc(verbose = FALSE)
}

# ---------------------------------------------------------------------------
# Pooled global across all files
# ---------------------------------------------------------------------------

nz <- pooled_count > 0
pooled_mean <- pooled_sum
pooled_mean[, nz]  <- sweep(pooled_sum[, nz, drop = FALSE], 2, pooled_count[nz], "/")
pooled_mean[, !nz] <- 0

log_msg("Pooled global signature: %d genes x %d cell types (from %d samples)",
        nrow(pooled_mean), ncol(pooled_mean), n_samples_total)
if (n_dropped_cells_total > 0) {
  log_msg("Ignored %d cell draw(s) in total from non-ground-truth cell types",
          n_dropped_cells_total)
}
print(pooled_count)

saveRDS(pooled_mean, file.path(OUT_GLOBAL, "pooled_global_signature_counts.rds"))
write_matrix_tsv(pooled_mean,
                 file.path(OUT_GLOBAL, "pooled_global_signature_counts.tsv"))

pooled_cpm <- cpm_normalise(pooled_mean)
saveRDS(pooled_cpm, file.path(OUT_GLOBAL, "pooled_global_signature_cpm.rds"))
write_matrix_tsv(pooled_cpm,
                 file.path(OUT_GLOBAL, "pooled_global_signature_cpm.tsv"))

# ---------------------------------------------------------------------------
# Reference-wide signature: all cells in the object, ignoring usage
# ---------------------------------------------------------------------------

log_msg("Building reference-wide signature from all %d cells", ncol(counts))

f_all <- factor(sc_celltype, levels = celltype_levels)
keep_all <- !is.na(f_all)

if (!all(keep_all)) {
  log_msg("  %d reference cell(s) excluded: label not in ground truth",
          sum(!keep_all))
}

n_all <- as.vector(table(f_all))
w_all <- ifelse(n_all[as.integer(f_all[keep_all])] > 0,
                1 / n_all[as.integer(f_all[keep_all])], 0)

S_all <- sparseMatrix(
  i = seq_len(sum(keep_all)),
  j = as.integer(f_all[keep_all]),
  x = w_all,
  dims = c(sum(keep_all), length(celltype_levels)),
  dimnames = list(NULL, celltype_levels)
)

ref_sig <- as.matrix(counts[, which(keep_all), drop = FALSE] %*% S_all)

saveRDS(ref_sig, file.path(OUT_GLOBAL, "reference_signature_counts.rds"))
write_matrix_tsv(ref_sig, file.path(OUT_GLOBAL, "reference_signature_counts.tsv"))

write_matrix_tsv(cpm_normalise(ref_sig),
                 file.path(OUT_GLOBAL, "reference_signature_cpm.tsv"))

# ---------------------------------------------------------------------------
# Summaries
# ---------------------------------------------------------------------------

write.table(
  data.frame(celltype           = celltype_levels,
             n_cells_reference  = n_all,
             n_samples_pooled   = as.numeric(pooled_count),
             stringsAsFactors = FALSE),
  file = file.path(OUT_GLOBAL, "pooled_celltype_summary.tsv"),
  sep = "\t", quote = FALSE, row.names = FALSE
)

write.table(
  do.call(rbind, file_summary),
  file = file.path(OUT_DIR, "run_summary.tsv"),
  sep = "\t", quote = FALSE, row.names = FALSE
)

if (length(dropped)) {
  writeLines(dropped, file.path(OUT_DIR, "ignored_celltypes.txt"))
}

log_msg("Done. Output in %s", OUT_DIR)