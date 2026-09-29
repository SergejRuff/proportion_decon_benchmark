rm(list = ls())

suppressPackageStartupMessages({
  library(Matrix)
  library(SeuratObject)
})

source("bench_helpers.R")
source_quasar_io()

CELLTYPE_COL   <- "cell_type"
PATIENT_COL    <- "donor_id"
RARE_LEVELS    <- c(0.001, 0.002, 0.004, 0.006, 0.008, 0.01, 0.03, 0.05, 0.07, 0.1)
N_RUNS         <- 10L
N_BULK_SAMPLES <- 1000L
CELLS_PER_BULK <- 1000L
DIRICH_ALPHA   <- 1
SEED           <- 100

out_rds  <- file.path(BENCH_DATA, "rare", "rds")
out_h5ad <- file.path(BENCH_DATA, "rare", "h5ad")

for (d in c(out_rds, out_h5ad)) dir.create(d, recursive = TRUE, showWarnings = FALSE)

sim_rare_bulk <- function(counts, cell_types, donors, level, n_samples,
                          cells_per_bulk, seed) {
  set.seed(seed)

  cts <- sort(unique(cell_types))
  K   <- length(cts)

  n_rare <- round(level * cells_per_bulk)
  if (n_rare < 1L || abs(n_rare - level * cells_per_bulk) > 1e-8) {
    stop("level ", level, " is not a whole number of cells at ",
         cells_per_bulk, " cells per bulk")
  }

  rare_ct <- sample(rep_len(cts, n_samples))
  chosen  <- sample(unique(donors), n_samples, replace = TRUE)

  idx_ct       <- split(seq_along(cell_types), factor(cell_types, levels = cts))
  idx_ct_donor <- lapply(idx_ct, function(i) split(i, donors[i]))

  alloc <- matrix(0L, nrow = K, ncol = n_samples, dimnames = list(cts, NULL))
  picks <- vector("list", n_samples)

  for (s in seq_len(n_samples)) {
    r <- match(rare_ct[s], cts)
    w <- rgamma(K - 1L, shape = DIRICH_ALPHA)

    alloc[r, s]  <- n_rare
    alloc[-r, s] <- rmultinom(1L, cells_per_bulk - n_rare, w / sum(w))[, 1]

    picks[[s]] <- unlist(lapply(which(alloc[, s] > 0), function(k) {
      pool <- idx_ct_donor[[k]][[chosen[s]]]
      if (is.null(pool) || !length(pool)) pool <- idx_ct[[k]]
      pool[sample.int(length(pool), alloc[k, s], replace = TRUE)]
    }), use.names = FALSE)
  }

  S <- Matrix::sparseMatrix(
    i    = unlist(picks, use.names = FALSE),
    j    = rep.int(seq_len(n_samples), lengths(picks)),
    x    = 1,
    dims = c(ncol(counts), n_samples)
  )

  ids  <- paste0("sample_", seq_len(n_samples))
  bulk <- as.matrix(counts %*% S)
  dimnames(bulk) <- list(rownames(counts), ids)

  gt <- t(sweep(alloc, 2, colSums(alloc), "/"))
  rownames(gt) <- ids

  stopifnot(all(abs(gt[cbind(seq_len(n_samples), match(rare_ct, cts))] - level) < 1e-12))

  list(
    bulk_expression_profiles = bulk,
    ground_truth_proportions = gt,
    cells_per_sample         = setNames(colSums(alloc), ids),
    rare_celltype            = setNames(rare_ct, ids),
    rare_level               = level,
    bulk_patient_metadata    = data.frame(sample_id = ids, patient_id = chosen,
                                          rare_celltype = rare_ct,
                                          rare_level = level)
  )
}

if (!file.exists(SC_TEST)) stop("test single-cell reference not found: ", SC_TEST)

sc <- readRDS(SC_TEST)

stopifnot(all(c(CELLTYPE_COL, PATIENT_COL) %in% colnames(sc[[]])))

counts     <- sc[["RNA"]]$counts
cell_types <- as.character(sc[[CELLTYPE_COL]][, 1])
donors     <- as.character(sc[[PATIENT_COL]][, 1])

rm(sc); gc(verbose = FALSE)

keep <- !is.na(cell_types) & nzchar(cell_types)
counts     <- counts[, keep, drop = FALSE]
cell_types <- cell_types[keep]
donors     <- donors[keep]

log_msg("test reference: %d genes x %d cells", nrow(counts), ncol(counts))
print(table(cell_types))

rows <- list()

for (l in seq_along(RARE_LEVELS)) {
  level    <- RARE_LEVELS[l]
  scenario <- sprintf("rare%04.1fpct", 100 * level)

  for (k in seq_len(N_RUNS)) {
    ds   <- sprintf("%s_pseudobulk_run_%d", scenario, k)
    seed <- SEED + (k - 1L) * 1000L + l

    rds_file  <- file.path(out_rds,  paste0(ds, ".rds"))
    h5ad_file <- file.path(out_h5ad, paste0(ds, ".h5ad"))

    if (!outputs_exist(rds_file, h5ad_file, label = ds)) {
      log_msg("%s: one cell type fixed at %.1f%% per sample, seed %d", ds,
              100 * level, seed)

      bulk <- sim_rare_bulk(counts, cell_types, donors, level,
                            n_samples = N_BULK_SAMPLES,
                            cells_per_bulk = CELLS_PER_BULK, seed = seed)

      saveRDS(bulk, rds_file)
      export_bulk_h5ad(bulk, h5ad_file)

      rm(bulk); gc(verbose = FALSE)
    }

    rows[[length(rows) + 1L]] <- list(
      scenario   = scenario,
      run        = k,
      dataset    = ds,
      train_rds  = TRAIN_RDS,
      train_h5ad = TRAIN_H5AD,
      sc_rds     = SC_TRAIN,
      test_rds   = rds_file,
      test_h5ad  = h5ad_file
    )
  }
}

write_manifest(rows, "rare")
