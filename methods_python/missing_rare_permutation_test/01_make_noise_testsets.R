rm(list = ls())

suppressPackageStartupMessages({
  library(Matrix)
})

source("bench_helpers.R")
source_quasar_io()

ALPHAS         <- c(0.01, 0.05, 0.1)
GENE_FRACTIONS <- seq(0.1, 1, by = 0.1)
SEED           <- 100

out_rds  <- file.path(BENCH_DATA, "noise", "rds")
out_h5ad <- file.path(BENCH_DATA, "noise", "h5ad")

for (d in c(out_rds, out_h5ad)) dir.create(d, recursive = TRUE, showWarnings = FALSE)

add_noise <- function(x, alpha, gene_fraction) {
  n_hit <- max(1L, round(gene_fraction * nrow(x)))
  hit   <- sort(sample.int(nrow(x), n_hit))
  sub   <- x[hit, , drop = FALSE]
  eps   <- matrix(rnorm(length(sub), mean = 0, sd = sqrt(alpha * sub)),
                  nrow = nrow(sub), dimnames = dimnames(sub))
  x[hit, ] <- pmax(0, sub + eps)
  list(x = x, genes = rownames(x)[hit])
}

test_files <- list_test_runs()

if (length(test_files) != length(GENE_FRACTIONS)) {
  stop("Expected ", length(GENE_FRACTIONS), " test pseudobulks (one per gene ",
       "fraction) but found ", length(test_files), " in ", TEST_RDS_DIR)
}

log_msg("test pseudobulks: %s", paste(basename(test_files), collapse = ", "))

rows <- list()

for (a in seq_along(ALPHAS)) {
  alpha <- ALPHAS[a]

  for (k in seq_along(test_files)) {
    frac     <- GENE_FRACTIONS[k]
    run_name <- tools::file_path_sans_ext(basename(test_files[k]))
    scenario <- paste0("alpha", format(alpha))
    ds       <- sprintf("%s_genes%03d_%s", scenario, round(100 * frac), run_name)
    seed     <- SEED + 1000L * a + k

    rds_file  <- file.path(out_rds,  paste0(ds, ".rds"))
    h5ad_file <- file.path(out_h5ad, paste0(ds, ".h5ad"))

    if (!outputs_exist(rds_file, h5ad_file, label = ds)) {
      log_msg("%s: alpha = %s, %d%% of genes, seed %d", ds, format(alpha),
              round(100 * frac), seed)

      set.seed(seed)

      bulk <- readRDS(test_files[k])
      x <- as.matrix(bulk$bulk_expression_profiles)
      storage.mode(x) <- "double"

      noisy <- add_noise(x, alpha, frac)

      bulk$bulk_expression_profiles <- noisy$x
      bulk$noise <- list(alpha = alpha, gene_fraction = frac,
                         n_genes_affected = length(noisy$genes),
                         affected_genes = noisy$genes, seed = seed,
                         source_file = test_files[k])

      saveRDS(bulk, rds_file)
      export_bulk_h5ad(bulk, h5ad_file)

      rm(bulk, x, noisy); gc(verbose = FALSE)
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

write_manifest(rows, "noise")
