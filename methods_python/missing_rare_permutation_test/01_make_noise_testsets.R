rm(list = ls())

# Technical (gene-wise multiplicative) noise on the base test set.
# One run per condition; the unchanged base test set is the baseline
# (task "baseline_test" in manifest_baseline.tsv, plotted at 0% genes).

suppressPackageStartupMessages(library(Matrix))
source("bench_helpers.R")
source_quasar_io()
require_base_data()

NOISE_TYPES    <- c("uniform", "binary")
GENE_FRACTIONS <- c(0.05, 0.10, 0.15, 0.20)
out_rds  <- file.path(BENCH_DATA, "noise", "rds")
out_h5ad <- file.path(BENCH_DATA, "noise", "h5ad")
for (d in c(out_rds, out_h5ad)) dir.create(d, recursive = TRUE, showWarnings = FALSE)

add_noise <- function(x, noise_type, gene_fraction) {
  stopifnot(noise_type %in% NOISE_TYPES, gene_fraction > 0, gene_fraction <= 1,
            nrow(x) > 0, ncol(x) > 0, all(is.finite(x)), all(x >= 0))
  n_hit <- max(1L, round(gene_fraction * nrow(x)))
  hit <- sort(sample.int(nrow(x), n_hit))
  factors <- if (noise_type == "uniform") runif(n_hit, 0.9, 1.1) else
    sample(c(0.8, 1.2), n_hit, replace = TRUE)
  # One factor per gene, shared across all samples of the test set.
  x[hit, ] <- sweep(x[hit, , drop = FALSE], 1L, factors, "*")
  list(x = x, genes = rownames(x)[hit], factors = factors)
}

base <- readRDS(BASE_TEST_RDS)
rows <- list()
for (a in seq_along(NOISE_TYPES)) {
  noise_type <- NOISE_TYPES[a]
  for (j in seq_along(GENE_FRACTIONS)) {
    frac <- GENE_FRACTIONS[j]
    ds   <- sprintf("noise_%s_genes%03d", noise_type, round(100 * frac))
    seed <- SEED + 100000L * a + 1000L * j
    rds_file  <- file.path(out_rds,  paste0(ds, ".rds"))
    h5ad_file <- file.path(out_h5ad, paste0(ds, ".h5ad"))
    if (!outputs_exist(rds_file, h5ad_file, label = ds)) {
      set.seed(seed)
      bulk <- base
      x <- as.matrix(bulk$bulk_expression_profiles)
      storage.mode(x) <- "double"
      noisy <- add_noise(x, noise_type, frac)
      bulk$bulk_expression_profiles <- noisy$x
      bulk$noise <- list(design = "multiplicative_v2", type = noise_type,
        gene_fraction = frac, n_genes_affected = length(noisy$genes),
        affected_genes = noisy$genes, factors = setNames(noisy$factors, noisy$genes),
        factor_scope = "gene_shared_across_samples", seed = seed,
        source_file = BASE_TEST_RDS)
      stopifnot(identical(bulk$ground_truth_proportions, base$ground_truth_proportions))
      saveRDS(bulk, rds_file)
      export_bulk_h5ad(bulk, h5ad_file)
      rm(bulk, x, noisy); gc(verbose = FALSE)
    }
    rows[[length(rows) + 1L]] <- manifest_row(paste0("noise_", noise_type), ds, rds_file, h5ad_file)
  }
}
write_manifest(rows, "noise")
