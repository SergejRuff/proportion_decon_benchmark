rm(list = ls())

suppressPackageStartupMessages(library(Matrix))
source("bench_helpers.R")
source_quasar_io()

# DECODE, Fig. 5: two multiplicative perturbations, 5%-20% affected features.
# https://doi.org/10.1038/s41592-026-03007-y
NOISE_TYPES <- c("uniform", "binary")
GENE_FRACTIONS <- c(0.05, 0.10, 0.15, 0.20)
SEED <- 100
out_rds <- file.path(BENCH_DATA, "noise", "rds")
out_h5ad <- file.path(BENCH_DATA, "noise", "h5ad")
for (d in c(out_rds, out_h5ad)) dir.create(d, recursive = TRUE, showWarnings = FALSE)

add_noise <- function(x, noise_type, gene_fraction) {
  stopifnot(noise_type %in% NOISE_TYPES, gene_fraction > 0, gene_fraction <= 1,
            nrow(x) > 0, ncol(x) > 0, all(is.finite(x)), all(x >= 0))
  n_hit <- max(1L, round(gene_fraction * nrow(x)))
  hit <- sort(sample.int(nrow(x), n_hit))
  factors <- if (noise_type == "uniform") runif(n_hit, 0.9, 1.1) else
    sample(c(0.8, 1.2), n_hit, replace = TRUE)
  # Feature-level implementation: one factor per gene, shared across samples.
  # The paper specifies feature multiplication but not this sharing convention.
  x[hit, ] <- sweep(x[hit, , drop = FALSE], 1L, factors, "*")
  list(x = x, genes = rownames(x)[hit], factors = factors)
}

test_files <- list_test_runs()
log_msg("test pseudobulks: %s", paste(basename(test_files), collapse = ", "))
rows <- list()
for (a in seq_along(NOISE_TYPES)) {
  noise_type <- NOISE_TYPES[a]
  for (j in seq_along(GENE_FRACTIONS)) {
    frac <- GENE_FRACTIONS[j]
    for (k in seq_along(test_files)) {
      run_name <- tools::file_path_sans_ext(basename(test_files[k]))
      scenario <- paste0("noise_", noise_type)
      ds <- sprintf("%s_genes%03d_%s", scenario, round(100 * frac), run_name)
      # Independent, reproducible draw for every design/coverage/run condition.
      seed <- SEED + 100000L * a + 1000L * j + k
      rds_file <- file.path(out_rds, paste0(ds, ".rds"))
      h5ad_file <- file.path(out_h5ad, paste0(ds, ".h5ad"))
      if (!outputs_exist(rds_file, h5ad_file, label = ds)) {
        # Repair a missing export from its saved RDS without replacing either file.
        if (file.exists(rds_file)) {
          bulk <- readRDS(rds_file)
          if (!identical(bulk$noise$design, "decode_multiplicative_v1") ||
              !identical(bulk$noise$type, noise_type) ||
              !isTRUE(all.equal(bulk$noise$gene_fraction, frac))) {
            stop("Existing noise RDS has incompatible metadata: ", rds_file)
          }
        } else {
          set.seed(seed)
          bulk <- readRDS(test_files[k])
          x <- as.matrix(bulk$bulk_expression_profiles)
          storage.mode(x) <- "double"
          noisy <- add_noise(x, noise_type, frac)
          bulk$bulk_expression_profiles <- noisy$x
          bulk$noise <- list(design = "decode_multiplicative_v1", type = noise_type,
            gene_fraction = frac, n_genes_affected = length(noisy$genes),
            affected_genes = noisy$genes, factors = setNames(noisy$factors, noisy$genes),
            factor_scope = "gene_shared_across_samples", seed = seed,
            source_file = test_files[k])
          saveRDS(bulk, rds_file)
          rm(x, noisy)
        }
        if (!file.exists(h5ad_file)) export_bulk_h5ad(bulk, h5ad_file)
        if (any(file.size(c(rds_file, h5ad_file)) <= 0)) {
          stop("Empty noise input exists; inspect it before retrying: ", ds)
        }
        rm(bulk); gc(verbose = FALSE)
      }
      rows[[length(rows) + 1L]] <- list(scenario = scenario, run = k, dataset = ds,
        train_rds = TRAIN_RDS, train_h5ad = TRAIN_H5AD, sc_rds = SC_TRAIN,
        test_rds = rds_file, test_h5ad = h5ad_file)
    }
  }
}
write_manifest(rows, "noise")
