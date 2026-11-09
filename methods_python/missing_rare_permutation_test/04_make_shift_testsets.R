rm(list = ls())

# Cell-state shift on the base test set (ADTD regulation model Y = (Delta * X) C):
#
#   Y'[g, i] = sum_k Delta[g, k] * C_k[g, i]
#
# C_k[g, i] is the exact summed expression of gene g in the cells of type k
# that were sampled into pseudobulk i (rebuilt from used_samples_by_ct).
# Every cell type of a selected gene gets its own factor Delta[g, k], so the
# SHAPE of each cell type's expression profile changes and the reference no
# longer matches the bulk. This differs from gene-wise noise, which scales a
# gene equally in all cell types and leaves the profiles' relative shapes intact.
#
#   Delta[g, k] = 2^(sigma * z[g, k])
#   z[g, k]     = sqrt(0.8) * u[module(g), k] + sqrt(0.2) * e[g, k]
#
#   - Structured, not independent: every gene belongs to the "marker module"
#     of the cell type it is most specific for (training reference). For each
#     cell type k and module m one shared shift u[m, k] ~ N(0, 1) is drawn, so
#     e.g. all monocyte markers rise or fall together inside T cells, like an
#     activation programme. e[g, k] ~ N(0, 1) adds gene-level variation (20%).
#     Independent shifts largely cancel in a fit over thousands of genes;
#     coordinated ones do not, which is what makes this a real robustness test.
#   - z is fixed across samples (a systematic shift of the test domain, not
#     sample noise) and shared by all strengths, so weak, medium and strong are
#     the same shift at increasing size (sigma = 0.5 / 1 / 2 in log2 units);
#   - Delta > 0, so no value can become negative and nothing is clipped;
#   - within the selected genes, Delta is rescaled per cell type so that the
#     cell type's total expression (training-reference mean profile) is kept.
#     Otherwise a cell type that drew larger factors would simply look more
#     abundant, which is not a robustness question. Unselected genes are not
#     touched.
#
# Genes are taken from one fixed random order, so selections are nested
# (5% is contained in 10%, ..., 100% = all genes perturbed in all cell types).
# Cell-type proportions are unchanged. One run per condition; the unchanged
# base test set is the baseline (task "baseline_test", plotted at 0% genes).

suppressPackageStartupMessages({
  library(Matrix)
  library(SeuratObject)
})
source("bench_helpers.R")
source_quasar_io()
require_base_data()

STRENGTHS <- c(weak = 0.5, medium = 1, strong = 2)      # sigma of log2 Delta
SHARED_VARIANCE <- 0.8                                # module-level share of z
GENE_FRACTIONS <- c(0.05, 0.10, 0.15, 0.20, 0.30, 0.40, 0.50,
                    0.60, 0.70, 0.80, 0.90, 1.00)

out_rds  <- file.path(BENCH_DATA, "shift", "rds")
out_h5ad <- file.path(BENCH_DATA, "shift", "h5ad")
for (d in c(out_rds, out_h5ad)) dir.create(d, recursive = TRUE, showWarnings = FALSE)

# --- exact per-cell-type contributions to the base test pseudobulks -------------
base   <- readRDS(BASE_TEST_RDS)
Y      <- base$bulk_expression_profiles
genes  <- rownames(Y)
cts    <- colnames(base$ground_truth_proportions)
N      <- ncol(Y)
G      <- length(genes)

sc_test <- readRDS(BASE_SC_TEST)
counts  <- sc_counts(sc_test)[genes, , drop = FALSE]
check_pseudobulk(base, counts, sc_celltypes(sc_test), "base test set")
rm(sc_test); gc(verbose = FALSE)

log_msg("computing per-cell-type contributions (%d types x %d genes x %d samples)",
        length(cts), G, N)
contribution <- lapply(setNames(cts, cts), function(k) {
  ids <- lapply(base$used_samples_by_ct, function(x) names(x[[k]]))
  S <- Matrix::sparseMatrix(i = match(unlist(ids), colnames(counts)),
                            j = rep.int(seq_len(N), lengths(ids)), x = 1,
                            dims = c(ncol(counts), N))
  out <- as.matrix(counts %*% S)
  dimnames(out) <- dimnames(Y)
  out
})
stopifnot(max(abs(Reduce(`+`, contribution) - Y)) == 0)
rm(counts); gc(verbose = FALSE)

# --- mean expression per cell type from the training reference -----------------
# Used only to keep each cell type's total expression constant.
sc_train <- readRDS(BASE_SC_TRAIN)
train_counts <- sc_counts(sc_train)
train_ct     <- as.character(sc_train[[CELLTYPE_COL]][, 1])
rm(sc_train); gc(verbose = FALSE)

X <- matrix(0, G, length(cts), dimnames = list(genes, cts))
shared <- intersect(genes, rownames(train_counts))
for (k in cts) {
  cells <- which(train_ct == k)
  if (length(cells)) X[shared, k] <- Matrix::rowMeans(train_counts[shared, cells, drop = FALSE])
}
rm(train_counts); gc(verbose = FALSE)

# --- fixed design: gene order, marker modules and shifts -------------------------
gene_mean   <- rowMeans(X)
specificity <- X / ifelse(gene_mean > 0, gene_mean, NA_real_)
module      <- cts[max.col(replace(specificity, is.na(specificity), -Inf), ties.method = "first")]

set.seed(SEED + 400L)
gene_order <- sample(genes)
u <- matrix(stats::rnorm(length(cts)^2), length(cts), length(cts),
            dimnames = list(module = cts, celltype = cts))
e <- matrix(stats::rnorm(G * length(cts)), G, length(cts), dimnames = list(genes, cts))
z <- sqrt(SHARED_VARIANCE) * u[module, , drop = FALSE] + sqrt(1 - SHARED_VARIANCE) * e
rownames(z) <- genes

saveRDS(list(gene_order = gene_order, module = setNames(module, genes), u = u, z = z,
             signature = X, strengths = STRENGTHS, shared_variance = SHARED_VARIANCE,
             gene_fractions = GENE_FRACTIONS),
        file.path(BENCH_DATA, "shift", "shift_design.rds"))

# Delta for the selected genes, rescaled per cell type to keep its total expression.
make_delta <- function(sel, sigma) {
  delta <- 2^(sigma * z[sel, , drop = FALSE])
  for (k in cts) {
    before <- sum(X[sel, k])
    after  <- sum(delta[, k] * X[sel, k])
    if (before > 0 && after > 0) delta[, k] <- delta[, k] * before / after
  }
  delta
}

# --- perturbed test sets -------------------------------------------------------
rows <- list()
for (strength in names(STRENGTHS)) {
  sigma <- STRENGTHS[[strength]]
  for (frac in GENE_FRACTIONS) {
    ds <- sprintf("shift_%s_genes%03d", strength, round(100 * frac))
    rds_file  <- file.path(out_rds,  paste0(ds, ".rds"))
    h5ad_file <- file.path(out_h5ad, paste0(ds, ".h5ad"))

    if (!outputs_exist(rds_file, h5ad_file, label = ds)) {
      sel   <- gene_order[seq_len(round(frac * G))]
      rows_sel <- match(sel, genes)
      delta <- make_delta(sel, sigma)

      Yp <- Y
      for (k in cts) {
        Yp[rows_sel, ] <- Yp[rows_sel, , drop = FALSE] +
          (delta[, k] - 1) * contribution[[k]][rows_sel, , drop = FALSE]
      }
      if (min(Yp) < 0) stop(ds, ": negative values after perturbation")

      changed_genes <- sum(rowSums(Yp[rows_sel, , drop = FALSE] != Y[rows_sel, , drop = FALSE]) > 0)
      log2fc <- log2((rowMeans(Yp[rows_sel, , drop = FALSE]) + 1) /
                       (rowMeans(Y[rows_sel, , drop = FALSE]) + 1))
      log_msg(paste0("%s: %d genes x %d cell types shifted (%.0f%% of genes), %d genes changed, ",
                     "median |log2 Delta| %.2f, median |log2FC| of bulk gene means %.3f"),
              ds, length(sel), length(cts), 100 * frac, changed_genes,
              median(abs(log2(delta))), median(abs(log2fc)))

      bulk <- base
      bulk$bulk_expression_profiles <- Yp
      bulk$shift <- list(
        design = "celltype_specific_structured_lognormal_v3",
        strength = strength, sigma_log2 = sigma,
        gene_fraction = frac, n_genes_selected = length(sel), n_genes_total = G,
        n_genes_changed = changed_genes,
        delta = delta,
        log2fc_of_bulk_mean = setNames(log2fc, sel),
        source_file = BASE_TEST_RDS
      )
      stopifnot(identical(bulk$ground_truth_proportions, base$ground_truth_proportions))
      saveRDS(bulk, rds_file)
      export_bulk_h5ad(bulk, h5ad_file)
      rm(bulk, Yp, delta); gc(verbose = FALSE)
    }

    rows[[length(rows) + 1L]] <- manifest_row(paste0("shift_", strength), ds, rds_file, h5ad_file)
  }
}

write_manifest(rows, "shift")
