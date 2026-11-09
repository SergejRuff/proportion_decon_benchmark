rm(list = ls())

# Cell-state shift (ADTD-style cell-type-specific perturbation) on the base
# test set:
#
#   Y'[g, i] = Y[g, i] + a_g * C_k(g)[g, i]
#
# C_k[g, i] is the exact summed expression of gene g in the cells of type k
# that were sampled into pseudobulk i (rebuilt from used_samples_by_ct). This
# scales cell type k's expression of gene g by (1 + a_g) without changing the
# cell-type proportions. Because a_g >= -1 and C_k <= Y, no value can become
# negative, so no clipping is needed - also when 100% of genes are perturbed.
#
# Genes: split into a cell-type-specific half and a low-specificity half
# (ranked by max_k X[g,k] / mean(X[g,]) in the TRAINING reference), each half
# in a fixed random order. A fraction f perturbs the first ceil(f*G/2) specific
# and the first floor(f*G/2) low-specificity genes, so selections are nested
# (5% is contained in 10%, ..., 100% = all genes). Each gene keeps its target
# cell type and its factor across fractions. Specific genes target the cell
# type they are most specific for; low-specificity genes a random cell type.
#
# One run per condition; the unchanged base test set is the baseline
# (task "baseline_test", plotted at 0% genes).

suppressPackageStartupMessages({
  library(Matrix)
  library(SeuratObject)
})
source("bench_helpers.R")
source_quasar_io()
require_base_data()

STRENGTHS <- list(
  weak   = c(-0.25, 0.25),
  medium = c(-0.5, 0.5, 1),
  strong = c(-1, -0.5, 1, 2)   # original ADTD factors
)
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

sc_test <- readRDS(BASE_SC_TEST)
counts  <- sc_counts(sc_test)[genes, , drop = FALSE]
check_pseudobulk(base, counts, sc_celltypes(sc_test), "base test set")
rm(sc_test); gc(verbose = FALSE)

log_msg("computing per-cell-type contributions (%d types x %d genes x %d samples)",
        length(cts), length(genes), N)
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

# --- gene specificity from the training reference ------------------------------
sc_train <- readRDS(BASE_SC_TRAIN)
train_counts <- sc_counts(sc_train)
train_ct     <- as.character(sc_train[[CELLTYPE_COL]][, 1])
rm(sc_train); gc(verbose = FALSE)

X <- matrix(0, length(genes), length(cts), dimnames = list(genes, cts))
shared <- intersect(genes, rownames(train_counts))
for (k in cts) {
  cells <- which(train_ct == k)
  if (length(cells)) X[shared, k] <- Matrix::rowMeans(train_counts[shared, cells, drop = FALSE])
}
rm(train_counts); gc(verbose = FALSE)

gene_mean   <- rowMeans(X)
specificity <- X / ifelse(gene_mean > 0, gene_mean, NA_real_)
target_type <- cts[max.col(replace(specificity, is.na(specificity), -Inf), ties.method = "first")]
max_spec    <- apply(specificity, 1, max)
max_spec[!is.finite(max_spec)] <- 0

G <- length(genes)
by_specificity <- order(-max_spec, genes)
n_specific_pool <- ceiling(G / 2)
specific_pool   <- genes[by_specificity[seq_len(n_specific_pool)]]
unspecific_pool <- genes[by_specificity[-seq_len(n_specific_pool)]]

set.seed(SEED + 400L)
specific_order   <- sample(specific_pool)
unspecific_order <- sample(unspecific_pool)
unspecific_target <- setNames(sample(cts, length(unspecific_pool), replace = TRUE), unspecific_pool)

gene_table <- data.frame(
  gene        = c(specific_order, unspecific_order),
  category    = rep(c("cell_type_specific", "low_specificity"),
                    c(length(specific_order), length(unspecific_order))),
  rank_in_category = c(seq_along(specific_order), seq_along(unspecific_order)),
  target_cell_type = c(target_type[match(specific_order, genes)],
                       unname(unspecific_target[unspecific_order])),
  max_specificity  = max_spec[c(specific_order, unspecific_order)],
  stringsAsFactors = FALSE
)

# One factor per gene and strength, fixed across gene fractions.
for (s in seq_along(STRENGTHS)) {
  set.seed(SEED + 500L + s)
  gene_table[[paste0("factor_", names(STRENGTHS)[s])]] <-
    sample(STRENGTHS[[s]], nrow(gene_table), replace = TRUE)
}
saveRDS(list(gene_table = gene_table, signature = X, strengths = STRENGTHS,
             gene_fractions = GENE_FRACTIONS),
        file.path(BENCH_DATA, "shift", "shift_design.rds"))

select_genes <- function(frac) {
  n <- round(frac * G)
  n_spec <- min(ceiling(n / 2), length(specific_order))
  n_unsp <- min(n - n_spec, length(unspecific_order))
  gene_table[(gene_table$category == "cell_type_specific" & gene_table$rank_in_category <= n_spec) |
               (gene_table$category == "low_specificity" & gene_table$rank_in_category <= n_unsp), ]
}

# --- perturbed test sets -------------------------------------------------------
rows <- list()
for (strength in names(STRENGTHS)) {
  for (frac in GENE_FRACTIONS) {
    ds <- sprintf("shift_%s_genes%03d", strength, round(100 * frac))
    rds_file  <- file.path(out_rds,  paste0(ds, ".rds"))
    h5ad_file <- file.path(out_h5ad, paste0(ds, ".h5ad"))

    if (!outputs_exist(rds_file, h5ad_file, label = ds)) {
      sel <- select_genes(frac)
      a   <- sel[[paste0("factor_", strength)]]
      Yp  <- Y
      for (k in unique(sel$target_cell_type)) {
        hit <- sel$target_cell_type == k
        rows_k <- match(sel$gene[hit], genes)
        Yp[rows_k, ] <- Yp[rows_k, , drop = FALSE] + a[hit] * contribution[[k]][rows_k, , drop = FALSE]
      }
      if (min(Yp) < 0) stop(ds, ": negative values after perturbation")

      changed_genes <- sum(rowSums(Yp != Y) > 0)
      log2fc <- log2((rowMeans(Yp[sel$gene, , drop = FALSE]) + 1) /
                       (rowMeans(Y[sel$gene, , drop = FALSE]) + 1))
      log_msg("%s: %d genes selected (%.1f%%), %d changed, median |log2FC| of means %.3f",
              ds, nrow(sel), 100 * nrow(sel) / G, changed_genes, median(abs(log2fc)))

      bulk <- base
      bulk$bulk_expression_profiles <- Yp
      bulk$shift <- list(
        design = "cell_type_specific_exact_contribution_v1",
        strength = strength, factors_available = STRENGTHS[[strength]],
        gene_fraction = frac, n_genes_selected = nrow(sel), n_genes_total = G,
        n_genes_changed = changed_genes,
        selected = data.frame(gene = sel$gene, category = sel$category,
                              target_cell_type = sel$target_cell_type, factor = a,
                              log2fc_of_mean = unname(log2fc[sel$gene])),
        source_file = BASE_TEST_RDS
      )
      stopifnot(identical(bulk$ground_truth_proportions, base$ground_truth_proportions))
      saveRDS(bulk, rds_file)
      export_bulk_h5ad(bulk, h5ad_file)
      rm(bulk, Yp); gc(verbose = FALSE)
    }

    rows[[length(rows) + 1L]] <- manifest_row(paste0("shift_", strength), ds, rds_file, h5ad_file)
  }
}

write_manifest(rows, "shift")
