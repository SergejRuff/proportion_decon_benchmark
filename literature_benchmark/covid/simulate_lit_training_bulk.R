#!/usr/bin/env Rscript
## Training pseudobulks for the COVID literature benchmark (Liu et al. bulk), from the
## COVID immune atlas (covid_ds.h5ad). Same procedure as the benchmark reference
## (create_simdata/covid/01_train_test_split_cov.R, 03_simtraindata.R and
## covid_healthy_msmatch/01_generate_healthy_ref.R), with cell classes that match Liu's flow gates:
##   - immature neutrophils are merged into "neutrophil" (flow "Gr"); in the benchmark reference
##     they were dropped by the >= 1000 cells filter, and severe-COVID samples carry their signal
##   - plasmacytoid dendritic cells are kept as a class (flow "pDC")
##   - Tregs and cytotoxic CD4 T cells -> CD4 T cell; activated CD8 -> CD8 T cell;
##     CD56-bright NK -> natural killer cell; IgA/IgG plasmablasts -> plasmablast
##   - dropped (no flow gate, few cells): unassigned "lymphocyte", gamma-delta T, MAIT,
##     double-negative thymocyte, haematopoietic stem cell, erythrocyte
## All atlas donors are used (no test split needed: the evaluation data are Liu's bulk samples).
## COVID-19 (without remission) and healthy ("normal") donors are simulated separately with
## quasar_sim_bulk (500 cells per pseudobulk, donor-specific sampling, 1000 pseudobulks per class
## and group) and concatenated.
## Usage:  Rscript simulate_lit_training_bulk.R [h5ad] [output_dir]
## Output: <output_dir>/lit_training_bulk.rds  (bulk_expression_profiles: genes x pseudobulks,
##         gene symbols; ground_truth_proportions: pseudobulks x cell types; group; cell_counts)
##         -> upload to <PROJ>/data/data_derived/covid_immune_atlas/lit_training_bulk/

suppressPackageStartupMessages({
  library(rhdf5)
  library(Matrix)
  library(AnnotationDbi)
  library(org.Hs.eg.db)
})

args <- commandArgs(trailingOnly = TRUE)
H5AD <- if (length(args) >= 1) args[[1]] else
  "/home/sergej/Schreibtisch/program/10_compare_deconvolution_methods/analysis/data_derived/covid_immune_atlas/covid_ds.h5ad"
OUT_DIR <- if (length(args) >= 2) args[[2]] else
  "/home/sergej/Schreibtisch/program/10_compare_deconvolution_methods/analysis/data_derived/covid_immune_atlas/lit_training_bulk"
QUASAR_DIR <- Sys.getenv("QUASAR_CODE_DIR", "/home/sergej/Schreibtisch/program/quasar/R")
SEED <- 100L
dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)
log_msg <- function(...) message("[", format(Sys.time(), "%H:%M:%S"), "] ", ...)

CLASS_MAP <- c(
  "naive B cell" = "B cell", "memory B cell" = "B cell", "transitional stage B cell" = "B cell",
  "naive thymus-derived CD4-positive, alpha-beta T cell" = "CD4 T cell",
  "central memory CD4-positive, alpha-beta T cell" = "CD4 T cell",
  "activated CD4-positive, alpha-beta T cell, human" = "CD4 T cell",
  "CD4-positive, alpha-beta cytotoxic T cell" = "CD4 T cell",
  "regulatory T cell" = "CD4 T cell",
  "naive thymus-derived CD8-positive, alpha-beta T cell" = "CD8 T cell",
  "effector memory CD8-positive, alpha-beta T cell" = "CD8 T cell",
  "activated CD8-positive, alpha-beta T cell, human" = "CD8 T cell",
  "natural killer cell" = "natural killer cell",
  "CD16-negative, CD56-bright natural killer cell, human" = "natural killer cell",
  "classical monocyte" = "classical monocyte",
  "non-classical monocyte" = "non-classical monocyte",
  "conventional dendritic cell" = "conventional dendritic cell",
  "plasmacytoid dendritic cell, human" = "plasmacytoid dendritic cell",
  "neutrophil" = "neutrophil", "immature neutrophil" = "neutrophil",
  "plasmablast" = "plasmablast", "IgG plasmablast" = "plasmablast", "IgA plasmablast" = "plasmablast",
  "platelet" = "platelet")

## ---------------------------------------------------------------------
## Read the atlas (raw counts) without loading the reductions
## ---------------------------------------------------------------------
log_msg("Reading ", H5AD)
obs_cat <- function(name) { x <- h5read(H5AD, paste0("/obs/", name)); as.character(x$categories)[x$codes + 1L] }
meta <- data.frame(cell_type_original = obs_cat("cell_type"), disease = obs_cat("disease"),
                   disease_general = obs_cat("disease_general"), donor_id = obs_cat("donor_id"))
rownames(meta) <- as.character(h5read(H5AD, "/obs/_index"))
genes_ens <- as.character(h5read(H5AD, "/raw/var/_index"))
keep_cells <- (meta$disease == "COVID-19" & meta$disease_general != "COVID-19 Remission") | meta$disease == "normal"
keep_cells <- keep_cells & meta$cell_type_original %in% names(CLASS_MAP)

X <- new("dgCMatrix",
         i = as.integer(h5read(H5AD, "/raw/X/indices")),
         p = as.integer(h5read(H5AD, "/raw/X/indptr")),
         x = as.numeric(h5read(H5AD, "/raw/X/data")),
         Dim = c(length(genes_ens), nrow(meta)),
         Dimnames = list(genes_ens, rownames(meta)))
h5closeAll()
X <- X[, keep_cells, drop = FALSE]
meta <- meta[keep_cells, , drop = FALSE]
meta$cell_type <- unname(CLASS_MAP[meta$cell_type_original])
meta$group <- ifelse(meta$disease == "normal", "healthy", "covid")
invisible(gc())
log_msg("Cells kept: ", ncol(X), " (", sum(meta$group == "covid"), " COVID, ", sum(meta$group == "healthy"), " healthy)")

## Ensembl -> symbol (as for the healthy benchmark reference); duplicated symbols are summed
sym <- unname(mapIds(org.Hs.eg.db, keys = sub("\\..*$", "", rownames(X)), keytype = "ENSEMBL",
                     column = "SYMBOL", multiVals = "first"))
ok <- !is.na(sym) & sym != ""
X <- fac2sparse(factor(sym[ok])) %*% X[ok, , drop = FALSE]
X <- as(X, "CsparseMatrix")
invisible(gc())
log_msg("Genes after symbol mapping: ", nrow(X))

## Cell QC and gene filter as in the benchmark reference
mt <- grepl("^MT-", rownames(X))
n_genes <- Matrix::colSums(X > 0)
pct_mt <- 100 * Matrix::colSums(X[mt, , drop = FALSE]) / pmax(Matrix::colSums(X), 1)
qc <- n_genes >= 200 & pct_mt <= 5
X <- X[, qc, drop = FALSE]; meta <- meta[qc, , drop = FALSE]
X <- X[Matrix::rowSums(X > 0) >= 3, , drop = FALSE]
invisible(gc())
log_msg("After QC: ", ncol(X), " cells, ", nrow(X), " genes")

cell_counts <- as.data.frame.matrix(table(meta$cell_type, meta$group))
print(cell_counts)
n_donors <- tapply(meta$donor_id, list(meta$cell_type, meta$group), function(d) length(unique(d)))
print(n_donors)

## ---------------------------------------------------------------------
## Simulation (QUASAR's simulator, as for the benchmark training pseudobulks)
## ---------------------------------------------------------------------
for (f in sort(list.files(QUASAR_DIR, pattern = "\\.[Rr]$", full.names = TRUE)))
  suppressPackageStartupMessages(source(f))
classes <- sort(unique(meta$cell_type))
simulate_group <- function(g) {
  idx <- which(meta$group == g)
  log_msg("Simulating ", g, " pseudobulks from ", length(idx), " cells")
  sim <- quasar_sim_bulk(X[, idx, drop = FALSE], meta[idx, , drop = FALSE],
                         n_bulk_samples = NULL, cells_per_bulk = 500,
                         cell_type_column = "cell_type", patient_id_column = "donor_id",
                         seet = SEED, verbose = TRUE)
  e <- sim$bulk_expression_profiles
  p <- as.matrix(sim$ground_truth_proportions)
  if (nrow(p) != ncol(e) && ncol(p) == ncol(e)) p <- t(p)
  miss <- setdiff(classes, colnames(p))
  if (length(miss)) p <- cbind(p, matrix(0, nrow(p), length(miss), dimnames = list(NULL, miss)))
  p <- p[, classes, drop = FALSE]
  colnames(e) <- rownames(p) <- paste0(g, "_", seq_len(ncol(e)))
  list(e = e, p = p)
}
parts <- lapply(c("covid", "healthy"), simulate_group)
genes <- Reduce(intersect, lapply(parts, function(s) rownames(s$e)))
out <- list(
  bulk_expression_profiles = do.call(cbind, lapply(parts, function(s) as.matrix(s$e[genes, , drop = FALSE]))),
  ground_truth_proportions = do.call(rbind, lapply(parts, `[[`, "p")),
  group = rep(c("covid", "healthy"), vapply(parts, function(s) ncol(s$e), integer(1))),
  cell_counts = cell_counts,
  n_donors = n_donors,
  class_map = CLASS_MAP,
  settings = list(source = H5AD, cells_per_bulk = 500, seed = SEED, qc = "n_genes >= 200, MT <= 5%, genes in >= 3 cells",
                  groups = "COVID-19 without remission; normal"),
  created = format(Sys.time(), tz = "UTC", usetz = TRUE))
stopifnot(all(abs(rowSums(out$ground_truth_proportions) - 1) < 1e-6))
path <- file.path(OUT_DIR, "lit_training_bulk.rds")
saveRDS(out, path)
log_msg(sprintf("Saved %s: %d genes x %d pseudobulks, %d cell types", path,
                nrow(out$bulk_expression_profiles), ncol(out$bulk_expression_profiles), length(classes)))
print(round(colMeans(out$ground_truth_proportions), 3))
