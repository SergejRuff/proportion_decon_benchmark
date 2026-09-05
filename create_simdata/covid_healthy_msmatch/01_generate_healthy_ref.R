rm(list=ls())

# ==== path handling for linux server/windows pc ==== #
if(.Platform$OS.type == "unix"){
  os_prefix <- "/home/ag_bioinf/"
}else{
  os_prefix <- "G:/tiergenomik/AG_bioinf/"
}

# ==== Import libraries ==== #
library(Seurat)
library(tidyverse)
library(SingleCellExperiment)
library(schard)
library(BayesPrism)

# helper functions
source(paste0(os_prefix,'research/Ruff_Sergej/10_compare_deconvolution_methods/analysis/code/create_simdata/create_sim_helper_functions.R'))

# ==== Set for reproducibility ==== #
set.seed(666)

# ============================= #
# Create all output directories #
# ============================= #
output_dir_base <- paste0(os_prefix,'research/Ruff_Sergej/10_compare_deconvolution_methods/analysis/data_derived')
output_cov <- file.path(output_dir_base,'covid_immune_atlas/split')
ensure_dir(output_cov)

# ========================================== #
# Load full COVID immune atlas dataset       #
# ========================================== #
cov <- schard::h5ad2seurat(paste0(os_prefix,'research/Ruff_Sergej/08_datacollection/covid_datasets/sc/covid_immune_atlas/covid_ds.h5ad'),use.raw=TRUE)


healthy_only <- cov[, cov$disease %in% 'normal']

cov_gt = paste0(os_prefix,"research/Ruff_Sergej/10_compare_deconvolution_methods/analysis/data_derived/covid_immune_atlas/pseudo_bulk_all")
bulk = readRDS(list.files(cov_gt,full.names = TRUE)[[2]])

healthy_only$cell_type_original <- as.character(healthy_only$cell_type)
healthy_only$cell_type <- as.character(healthy_only$cell_type)

healthy_only$cell_type[healthy_only$cell_type %in% c(
  "IgG plasmablast",
  "plasmablast"
)] <- "plasmablast"

healthy_only$cell_type[healthy_only$cell_type %in% c(
  "memory B cell",
  "naive B cell",
  "transitional stage B cell"
)] <- "B cell"

healthy_only$cell_type[healthy_only$cell_type %in% c(
  "activated CD4-positive, alpha-beta T cell, human",
  "central memory CD4-positive, alpha-beta T cell",
  "naive thymus-derived CD4-positive, alpha-beta T cell"
)] <- "CD4 T cell"

healthy_only$cell_type[healthy_only$cell_type %in% c(
  "effector memory CD8-positive, alpha-beta T cell",
  "naive thymus-derived CD8-positive, alpha-beta T cell"
)] <- "CD8 T cell"

healthy_only <- healthy_only[, healthy_only$cell_type != "lymphocyte"]

cat("Cell types after collapsing:\n")
print(sort(table(healthy_only$cell_type), decreasing = TRUE))

ct_bulk <- colnames(bulk$ground_truth_proportions)

setdiff(ct_bulk, unique(healthy_only$cell_type))
setdiff(unique(healthy_only$cell_type), ct_bulk)

healthy_only <- healthy_only[, healthy_only$cell_type %in% ct_bulk]
healthy_only$cell_type <- factor(healthy_only$cell_type, levels = ct_bulk)
Idents(healthy_only) <- healthy_only$cell_type

stopifnot(setequal(levels(healthy_only$cell_type), ct_bulk))
table(healthy_only$cell_type)

library(Matrix)
library(org.Hs.eg.db)
library(AnnotationDbi)

cnt <- LayerData(healthy_only, assay = "RNA", layer = "counts")

sym  <- unname(mapIds(org.Hs.eg.db,
                      keys = sub("\\..*$", "", rownames(cnt)),
                      keytype = "ENSEMBL", column = "SYMBOL", multiVals = "first"))
keep <- !is.na(sym) & sym != ""

cnt <- fac2sparse(factor(sym[keep])) %*% cnt[keep, , drop = FALSE]

meta <- healthy_only[[]]
red  <- Reductions(healthy_only)
old  <- healthy_only

healthy_only <- CreateSeuratObject(counts = cnt, meta.data = meta,
                                   assay = "RNA", project = "healthy_only",
                                   min.cells = 0, min.features = 0)
healthy_only <- NormalizeData(healthy_only, verbose = FALSE)
for (r in red) healthy_only[[r]] <- old[[r]]
Idents(healthy_only) <- healthy_only$cell_type

rm(old, cnt); gc()

cat(sum(keep), "mapped ->", nrow(healthy_only), "unique symbols\n")
head(rownames(healthy_only))

# ===================================================== #
# BayesPrism gene cleanup on the healthy reference       #
# - Rb / Mrp / other_Rb / MALAT1 / chrM / chrX / chrY     #
# - protein-coding genes only                            #
# Runs BEFORE quasar_sim_bulk(), so the simulated bulk    #
# is built from the filtered gene set as well.            #
# ===================================================== #

assay_use   <- "RNA"
gene_group  <- c("Rb", "Mrp", "MALAT1", "other_Rb", "chrM", "chrX", "chrY")

# 0 = no expression-based filtering inside cleanup.genes()
exp_cells   <- 0

# symbol-based safety net for MT/ribosomal genes BayesPrism's lists may miss
extra_regex_cleanup <- TRUE
extra_regex <- "^MT-|^mt-|^MTRNR|^RPL[0-9]|^RPS[0-9]|^MRPL[0-9]|^MRPS[0-9]"

# max dense matrix size (GB) we are willing to build for cleanup.genes()
max_dense_gb <- 8

get_counts <- function(obj, assay = "RNA") {
  tryCatch(
    SeuratObject::LayerData(obj, assay = assay, layer = "counts"),
    error = function(e) GetAssayData(obj, assay = assay, slot = "counts")
  )
}

counts_ref <- get_counts(healthy_only, assay_use)   # genes x cells (sparse)
stopifnot(!is.null(rownames(counts_ref)))

n_genes <- nrow(counts_ref)
n_cells <- ncol(counts_ref)
est_gb  <- n_genes * n_cells * 8 / 1e9
cat(sprintf("\nDense matrix would be %.1f GB (%d genes x %d cells)\n",
            est_gb, n_genes, n_cells))

if (est_gb <= max_dense_gb) {
  scrna <- as.matrix(Matrix::t(counts_ref))                 # cells x genes
} else {
  if (exp_cells != 0) {
    stop("Matrix too large for a dense conversion but exp_cells != 0. ",
         "Set exp_cells <- 0 or raise max_dense_gb.")
  }
  # draw the probe cells without disturbing the RNG stream used downstream
  rng_state  <- if (exists(".Random.seed", envir = .GlobalEnv)) get(".Random.seed", envir = .GlobalEnv) else NULL
  probe_cells <- withr::with_preserve_seed(
    sample(colnames(counts_ref), min(500L, n_cells))
  )
  if (!is.null(rng_state)) assign(".Random.seed", rng_state, envir = .GlobalEnv)
  cat("Too large -> using a probe matrix of", length(probe_cells),
      "cells (all genes) for gene selection.\n")
  scrna <- as.matrix(Matrix::t(counts_ref[, probe_cells, drop = FALSE]))
}

cat("Matrix handed to BayesPrism:", nrow(scrna), "cells x", ncol(scrna), "genes\n")

cat("Running cleanup.genes() ...\n")
scrna.filtered <- cleanup.genes(input      = scrna,
                                input.type = "count.matrix",
                                species    = "hs",
                                gene.group = gene_group,
                                exp.cells  = exp_cells)
cat("After cleanup.genes():", ncol(scrna.filtered), "genes\n")

cat("Running select.gene.type(gene.type = 'protein_coding') ...\n")
scrna.filtered.pc <- select.gene.type(scrna.filtered, gene.type = "protein_coding")

genes_keep <- colnames(scrna.filtered.pc)
cat("After protein-coding selection:", length(genes_keep), "genes\n")

rm(scrna, scrna.filtered, scrna.filtered.pc, counts_ref); gc()

if (extra_regex_cleanup) {
  leftovers <- grep(extra_regex, genes_keep, value = TRUE)
  if (length(leftovers) > 0) {
    cat("Additionally removing", length(leftovers),
        "MT/ribosomal genes missed by BayesPrism:\n")
    print(leftovers)
    genes_keep <- setdiff(genes_keep, leftovers)
  } else {
    cat("No leftover MT/ribosomal genes after BayesPrism cleanup.\n")
  }
}

genes_keep    <- intersect(rownames(healthy_only), genes_keep)  # keep order
genes_removed <- setdiff(rownames(healthy_only), genes_keep)
stopifnot(length(genes_keep) > 0)

n_cells_before    <- ncol(healthy_only)
cell_names_before <- colnames(healthy_only)

healthy_only <- subset(healthy_only, features = genes_keep)

if (length(VariableFeatures(healthy_only)) > 0) {
  VariableFeatures(healthy_only) <- intersect(VariableFeatures(healthy_only), genes_keep)
}
healthy_only$cell_type <- factor(healthy_only$cell_type, levels = ct_bulk)
Idents(healthy_only) <- healthy_only$cell_type

stopifnot(inherits(healthy_only, "Seurat"))
stopifnot(nrow(healthy_only) == length(genes_keep))
stopifnot(ncol(healthy_only) == n_cells_before)
stopifnot(identical(colnames(healthy_only), cell_names_before))
stopifnot(setequal(levels(healthy_only$cell_type), ct_bulk))

cat("\nFiltered reference:", nrow(healthy_only), "genes x", ncol(healthy_only), "cells\n")
cat("Genes removed:", length(genes_removed), "\n")

chk <- rownames(healthy_only)
cat("Remaining MT- genes:      ", sum(grepl("^MT-|^mt-", chk)), "\n")
cat("Remaining RPL/RPS genes:  ", sum(grepl("^RPL[0-9]|^RPS[0-9]", chk)), "\n")
cat("Remaining MRPL/MRPS genes:", sum(grepl("^MRPL[0-9]|^MRPS[0-9]", chk)), "\n")
cat("MALAT1 present:           ", "MALAT1" %in% chk, "\n")
cat("XIST present:             ", "XIST" %in% chk, "\n")

cat("\nCell type counts after gene filtering:\n")
print(table(healthy_only$cell_type))

write.csv(data.frame(gene = genes_removed),
          file = file.path(output_cov, 'healthy_ref_genes_removed_bayesprism.csv'),
          row.names = FALSE)
write.csv(data.frame(gene = genes_keep),
          file = file.path(output_cov, 'healthy_ref_genes_kept_bayesprism.csv'),
          row.names = FALSE)

health_bulk <- quasar_sim_bulk(healthy_only,n_bulk_samples = NULL,
                              cells_per_bulk = 500,
                              cell_type_column = "cell_type",
                              # patient_id_column = 'donor_id',
                              seet = 100,
                              return_used_samples = TRUE,
                              return_patient_metadata = TRUE,
                              verbose = TRUE)


saveRDS(health_bulk,paste0(output_cov,"/train_healthy_pb.RDS"))
saveRDS(healthy_only,paste0(output_cov,"/train_healthy_ref.RDS"))