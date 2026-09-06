################################################################################
# Gene-level cleanup of the COVID immune atlas TRAINING set with BayesPrism
#
# - loads   .../covid_immune_atlas/split/train_cov_imm.RDS
# - removes Rb / Mrp / other_Rb / MALAT1 / chrM / chrX / chrY genes
#   via BayesPrism::cleanup.genes()
# - keeps only protein-coding genes via BayesPrism::select.gene.type()
# - subsets the Seurat object to the surviving genes (stays a Seurat object)
# - overwrites train_cov_imm.RDS with the filtered object
################################################################################

rm(list = ls())

# ==== path handling for linux server/windows pc ==== #
if (.Platform$OS.type == "unix") {
  os_prefix <- "/home/ag_bioinf/"
} else {
  os_prefix <- "G:/tiergenomik/AG_bioinf/"
}

# ==== Import libraries ==== #
library(Seurat)
library(SeuratObject)
library(Matrix)
library(tidyverse)
library(BayesPrism)

set.seed(666)

# ============================= #
# Paths                          #
# ============================= #
output_dir_base <- paste0(os_prefix,
                          'research/Ruff_Sergej/10_compare_deconvolution_methods/analysis/data_derived')
output_cov  <- file.path(output_dir_base, 'covid_immune_atlas/split')
train_file  <- file.path(output_cov, 'train_cov_imm.RDS')

stopifnot(file.exists(train_file))

# ============================= #
# Options                        #
# ============================= #
assay_use   <- "RNA"

# gene groups passed to BayesPrism::cleanup.genes()
gene_group  <- c("Rb", "Mrp", "MALAT1", "other_Rb", "chrM", "chrX", "chrY")

# expression filter inside cleanup.genes(). 0 = do not filter on expression
# (gene-level filtering was already done in the split script: >= 3 cells).
exp_cells   <- 0

# additionally drop any MT-/ribosomal genes that BayesPrism's lists may have
# missed (symbol-based safety net). Set to FALSE for pure BayesPrism behaviour.
extra_regex_cleanup <- TRUE
extra_regex <- "^MT-|^mt-|^MTRNR|^RPL[0-9]|^RPS[0-9]|^MRPL[0-9]|^MRPS[0-9]"

# write train_cov_imm_prefilter.RDS before overwriting (set FALSE to skip)
make_backup <- TRUE

# max dense matrix size (GB) we are willing to build for cleanup.genes().
# Above this, a random subset of cells is used as a "probe" matrix - this is
# lossless because with exp_cells = 0 the gene decision depends only on gene
# names, not on the counts themselves.
max_dense_gb <- 8

# ============================= #
# Load training object           #
# ============================= #
cat("Loading:", train_file, "\n")
cov_train <- readRDS(train_file)
DefaultAssay(cov_train) <- assay_use

cov_train$cell_type <- droplevels(cov_train$cell_type)

cat("Input object:", nrow(cov_train), "genes x", ncol(cov_train), "cells\n\n")

# counts accessor that works for Seurat v5 and v4
get_counts <- function(obj, assay = "RNA") {
  tryCatch(
    SeuratObject::LayerData(obj, assay = assay, layer = "counts"),
    error = function(e) GetAssayData(obj, assay = assay, slot = "counts")
  )
}

counts <- get_counts(cov_train, assay_use)   # genes x cells (sparse)
stopifnot(!is.null(rownames(counts)))

# ================================================== #
# Build the cells x genes matrix BayesPrism expects   #
# ================================================== #
n_genes <- nrow(counts)
n_cells <- ncol(counts)
est_gb  <- n_genes * n_cells * 8 / 1e9
cat(sprintf("Dense matrix would be %.1f GB (%d genes x %d cells)\n",
            est_gb, n_genes, n_cells))

if (est_gb <= max_dense_gb) {
  scrna <- as.matrix(Matrix::t(counts))                 # cells x genes
} else {
  if (exp_cells != 0) {
    stop("Matrix too large for a dense conversion but exp_cells != 0. ",
         "Set exp_cells <- 0 or raise max_dense_gb.")
  }
  probe_cells <- sample(colnames(counts), min(500L, n_cells))
  cat("Too large -> using a probe matrix of", length(probe_cells),
      "cells (all genes) for gene selection.\n")
  scrna <- as.matrix(Matrix::t(counts[, probe_cells, drop = FALSE]))
}

cat("Matrix handed to BayesPrism:", nrow(scrna), "cells x", ncol(scrna), "genes\n\n")

# ================================================== #
# Step 1: cleanup.genes()                             #
# ================================================== #
cat("Running cleanup.genes() ...\n")
scrna.filtered <- cleanup.genes(input      = scrna,
                                input.type = "count.matrix",
                                species    = "hs",
                                gene.group = gene_group,
                                exp.cells  = exp_cells)

cat("After cleanup.genes():", ncol(scrna.filtered), "genes\n\n")

# ================================================== #
# Step 2: keep protein-coding genes only              #
# ================================================== #
cat("Running select.gene.type(gene.type = 'protein_coding') ...\n")
scrna.filtered.pc <- select.gene.type(scrna.filtered, gene.type = "protein_coding")

genes_keep <- colnames(scrna.filtered.pc)
cat("After protein-coding selection:", length(genes_keep), "genes\n\n")

# free the dense copies as early as possible
rm(scrna, scrna.filtered, scrna.filtered.pc)
invisible(gc())

# ================================================== #
# Step 3: optional symbol-based safety net            #
# ================================================== #
if (extra_regex_cleanup) {
  leftovers <- grep(extra_regex, genes_keep, value = TRUE)
  if (length(leftovers) > 0) {
    cat("Additionally removing", length(leftovers),
        "MT/ribosomal genes missed by BayesPrism:\n")
    print(leftovers)
    genes_keep <- setdiff(genes_keep, leftovers)
    cat("\n")
  } else {
    cat("No leftover MT/ribosomal genes after BayesPrism cleanup.\n\n")
  }
}

genes_keep <- intersect(rownames(cov_train), genes_keep)  # keep original order
genes_removed <- setdiff(rownames(cov_train), genes_keep)

stopifnot(length(genes_keep) > 0)

# ================================================== #
# Step 4: subset the Seurat object                    #
# ================================================== #
cov_train_filtered <- subset(cov_train, features = genes_keep)

# variable features may still point at removed genes
if (length(VariableFeatures(cov_train_filtered)) > 0) {
  VariableFeatures(cov_train_filtered) <-
    intersect(VariableFeatures(cov_train_filtered), genes_keep)
}

stopifnot(inherits(cov_train_filtered, "Seurat"))
stopifnot(nrow(cov_train_filtered) == length(genes_keep))
stopifnot(ncol(cov_train_filtered) == ncol(cov_train))
stopifnot(identical(colnames(cov_train_filtered), colnames(cov_train)))

cat("Filtered object:", nrow(cov_train_filtered), "genes x",
    ncol(cov_train_filtered), "cells\n")
cat("Genes removed:", length(genes_removed), "\n\n")

# sanity checks on the result
chk <- rownames(cov_train_filtered)
cat("Remaining MT- genes:      ", sum(grepl("^MT-|^mt-", chk)), "\n")
cat("Remaining RPL/RPS genes:  ", sum(grepl("^RPL[0-9]|^RPS[0-9]", chk)), "\n")
cat("Remaining MRPL/MRPS genes:", sum(grepl("^MRPL[0-9]|^MRPS[0-9]", chk)), "\n")
cat("MALAT1 present:           ", "MALAT1" %in% chk, "\n")
cat("XIST present:             ", "XIST" %in% chk, "\n\n")

# cells per cell type should be unchanged (this is gene filtering only)
cat("Cell type counts after gene filtering:\n")
print(sort(table(cov_train_filtered$cell_type), decreasing = TRUE))
cat("\n")

# ================================================== #
# Step 5: save (overwrite the original file)          #
# ================================================== #
if (make_backup) {
  backup_file <- file.path(output_cov, 'train_cov_imm_prefilter.RDS')
  if (!file.exists(backup_file)) {
    cat("Writing backup:", backup_file, "\n")
    saveRDS(cov_train, file = backup_file)
  } else {
    cat("Backup already exists, not overwriting:", backup_file, "\n")
  }
}

write.csv(data.frame(gene = genes_removed),
          file = file.path(output_cov, 'train_genes_removed_bayesprism.csv'),
          row.names = FALSE)

write.csv(data.frame(gene = genes_keep),
          file = file.path(output_cov, 'train_genes_kept_bayesprism.csv'),
          row.names = FALSE)

cat("Overwriting:", train_file, "\n")
saveRDS(object = cov_train_filtered, file = train_file)

cat("Done.\n")