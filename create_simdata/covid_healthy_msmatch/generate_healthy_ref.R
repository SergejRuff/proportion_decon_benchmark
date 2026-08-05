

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

health_bulk <- quasar_sim_bulk(healthy_only,n_bulk_samples = NULL,
                              cells_per_bulk = 500,
                              cell_type_column = "cell_type",
                              patient_id_column = 'donor_id',
                              seet = 100,
                              return_used_samples = TRUE,
                              return_patient_metadata = TRUE,
                              verbose = TRUE)


saveRDS(health_bulk,paste0(output_cov,"/train_healthy_pb.RDS"))
saveRDS(healthy_only,paste0(output_cov,"/train_healthy_ref.RDS"))