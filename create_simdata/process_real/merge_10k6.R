library(Seurat)
library(tidyverse)
library(Matrix)

# ============================= #
# Paths                         #
# ============================= #

output_cov <- "G:/tiergenomik/AG_bioinf/research/Ruff_Sergej/10_compare_deconvolution_methods/analysis/data_derived/real_bulk_pbmc_8k/ref"

rds_6k <- file.path(output_cov, "pbmc6k_annotated_seurat_object.rds")
rds_10k <- file.path(output_cov, "pbmc_10k_annotated.rds")

stopifnot(file.exists(rds_6k))

stopifnot(file.exists(rds_10k))

# ============================= #
# Load objects                  #
# ============================= #

pbmc6k <- readRDS(rds_6k)
pbmc10k <- readRDS(rds_10k)

pbmc6k$celltype = pbmc6k$celltype_manual
# ============================= #
# Add dataset labels            #
# ============================= #

pbmc6k$dataset <- "pbmc6k"
pbmc10k$dataset <- "pbmc10k"

# Make sure annotation column exists
stopifnot("celltype" %in% colnames(pbmc6k@meta.data))
stopifnot("celltype" %in% colnames(pbmc10k@meta.data))

# Standardize cell-type factor levels
celltype_levels <- c(
  "Bcells",
  "CD4Tcells",
  "CD8Tcells",
  "Monocytes",
  "NK",
  "Unknown",
  "dendritics"
)

pbmc6k$celltype <- factor(as.character(pbmc6k$celltype), levels = celltype_levels)
pbmc10k$celltype <- factor(as.character(pbmc10k$celltype), levels = celltype_levels)

# ============================= #
# Merge objects                 #
# ============================= #

pbmc_merged <- merge(
  x = pbmc6k,
  y = list( pbmc10k),
  add.cell.ids = c("pbmc6k", "pbmc10k"),
  project = "pbmc_6k_10k"
)

pbmc_merged$celltype <- factor(
  as.character(pbmc_merged$celltype),
  levels = celltype_levels
)

# ============================= #
# Check merged object           #
# ============================= #

pbmc_merged

table(pbmc_merged$dataset)
table(pbmc_merged$celltype)
table(pbmc_merged$dataset, pbmc_merged$celltype)

# ============================= #
# Save merged object            #
# ============================= #

saveRDS(
  pbmc_merged,
  file = file.path(output_cov, "pbmc6k_10k_merged_annotated_seurat_object.rds")
)

# Export merged annotation table
merged_celltypes <- data.frame(
  Barcode = colnames(pbmc_merged),
  dataset = pbmc_merged$dataset,
  seurat_cluster = pbmc_merged$seurat_clusters,
  Celltype = pbmc_merged$celltype
)

write.table(
  merged_celltypes,
  file = file.path(output_cov, "pbmc6k_10k_merged_celltypes.txt"),
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)

merged_celltype_counts <- as.data.frame(table(
  Dataset = pbmc_merged$dataset,
  Celltype = pbmc_merged$celltype
))

write.table(
  merged_celltype_counts,
  file = file.path(output_cov, "pbmc6k_10k_merged_celltype_counts.txt"),
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)