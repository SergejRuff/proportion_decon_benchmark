library(Seurat)
library(tidyverse)
library(Matrix)

# ============================= #
# Paths                         #
# ============================= #

output_cov <- "/home/sergej/Schreibtisch/program/10_compare_deconvolution_methods/analysis/data_derived/real_bulk_pbmc_8k/ref/"

rds_6k <- file.path(output_cov, "pbmc6k_annotated_seurat_object.rds")
rds_8k <- file.path(output_cov, "pbmc8k_annotated_seurat_object.rds")
# rds_10k <- file.path(output_cov, "pbmc10k_annotated_seurat_object.rds")
rds_10k <- "/home/sergej/Schreibtisch/program/10_compare_deconvolution_methods/analysis/data_derived/real_bulk_pbmc_8k/pbmc_10k_annotated.rds"

stopifnot(file.exists(rds_6k))
stopifnot(file.exists(rds_8k))
stopifnot(file.exists(rds_10k))

# ============================= #
# Load objects                  #
# ============================= #

pbmc6k <- readRDS(rds_6k)
pbmc8k <- readRDS(rds_8k)
pbmc10k <- readRDS(rds_10k)
pbmc10k$celltype_manual = pbmc10k$celltype

# ============================= #
# Add dataset labels            #
# ============================= #

pbmc6k$dataset <- "pbmc6k"
pbmc8k$dataset <- "pbmc8k"
pbmc10k$dataset <- "pbmc10k"

# Make sure annotation column exists
stopifnot("celltype_manual" %in% colnames(pbmc6k@meta.data))
stopifnot("celltype_manual" %in% colnames(pbmc8k@meta.data))
stopifnot("celltype_manual" %in% colnames(pbmc10k@meta.data))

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

pbmc6k$celltype_manual <- factor(as.character(pbmc6k$celltype_manual), levels = celltype_levels)
pbmc8k$celltype_manual <- factor(as.character(pbmc8k$celltype_manual), levels = celltype_levels)
pbmc10k$celltype_manual <- factor(as.character(pbmc10k$celltype_manual), levels = celltype_levels)

# ============================= #
# Merge objects                 #
# ============================= #

pbmc_merged <- merge(
  x = pbmc6k,
  y = list(pbmc8k, pbmc10k),
  add.cell.ids = c("pbmc6k", "pbmc8k", "pbmc10k"),
  project = "pbmc_6k_8k_10k"
)

pbmc_merged$celltype_manual <- factor(
  as.character(pbmc_merged$celltype_manual),
  levels = celltype_levels
)

# ============================= #
# Check merged object           #
# ============================= #

pbmc_merged


# build levels from the actual union, don't assume spelling
all_labels <- unique(c(
  as.character(pbmc6k$celltype_manual),
  as.character(pbmc8k$celltype_manual),
  as.character(pbmc10k$celltype_manual)
))
print(all_labels)            # eyeball for stray spellings, then map explicitly

# ... after fixing labels and merging:
stopifnot(sum(is.na(pbmc_merged$celltype_manual)) == 0)   # assert, don't hope
pbmc_merged <- JoinLayers(pbmc_merged)                    # before saving
Layers(pbmc_merged[["RNA"]])                              # should be a single "counts"

table(pbmc_merged$dataset)
table(pbmc_merged$celltype_manual)
table(pbmc_merged$dataset, pbmc_merged$celltype_manual)

pbmc_merged$celltype = pbmc_merged$celltype_manual
pbmc_merged$celltype_manual = NULL

pbmc_merged <- subset(pbmc_merged, subset = celltype != "dendritics")
pbmc_merged$celltype <- droplevels(pbmc_merged$celltype)
# ============================= #
# Save merged object            #
# ============================= #

saveRDS(
  pbmc_merged,
  file = file.path(output_cov, "pbmc6k_8k_10k_merged_annotated_seurat_object.rds")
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
  file = file.path(output_cov, "pbmc6k_8k_10k_merged_celltypes.txt"),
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
  file = file.path(output_cov, "pbmc6k_8k_10k_merged_celltype_counts.txt"),
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)