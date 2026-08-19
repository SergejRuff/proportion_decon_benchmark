rm(list=ls())


# if (!require("BiocManager", quietly = TRUE))
#     install.packages("BiocManager")

# BiocManager::install("rhdf5")


library(Seurat)
library(tidyverse)
library(SingleCellExperiment)




set.seed(666)

# ============================= #
# Create all output directories #
# ============================= #

output_cov <- "/home/sergej/Schreibtisch/program/10_compare_deconvolution_methods/analysis/data_derived/real_bulk_pbmc_8k/ref/"

h5_file <- file.path(
  output_cov,
  "pbmc8k_raw_gene_bc_matrices_h5.h5"
)


cov <- Read10X_h5(h5_file)

cov <- CreateSeuratObject(
  counts = cov,
  project = "pbmc8k"
)



counts_raw <- GetAssayData(cov, assay = "RNA", layer = "counts")


start_cells <- ncol(counts_raw)
start_genes <- nrow(counts_raw)



genes_per_cell <- Matrix::colSums(counts_raw > 0)

keep_cells_200 <- genes_per_cell >= 500
removed_cells_lt200 <- sum(!keep_cells_200)

counts_qc1 <- counts_raw[, keep_cells_200, drop = FALSE]



cells_per_gene <- Matrix::rowSums(counts_qc1 > 0)

keep_genes_3cells <- cells_per_gene >= 3
removed_genes_lt3cells <- sum(!keep_genes_3cells)

counts_qc2 <- counts_qc1[keep_genes_3cells, , drop = FALSE]



# cov_qc2 <- CreateSeuratObject(
#   counts = counts_qc2,
#   project = "pbmc8k"
# )

# cov_qc2[["percent.mt"]] <- PercentageFeatureSet(
#   cov_qc2,
#   pattern = "^MT-"
# )

# removed_cells_mito_gt4 <- sum(cov_qc2$percent.mt > 4)


# cov_filtered <- subset(
#   cov_qc2,
#   subset = percent.mt <= 4
# )

cov_filtered <- CreateSeuratObject(
  counts = counts_qc2,
  project = "pbmc8k"
)



qc_summary <- tibble(
  QC = c(
    "Start",
    "QC: cells <200 genes removed",
    "QC: genes in <3 cells removed",

    "Final"
  ),
  removed = c(
    NA,
    removed_cells_lt200,
    removed_genes_lt3cells,
    NA
  ),
  cells_remaining = c(
    start_cells,
    ncol(counts_qc1),
    ncol(counts_qc2),
    ncol(cov_filtered)
  ),
  genes_remaining = c(
    start_genes,
    nrow(counts_qc1),
    nrow(counts_qc2),
    nrow(cov_filtered)
  )
)

qc_summary




cov_anno <- subset(cov_filtered, subset = nFeature_RNA >= 500)


counts <- GetAssayData(cov_anno, assay = "RNA", layer = "counts")
keep_genes <- Matrix::rowSums(counts > 0) >= 5
cov_anno <- subset(cov_anno, features = rownames(counts)[keep_genes])


cov_anno <- NormalizeData(cov_anno)
cov_anno <- FindVariableFeatures(
  cov_anno,
  selection.method = "vst",
  nfeatures = 1000
)

cov_anno <- ScaleData(cov_anno)
cov_anno <- RunPCA(cov_anno)

cov_anno <- FindNeighbors(cov_anno, dims = 1:20)
cov_anno <- FindClusters(cov_anno, resolution = 0.5)
cov_anno <- RunUMAP(cov_anno, dims = 1:20)

DimPlot(cov_anno, label = TRUE)



write.table(
  qc_summary,
  file = file.path(output_cov, "pbmc8k_qc_summary.txt"),
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)

write.csv(
  qc_summary,
  file = file.path(output_cov, "pbmc8k_qc_summary.csv"),
  row.names = FALSE
)

p_qc <- qc_summary %>%
  filter(!is.na(removed)) %>%
  ggplot(aes(x = QC, y = removed)) +
  geom_col() +
  theme_classic() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1)) +
  labs(
    title = "PBMC8k QC summary",
    x = NULL,
    y = "Removed"
  )

ggsave(
  file.path(output_cov, "pbmc8k_qc_summary.png"),
  p_qc,
  width = 7,
  height = 5,
  dpi = 300
)

ggsave(
  file.path(output_cov, "pbmc8k_qc_summary.tiff"),
  p_qc,
  width = 7,
  height = 5,
  dpi = 300,
  compression = "lzw"
)



marker_genes <- c(
  "MS4A1",
  "CD8A",
  "CD8B",
  "CD4",
  "IL7R",
  "CD14",
  "GNLY",
  "FCER1A",
  "LYZ",
  "FCGR3A"
)

marker_genes_present <- marker_genes[marker_genes %in% rownames(cov_anno)]

cluster_marker_df <- FetchData(
  cov_anno,
  vars = c("seurat_clusters", marker_genes_present)
) %>%
  group_by(seurat_clusters) %>%
  summarise(
    across(
      all_of(marker_genes_present),
      ~ median(.x, na.rm = TRUE)
    ),
    .groups = "drop"
  )

# Scale marker expression across clusters so markers are comparable
cluster_marker_scaled <- cluster_marker_df

cluster_marker_scaled[, marker_genes_present] <- scale(
  cluster_marker_scaled[, marker_genes_present]
)

cluster_scores <- cluster_marker_scaled %>%
  mutate(
    Bcells     = MS4A1,
    CD4Tcells  = rowMeans(across(any_of(c("CD4", "IL7R"))), na.rm = TRUE),
    CD8Tcells  = rowMeans(across(any_of(c("CD8A", "CD8B"))), na.rm = TRUE),
    Monocytes  = rowMeans(across(any_of(c("CD14", "LYZ", "FCGR3A"))), na.rm = TRUE),
    NK         = GNLY,
    dendritics = FCER1A
  ) %>%
  select(
    seurat_clusters,
    Bcells,
    CD4Tcells,
    CD8Tcells,
    Monocytes,
    NK,
    dendritics
  )

score_mat <- as.matrix(cluster_scores[, -1])

best_celltype <- colnames(score_mat)[max.col(score_mat, ties.method = "first")]

cluster_annotation_table <- data.frame(
  seurat_cluster = as.character(cluster_scores$seurat_clusters),
  Celltype = best_celltype
)


top_score <- apply(score_mat, 1, max, na.rm = TRUE)
second_score <- apply(score_mat, 1, function(x) sort(x, decreasing = TRUE)[2])

cluster_annotation_table$Celltype[
  is.na(top_score) | (top_score - second_score < 0.15)
] <- "Unknown"

print(cluster_marker_df)
print(cluster_scores)
print(cluster_annotation_table)

# Add corrected annotation to Seurat object
celltype_manual <- cluster_annotation_table$Celltype[
  match(
    as.character(cov_anno$seurat_clusters),
    cluster_annotation_table$seurat_cluster
  )
]

celltype_manual[is.na(celltype_manual)] <- "Unknown"

cov_anno$celltype_manual <- celltype_manual

cov_anno$celltype_manual <- factor(
  cov_anno$celltype_manual,
  levels = c(
    "Bcells",
    "CD4Tcells",
    "CD8Tcells",
    "Monocytes",
    "NK",
    "Unknown",
    "dendritics"
  )
)

table(cov_anno$seurat_clusters, cov_anno$celltype_manual)
table(cov_anno$celltype_manual)


write.table(
  cluster_annotation_table,
  file = file.path(output_cov, "pbmc8k_cluster_annotation_mapping.txt"),
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)



p_annotated <- DimPlot(
  cov_anno,
  reduction = "umap",
  group.by = "celltype_manual",
  label = TRUE,
  repel = TRUE
) +
  ggtitle("PBMC8k cell-type annotation") +
  theme_classic()

ggsave(
  file.path(output_cov, "pbmc8k_dimplot_annotation.png"),
  p_annotated,
  width = 7,
  height = 6,
  dpi = 300
)

ggsave(
  file.path(output_cov, "pbmc8k_dimplot_annotation.tiff"),
  p_annotated,
  width = 7,
  height = 6,
  dpi = 300,
  compression = "lzw"
)

# ============================= #
# Corrected violin plot         #
# median hue + legend           #
# same filenames                #
# ============================= #

violin_df <- FetchData(
  cov_anno,
  vars = c("celltype_manual", marker_genes_present)
) %>%
  tibble::rownames_to_column("Barcode") %>%
  tidyr::pivot_longer(
    cols = all_of(marker_genes_present),
    names_to = "Gene",
    values_to = "Expression"
  ) %>%
  group_by(Gene, celltype_manual) %>%
  mutate(
    median_expression = median(Expression, na.rm = TRUE)
  ) %>%
  ungroup()

violin_df$celltype_manual <- factor(
  violin_df$celltype_manual,
  levels = c(
    "Bcells",
    "CD4Tcells",
    "CD8Tcells",
    "Monocytes",
    "NK",
    "Unknown",
    "dendritics"
  )
)

violin_df$Gene <- factor(
  violin_df$Gene,
  levels = rev(marker_genes_present)
)

p_violin <- ggplot(
  violin_df,
  aes(
    x = celltype_manual,
    y = Expression,
    fill = median_expression
  )
) +
  geom_violin(
    scale = "width",
    trim = TRUE,
    color = "black",
    linewidth = 0.2
  ) +
  facet_grid(
    Gene ~ .,
    scales = "free_y"
  ) +
  scale_fill_gradient(
    low = "white",
    high = "purple",
    name = "Median\nexpression"
  ) +
  theme_classic() +
  theme(
    strip.background = element_rect(
      fill = "grey90",
      color = "black",
      linewidth = 0.4
    ),
    strip.text.y = element_text(
      angle = 0,
      face = "bold"
    ),
    axis.text.x = element_text(
      angle = 45,
      hjust = 1
    ),
    axis.title.x = element_blank(),
    legend.position = "right"
  ) +
  labs(
    title = "PBMC8k marker expression by cell type",
    y = "Expression"
  )

ggsave(
  file.path(output_cov, "pbmc8k_violin_markers_by_celltype.png"),
  p_violin,
  width = 9,
  height = 7,
  dpi = 300
)

ggsave(
  file.path(output_cov, "pbmc8k_violin_markers_by_celltype.tiff"),
  p_violin,
  width = 9,
  height = 7,
  dpi = 300,
  compression = "lzw"
)



celltypes <- data.frame(
  Barcode = colnames(cov_anno),
  seurat_cluster = cov_anno$seurat_clusters,
  Celltype = cov_anno$celltype_manual
)

write.table(
  celltypes,
  file = file.path(output_cov, "pbmc8k_manual_celltypes.txt"),
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)

celltype_counts <- as.data.frame(table(cov_anno$celltype_manual))
colnames(celltype_counts) <- c("Celltype", "N_cells")

write.table(
  celltype_counts,
  file = file.path(output_cov, "pbmc8k_celltype_counts.txt"),
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)

saveRDS(
  cov_anno,
  file = file.path(output_cov, "pbmc8k_annotated_seurat_object.rds")
)


# Bcells:      MS4A1

# CD4Tcells:   CD4, IL7R

# CD8Tcells:   CD8A, CD8B

# Monocytes:   CD14, LYZ, FCGR3A

# NK:          GNLY

# dendritics:  FCER1A

# Unknown:     no clear marker should dominate