rm(list = ls())

library(Seurat)
library(tidyverse)
library(SingleCellExperiment)
library(Matrix)

set.seed(666)

# ============================= #
# Output directory              #
# ============================= #

output_cov <- "/home/sergej/Schreibtisch/program/10_compare_deconvolution_methods/analysis/data_derived/real_bulk_pbmc_8k/ref/"

h5_file <- file.path(
  output_cov,
  "pbmc_10k.h5"
)

if (!file.exists(h5_file)) {
  stop("File not found: ", h5_file)
}

# ============================= #
# Load PBMC10k                  #
# ============================= #

cov <- Read10X_h5(h5_file)

if (is.list(cov)) {
  cov <- cov[["Gene Expression"]]
}

cov <- CreateSeuratObject(
  counts = cov,
  project = "pbmc10k"
)

# ============================= #
# QC accounting                 #
# ============================= #

counts_raw <- GetAssayData(cov, assay = "RNA", layer = "counts")

start_cells <- ncol(counts_raw)
start_genes <- nrow(counts_raw)

# QC: cells <200 genes removed
genes_per_cell <- Matrix::colSums(counts_raw > 0)

keep_cells_200 <- genes_per_cell >= 500
removed_cells_lt200 <- sum(!keep_cells_200)

counts_qc1 <- counts_raw[, keep_cells_200, drop = FALSE]

# QC: genes in <3 cells removed
cells_per_gene <- Matrix::rowSums(counts_qc1 > 0)

keep_genes_3cells <- cells_per_gene >= 3
removed_genes_lt3cells <- sum(!keep_genes_3cells)

counts_qc2 <- counts_qc1[keep_genes_3cells, , drop = FALSE]

cov_filtered <- CreateSeuratObject(
  counts = counts_qc2,
  project = "pbmc10k"
)

# # QC: cells >4% mito removed
# cov_qc2 <- CreateSeuratObject(
#   counts = counts_qc2,
#   project = "pbmc10k"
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

write.table(
  qc_summary,
  file = file.path(output_cov, "pbmc10k_qc_summary.txt"),
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)

write.csv(
  qc_summary,
  file = file.path(output_cov, "pbmc10k_qc_summary.csv"),
  row.names = FALSE
)

p_qc <- qc_summary %>%
  filter(!is.na(removed)) %>%
  ggplot(aes(x = QC, y = removed)) +
  geom_col() +
  theme_classic() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1)) +
  labs(
    title = "PBMC10k QC summary",
    x = NULL,
    y = "Removed"
  )

ggsave(
  file.path(output_cov, "pbmc10k_qc_summary.png"),
  p_qc,
  width = 7,
  height = 5,
  dpi = 300
)

ggsave(
  file.path(output_cov, "pbmc10k_qc_summary.tiff"),
  p_qc,
  width = 7,
  height = 5,
  dpi = 300,
  compression = "lzw"
)

# ============================= #
# Annotation preprocessing      #
# ============================= #

cov_anno <- subset(
  cov_filtered,
  subset = nFeature_RNA >= 500
)

counts <- GetAssayData(cov_anno, assay = "RNA", layer = "counts")

keep_genes <- Matrix::rowSums(counts > 0) >= 5

cov_anno <- subset(
  cov_anno,
  features = rownames(counts)[keep_genes]
)

cov_anno <- NormalizeData(cov_anno)

cov_anno <- FindVariableFeatures(
  cov_anno,
  selection.method = "vst",
  nfeatures = 1000
)

cov_anno <- ScaleData(cov_anno)
cov_anno <- RunPCA(cov_anno)

cov_anno <- FindNeighbors(
  cov_anno,
  dims = 1:20
)

# TAPE 10k used resolution = 1
cov_anno <- FindClusters(
  cov_anno,
  resolution = 1
)

cov_anno <- RunUMAP(
  cov_anno,
  dims = 1:20
)

# ============================= #
# Export cluster-number UMAP    #
# ============================= #

p_clusters <- DimPlot(
  cov_anno,
  reduction = "umap",
  group.by = "seurat_clusters",
  label = TRUE,
  repel = TRUE
) +
  ggtitle("PBMC10k Seurat clusters") +
  theme_classic()

ggsave(
  file.path(output_cov, "pbmc10k_dimplot_clusters_numbers.png"),
  p_clusters,
  width = 7,
  height = 6,
  dpi = 300
)

ggsave(
  file.path(output_cov, "pbmc10k_dimplot_clusters_numbers.tiff"),
  p_clusters,
  width = 7,
  height = 6,
  dpi = 300,
  compression = "lzw"
)

# ============================= #
# Marker-based annotation       #
# ============================= #

marker_genes <- c(
  "MS4A1",
  "CD8A",
  "CD8B",
  "CD4",
  "IL7R",
  "CLEC4C",
  "GNLY",
  "NKG7",
  "FCER1A",
  "CST3",
  "CD14",
  "LYZ",
  "FCGR3A"
)

marker_genes_present <- marker_genes[marker_genes %in% rownames(cov_anno)]

marker_genes_missing <- setdiff(marker_genes, marker_genes_present)

if (length(marker_genes_missing) > 0) {
  message("Missing marker genes: ", paste(marker_genes_missing, collapse = ", "))
}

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

cluster_marker_scaled <- cluster_marker_df

cluster_marker_scaled[, marker_genes_present] <- scale(
  cluster_marker_scaled[, marker_genes_present]
)

cluster_marker_scaled[, marker_genes_present][
  is.na(cluster_marker_scaled[, marker_genes_present])
] <- 0

score_markers <- function(df, genes) {
  genes <- intersect(genes, colnames(df))
  
  if (length(genes) == 0) {
    return(rep(NA_real_, nrow(df)))
  }
  
  rowMeans(
    df[, genes, drop = FALSE],
    na.rm = TRUE
  )
}

cluster_scores <- data.frame(
  seurat_clusters = cluster_marker_scaled$seurat_clusters,
  Bcells = score_markers(
    cluster_marker_scaled,
    c("MS4A1")
  ),
  CD4Tcells = score_markers(
    cluster_marker_scaled,
    c("CD4", "IL7R")
  ),
  CD8Tcells = score_markers(
    cluster_marker_scaled,
    c("CD8A", "CD8B")
  ),
  Monocytes = score_markers(
    cluster_marker_scaled,
    c("CD14", "LYZ", "FCGR3A")
  ),
  NK = score_markers(
    cluster_marker_scaled,
    c("GNLY", "NKG7")
  ),
  dendritics = score_markers(
    cluster_marker_scaled,
    c("FCER1A", "CLEC4C", "CST3")
  )
)

score_mat <- as.matrix(cluster_scores[, -1])
score_mat_for_max <- score_mat
score_mat_for_max[is.na(score_mat_for_max)] <- -Inf

best_celltype <- colnames(score_mat_for_max)[
  max.col(score_mat_for_max, ties.method = "first")
]

top_score <- apply(score_mat_for_max, 1, max, na.rm = TRUE)

second_score <- apply(
  score_mat_for_max,
  1,
  function(x) {
    sort(x, decreasing = TRUE)[2]
  }
)

cluster_annotation_table <- data.frame(
  seurat_cluster = as.character(cluster_scores$seurat_clusters),
  Celltype = best_celltype
)

cluster_annotation_table$Celltype[
  !is.finite(top_score) | (top_score - second_score < 0.15)
] <- "Unknown"

print(cluster_marker_df)
print(cluster_scores)
print(cluster_annotation_table)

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
  cluster_marker_df,
  file = file.path(output_cov, "pbmc10k_cluster_marker_medians.txt"),
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)

write.table(
  cluster_scores,
  file = file.path(output_cov, "pbmc10k_cluster_marker_scores.txt"),
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)

write.table(
  cluster_annotation_table,
  file = file.path(output_cov, "pbmc10k_cluster_annotation_mapping.txt"),
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)

# ============================= #
# Export annotated UMAP         #
# ============================= #

p_annotated <- DimPlot(
  cov_anno,
  reduction = "umap",
  group.by = "celltype_manual",
  label = TRUE,
  repel = TRUE
) +
  ggtitle("PBMC10k cell-type annotation") +
  theme_classic()

ggsave(
  file.path(output_cov, "pbmc10k_dimplot_annotation.png"),
  p_annotated,
  width = 7,
  height = 6,
  dpi = 300
)

ggsave(
  file.path(output_cov, "pbmc10k_dimplot_annotation.tiff"),
  p_annotated,
  width = 7,
  height = 6,
  dpi = 300,
  compression = "lzw"
)

# ============================= #
# Violin plot by cell type      #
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
    title = "PBMC10k marker expression by cell type",
    y = "Expression"
  )

ggsave(
  file.path(output_cov, "pbmc10k_violin_markers_by_celltype.png"),
  p_violin,
  width = 9,
  height = 8,
  dpi = 300
)

ggsave(
  file.path(output_cov, "pbmc10k_violin_markers_by_celltype.tiff"),
  p_violin,
  width = 9,
  height = 8,
  dpi = 300,
  compression = "lzw"
)

# ============================= #
# Export annotation tables      #
# ============================= #

celltypes <- data.frame(
  Barcode = colnames(cov_anno),
  seurat_cluster = cov_anno$seurat_clusters,
  Celltype = cov_anno$celltype_manual
)

write.table(
  celltypes,
  file = file.path(output_cov, "pbmc10k_manual_celltypes.txt"),
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)

celltype_counts <- as.data.frame(table(cov_anno$celltype_manual))
colnames(celltype_counts) <- c("Celltype", "N_cells")

write.table(
  celltype_counts,
  file = file.path(output_cov, "pbmc10k_celltype_counts.txt"),
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)

saveRDS(
  cov_anno,
  file = file.path(output_cov, "pbmc10k_annotated_seurat_object.rds")
)

# Bcells      -> MS4A1 high
# CD4Tcells   -> CD4 / IL7R high
# CD8Tcells   -> CD8A / CD8B high
# Monocytes   -> CD14 / LYZ / FCGR3A high
# NK          -> GNLY / NKG7 high
# dendritics  -> FCER1A / CLEC4C / CST3 high
# Unknown     -> no clear dominant pattern