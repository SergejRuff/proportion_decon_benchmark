rm(list = ls())

library(Seurat)
library(tidyverse)
library(Matrix)
library(irlba)
library(igraph)

set.seed(666)

# ================================================================= #
# Pure R / Seurat PBMC6k annotation. NO reticulate, NO Python.
#   - scanpy-faithful preprocessing (median normalize, dispersion HVG,
#     regress_out n_counts, scale) implemented in base R / Matrix
#   - PCA via irlba, kNN graph via Seurat, Leiden via igraph (pure R),
#     UMAP via uwot (pure R)
#   - annotation by TAPE's marker sets; clusters with no expressed
#     lineage marker -> Unknown
# ================================================================= #

# ============================= #
# Paths                         #
# ============================= #

output_cov <- "G:/tiergenomik/AG_bioinf/research/Ruff_Sergej/10_compare_deconvolution_methods/analysis/data_derived/real_bulk_pbmc_8k/ref"
pbmc6k_dir <- file.path(output_cov, "matrices_mex", "hg19")
if (!dir.exists(pbmc6k_dir)) stop("Directory not found: ", pbmc6k_dir)

unknown_expr_thresh <- 0.25   # log1p scale; tune from the printed diagnostic table
write_norm_counts   <- FALSE

# ============================= #
# Read PBMC6k MEX files         #
# ============================= #

read_mex_any <- function(data_dir) {
  matrix_candidates <- file.path(
    data_dir, c("matrix.mtx.gz", "matrix.mtx", "matrix.tsv.gz", "matrix.tsv"))
  matrix_file <- matrix_candidates[file.exists(matrix_candidates)][1]
  if (is.na(matrix_file)) stop("No matrix file found in: ", data_dir)

  genes_file    <- file.path(data_dir, "genes.tsv")
  barcodes_file <- file.path(data_dir, "barcodes.tsv")
  if (!file.exists(genes_file))    stop("genes.tsv not found: ", genes_file)
  if (!file.exists(barcodes_file)) stop("barcodes.tsv not found: ", barcodes_file)

  mat <- tryCatch(
    Matrix::readMM(matrix_file),
    error = function(e) {
      message("Matrix::readMM failed. Trying read.delim fallback.")
      dense_mat <- read.delim(matrix_file, header = TRUE, row.names = 1, check.names = FALSE)
      Matrix::Matrix(as.matrix(dense_mat), sparse = TRUE)
    })

  genes    <- read.delim(genes_file,    header = FALSE, stringsAsFactors = FALSE)
  barcodes <- read.delim(barcodes_file, header = FALSE, stringsAsFactors = FALSE)

  gene_names <- if (ncol(genes) >= 2) genes[[2]] else genes[[1]]   # symbol column
  gene_names <- make.unique(gene_names)

  rownames(mat) <- gene_names
  colnames(mat) <- barcodes[[1]]
  as(mat, "dgCMatrix")
}

counts_raw <- read_mex_any(pbmc6k_dir)   # genes x cells

# ============================= #
# scanpy helper functions       #
# ============================= #

# sc.pp.normalize_per_cell: scale each cell to MEDIAN library size (linear).
normalize_per_cell <- function(mat) {
  mat    <- as(mat, "dgCMatrix")
  lib    <- as.numeric(Matrix::colSums(mat))
  target <- stats::median(lib[lib > 0])
  sf     <- ifelse(lib > 0, target / lib, 0)
  out    <- as(mat %*% Matrix::Diagonal(x = sf), "dgCMatrix")
  dimnames(out) <- dimnames(mat)
  list(mat = out, n_counts = lib)
}

# sc.pp.filter_genes_dispersion(flavor='seurat') on LINEAR data -> logical gene_subset.
filter_genes_dispersion_seurat <- function(X, min_mean = 0.0125, max_mean = 3,
                                           min_disp = 0.5, max_disp = Inf, n_bins = 20L) {
  n         <- ncol(X)
  gene_mean <- as.numeric(Matrix::rowMeans(X))
  mean_sq   <- as.numeric(Matrix::rowMeans(X * X))
  gene_var  <- (mean_sq - gene_mean^2) * (n / (n - 1))          # ddof = 1

  gene_mean[gene_mean == 0] <- 1e-12
  dispersion <- gene_var / gene_mean
  dispersion[dispersion <= 0] <- NA_real_
  dispersion <- log(dispersion)
  gene_mean  <- log1p(gene_mean)

  mean_bin <- cut(gene_mean, breaks = n_bins)
  bin_idx  <- as.integer(mean_bin)
  disp_mean_bin <- as.numeric(tapply(dispersion, mean_bin, mean, na.rm = TRUE))
  disp_std_bin  <- as.numeric(tapply(dispersion, mean_bin, sd,   na.rm = TRUE))

  one_gene <- is.na(disp_std_bin)
  disp_std_bin[one_gene]  <- disp_mean_bin[one_gene]
  disp_mean_bin[one_gene] <- 0

  dispersion_norm <- (dispersion - disp_mean_bin[bin_idx]) / disp_std_bin[bin_idx]
  dispersion_norm[is.na(dispersion_norm)] <- 0

  gene_subset <- (gene_mean > min_mean) & (gene_mean < max_mean) &
                 (dispersion_norm > min_disp) & (dispersion_norm < max_disp)
  gene_subset[is.na(gene_subset)] <- FALSE
  as.logical(gene_subset)
}

# sc.pp.regress_out(['n_counts']): per-gene OLS on [1, n_counts], keep residuals.
regress_out_ncounts <- function(log_genes_x_cells, n_counts) {
  Y    <- t(as.matrix(log_genes_x_cells))
  Xd   <- cbind(1, n_counts)
  beta <- solve(crossprod(Xd), crossprod(Xd, Y))
  t(Y - Xd %*% beta)
}

# sc.pp.scale: z-score per gene (ddof=1, std==0 -> 1). Returns cells x genes.
scale_genes <- function(genes_x_cells) {
  Y <- t(as.matrix(genes_x_cells))
  m <- colMeans(Y); s <- apply(Y, 2, sd); s[s == 0] <- 1
  sweep(sweep(Y, 2, m, "-"), 2, s, "/")
}

# ============================= #
# QC filtering (TAPE params)    #
# ============================= #

start_cells <- ncol(counts_raw); start_genes <- nrow(counts_raw)

genes_per_cell <- Matrix::colSums(counts_raw > 0)
keep_cells     <- genes_per_cell >= 500
counts_qc1     <- counts_raw[, keep_cells, drop = FALSE]

cells_per_gene <- Matrix::rowSums(counts_qc1 > 0)
keep_genes     <- cells_per_gene >= 5
counts_qc2     <- counts_qc1[keep_genes, , drop = FALSE]

n_genes_cell  <- Matrix::colSums(counts_qc1 > 0)   # PRE  gene-filter (scanpy order)
n_counts_cell <- Matrix::colSums(counts_qc2)       # POST gene-filter
keep_outliers <- (n_genes_cell < 2000) & (n_counts_cell < 6000)
counts_filt   <- counts_qc2[, keep_outliers, drop = FALSE]

qc_summary <- tibble(
  QC = c("Start", "filter_cells(>=500)", "filter_genes(>=5)",
         "outliers(n_genes<2000 & n_counts<6000)", "Final"),
  removed = c(NA, sum(!keep_cells), sum(!keep_genes), sum(!keep_outliers), NA),
  cells_remaining = c(start_cells, ncol(counts_qc1), ncol(counts_qc2),
                      ncol(counts_filt), ncol(counts_filt)),
  genes_remaining = c(start_genes, nrow(counts_qc1), nrow(counts_qc2),
                      nrow(counts_filt), nrow(counts_filt)))
print(qc_summary)
write.csv(qc_summary, file.path(output_cov, "pbmc6k_qc_summary.csv"), row.names = FALSE)

# adata.raw = log1p(filtered raw counts) -- used for marker scoring
raw_lognorm <- counts_filt
raw_lognorm@x <- log1p(raw_lognorm@x)

# ============================= #
# scanpy preprocessing chain    #
# ============================= #

norm1 <- as(normalize_per_cell(counts_filt)$mat, "dgCMatrix")

if (write_norm_counts) {
  df <- as.data.frame(t(as.matrix(norm1))); colnames(df) <- rownames(norm1)
  write.table(df, file.path(output_cov, "data6k_norm_counts_all.txt"),
              sep = "\t", quote = FALSE)
}

gene_subset <- filter_genes_dispersion_seurat(norm1, 0.0125, 3, 0.5)
message("HVG selected: ", sum(gene_subset), " / ", length(gene_subset))

norm_hvg     <- norm1[as.logical(gene_subset), , drop = FALSE]
norm2_res    <- normalize_per_cell(norm_hvg)
n_counts_reg <- norm2_res$n_counts

log2 <- as(norm2_res$mat, "dgCMatrix"); log2@x <- log1p(log2@x)

resid  <- regress_out_ncounts(log2, n_counts_reg)
scaled <- scale_genes(resid)                                   # cells x genes

npc <- min(50L, ncol(scaled) - 1L, nrow(scaled) - 1L)
set.seed(666)
pca <- irlba::prcomp_irlba(scaled, n = npc, center = TRUE, scale. = FALSE)
emb <- pca$x
rownames(emb) <- colnames(counts_filt); colnames(emb) <- paste0("PC_", seq_len(npc))

# ============================= #
# Graph / Leiden (igraph) / UMAP (uwot)  #
# ============================= #

seu <- CreateSeuratObject(counts = counts_filt, project = "pbmc6k")
seu[["pca"]] <- CreateDimReducObject(embeddings = emb, key = "PC_", assay = "RNA")

seu <- FindNeighbors(seu, reduction = "pca", dims = 1:npc, k.param = 15)

snn <- as(seu@graphs[[paste0(DefaultAssay(seu), "_snn")]], "dgCMatrix")
g   <- igraph::graph_from_adjacency_matrix(snn, mode = "undirected",
                                           weighted = TRUE, diag = FALSE)

# igraph renamed resolution_parameter -> resolution in 2.1.0; support both
leiden_args <- list(g, objective_function = "modularity",
                    weights = igraph::E(g)$weight, n_iterations = -1)
if (utils::packageVersion("igraph") >= "2.1.0") {
  leiden_args$resolution <- 1.5
} else {
  leiden_args$resolution_parameter <- 1.5
}
set.seed(666)
part <- do.call(igraph::cluster_leiden, leiden_args)

# relabel 0..k-1 by descending size; KEEP barcode names so Seurat can match
memb     <- part$membership
ord      <- names(sort(table(memb), decreasing = TRUE))
relabel  <- setNames(seq_along(ord) - 1L, ord)
new_ids  <- unname(relabel[as.character(memb)])
clusters <- factor(new_ids, levels = sort(unique(new_ids)))
names(clusters) <- colnames(snn)          # barcodes, in vertex order

seu$seurat_clusters <- clusters
Idents(seu) <- clusters
message("Leiden clusters: ", nlevels(clusters))

set.seed(666)
seu <- RunUMAP(seu, reduction = "pca", dims = 1:npc, umap.method = "uwot",
               n.neighbors = 15, min.dist = 0.5)

clusters <- seu$seurat_clusters

# ============================= #
# Marker annotation (TAPE sets) #
#   Bcells->MS4A1; CD4Tcells->CD4,IL7R; CD8Tcells->CD8A,CD8B;
#   Monocytes->CD14,FCGR3A,LYZ; NK->NKG7,GNLY; Dendritics->FCER1A
# ============================= #

marker_sets <- list(
  Bcells     = c("MS4A1"),
  CD4Tcells  = c("CD4", "IL7R"),
  CD8Tcells  = c("CD8A", "CD8B"),
  Monocytes  = c("CD14", "FCGR3A", "LYZ"),
  NK         = c("NKG7", "GNLY"),
  Dendritics = c("FCER1A"))
all_markers     <- unique(unlist(marker_sets))
markers_present <- intersect(all_markers, rownames(raw_lognorm))
markers_missing <- setdiff(all_markers, markers_present)
if (length(markers_missing) > 0)
  message("Missing marker genes: ", paste(markers_missing, collapse = ", "))

marker_mat <- as.matrix(t(raw_lognorm[markers_present, , drop = FALSE]))  # cells x genes
cl_levels  <- levels(clusters)

# absolute per-cluster mean marker expression (log1p raw counts)
cluster_abs <- t(sapply(cl_levels, function(cl)
  colMeans(marker_mat[clusters == cl, , drop = FALSE], na.rm = TRUE)))
colnames(cluster_abs) <- markers_present

# z-score across clusters for discrimination
cluster_z <- scale(cluster_abs); cluster_z[is.na(cluster_z)] <- 0

score_set <- function(M, genes) {
  genes <- intersect(genes, colnames(M))
  if (length(genes) == 0) return(rep(NA_real_, nrow(M)))
  rowMeans(M[, genes, drop = FALSE], na.rm = TRUE)
}

score_z   <- sapply(marker_sets, function(g) score_set(cluster_z,   g))
score_abs <- sapply(marker_sets, function(g) score_set(cluster_abs, g))
rownames(score_z) <- rownames(score_abs) <- cl_levels

best       <- colnames(score_z)[max.col(replace(score_z, is.na(score_z), -Inf),
                                         ties.method = "first")]
winner_abs <- score_abs[cbind(seq_along(best), match(best, colnames(score_abs)))]

# Unknown: assigned lineage is not actually expressed in this cluster
best[!is.finite(winner_abs) | winner_abs < unknown_expr_thresh] <- "Unknown"

diag_tbl <- data.frame(
  seurat_cluster = cl_levels,
  n_cells        = as.integer(table(clusters)[cl_levels]),
  Celltype       = best,
  winner_abs_expr= round(winner_abs, 3),
  round(score_abs, 3),
  check.names = FALSE)
cat("\n--- per-cluster marker diagnostic (tune unknown_expr_thresh from winner_abs_expr) ---\n")
print(diag_tbl)

cluster_annotation <- diag_tbl[, c("seurat_cluster", "Celltype")]

celltype_manual <- cluster_annotation$Celltype[
  match(as.character(clusters), cluster_annotation$seurat_cluster)]
celltype_manual[is.na(celltype_manual)] <- "Unknown"

celltype_levels <- c("Bcells", "CD4Tcells", "CD8Tcells",
                     "Monocytes", "NK", "Dendritics", "Unknown")
seu$celltype_manual <- factor(celltype_manual, levels = celltype_levels)

print(table(seu$seurat_clusters, seu$celltype_manual))
print(table(seu$celltype_manual))

# ============================= #
# Plots                         #
# ============================= #

p_clusters <- DimPlot(seu, reduction = "umap", group.by = "seurat_clusters",
                      label = TRUE, repel = TRUE) +
  ggtitle("PBMC6k Leiden clusters (res = 1.5)") + theme_classic()
ggsave(file.path(output_cov, "pbmc6k_dimplot_clusters_numbers.png"),
       p_clusters, width = 7, height = 6, dpi = 300)

p_annotated <- DimPlot(seu, reduction = "umap", group.by = "celltype_manual",
                       label = TRUE, repel = TRUE) +
  ggtitle("PBMC6k cell-type annotation") + theme_classic()
ggsave(file.path(output_cov, "pbmc6k_dimplot_annotation.png"),
       p_annotated, width = 7, height = 6, dpi = 300)

violin_df <- as.data.frame(t(raw_lognorm[markers_present, , drop = FALSE])) %>%
  tibble::rownames_to_column("Barcode") %>%
  dplyr::mutate(celltype_manual = seu$celltype_manual) %>%
  tidyr::pivot_longer(cols = all_of(markers_present),
                      names_to = "Gene", values_to = "Expression") %>%
  dplyr::group_by(Gene, celltype_manual) %>%
  dplyr::mutate(median_expression = median(Expression, na.rm = TRUE)) %>%
  dplyr::ungroup()
violin_df$celltype_manual <- factor(violin_df$celltype_manual, levels = celltype_levels)
violin_df$Gene <- factor(violin_df$Gene, levels = rev(markers_present))

p_violin <- ggplot(violin_df,
                   aes(x = celltype_manual, y = Expression, fill = median_expression)) +
  geom_violin(scale = "width", trim = TRUE, color = "black", linewidth = 0.2) +
  facet_grid(Gene ~ ., scales = "free_y") +
  scale_fill_gradient(low = "white", high = "purple", name = "Median\nexpression") +
  theme_classic() +
  theme(strip.text.y = element_text(angle = 0, face = "bold"),
        axis.text.x  = element_text(angle = 45, hjust = 1),
        axis.title.x = element_blank()) +
  labs(title = "PBMC6k marker expression by cell type", y = "Expression")
ggsave(file.path(output_cov, "pbmc6k_violin_markers_by_celltype.png"),
       p_violin, width = 9, height = 8, dpi = 300)

# ============================= #
# Export                        #
# ============================= #

celltypes_py <- data.frame(Celltype = as.character(seu$celltype_manual),
                           row.names = colnames(seu))
write.table(celltypes_py, file.path(output_cov, "data6k_celltypes.txt"),
            sep = "\t", quote = FALSE, col.names = NA)

celltypes <- data.frame(Barcode = colnames(seu),
                        seurat_cluster = seu$seurat_clusters,
                        Celltype = seu$celltype_manual)
write.table(celltypes, file.path(output_cov, "pbmc6k_manual_celltypes.txt"),
            sep = "\t", quote = FALSE, row.names = FALSE)

write.table(cluster_annotation, file.path(output_cov, "pbmc6k_cluster_annotation_mapping.txt"),
            sep = "\t", quote = FALSE, row.names = FALSE)

celltype_counts <- as.data.frame(table(seu$celltype_manual))
colnames(celltype_counts) <- c("Celltype", "N_cells")
write.table(celltype_counts, file.path(output_cov, "pbmc6k_celltype_counts.txt"),
            sep = "\t", quote = FALSE, row.names = FALSE)

saveRDS(seu, file.path(output_cov, "pbmc6k_annotated_seurat_object.rds"))