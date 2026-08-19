rm(list = ls())

library(Seurat)
library(Matrix)
library(AnnotationDbi)
library(org.Hs.eg.db)

out_file <- "/home/sergej/Schreibtisch/program/10_compare_deconvolution_methods/analysis/data_derived/real_bulk_pbmc_8k/pbmc_10k_annotated.rds"
sc_d = schard::h5ad2seurat("/home/sergej/Schreibtisch/program/10_compare_deconvolution_methods/analysis/data_derived/real_bulk_pbmc_8k/pbmc_10k.h5ad")
dir.create(dirname(out_file), recursive = TRUE, showWarnings = FALSE)

celltype_map <- c(
  "Mono"  = "Monocytes",
  "CD4 T" = "CD4Tcells",
  "CD8 T" = "CD8Tcells",
  "NK"    = "NK",
  "B"     = "Bcells",
  "DC"    = "dendtrits"
)

# Keep only cell types present in the map
sc_d <- subset(
  sc_d,
  subset = celltype %in% names(celltype_map)
)

# Rename cell types
sc_d$celltype <- unname(celltype_map[as.character(sc_d$celltype)])

sc_d$celltype <- factor(
  sc_d$celltype,
  levels = unname(celltype_map)
)

Idents(sc_d) <- "celltype"

# Remove Unknown / unknown metadata column if present
unknown_cols <- grep(
  "^unknown$",
  colnames(sc_d@meta.data),
  ignore.case = TRUE,
  value = TRUE
)

if (length(unknown_cols) > 0) {
  sc_d@meta.data[unknown_cols] <- NULL
}

# Helper for Seurat v4/v5 counts access
get_counts <- function(obj, assay = "RNA") {
  tryCatch(
    GetAssayData(obj, assay = assay, layer = "counts"),
    error = function(e) GetAssayData(obj, assay = assay, slot = "counts")
  )
}

DefaultAssay(sc_d) <- "RNA"

counts_raw <- get_counts(sc_d, assay = "RNA")

start_cells <- ncol(counts_raw)
start_genes <- nrow(counts_raw)

# QC: cells expressing <500 genes removed
genes_per_cell <- Matrix::colSums(counts_raw > 0)

keep_cells_500 <- genes_per_cell >= 500
removed_cells_lt500 <- sum(!keep_cells_500)

sc_d <- sc_d[, keep_cells_500, drop = FALSE]

counts_qc1 <- get_counts(sc_d, assay = "RNA")

# QC: genes expressed in <3 cells removed
cells_per_gene <- Matrix::rowSums(counts_qc1 > 0)

keep_genes_3cells <- cells_per_gene >= 3
removed_genes_lt3cells <- sum(!keep_genes_3cells)

counts_qc2 <- counts_qc1[keep_genes_3cells, , drop = FALSE]

# Map Ensembl IDs with versions to gene symbols
ens_ids <- rownames(counts_qc2)
ens_ids_clean <- sub("\\..*$", "", ens_ids)

gene_map <- AnnotationDbi::select(
  org.Hs.eg.db,
  keys = unique(ens_ids_clean),
  keytype = "ENSEMBL",
  columns = "SYMBOL"
)

gene_map <- gene_map[!is.na(gene_map$SYMBOL), ]
gene_map <- gene_map[!duplicated(gene_map$ENSEMBL), ]

gene_symbols <- gene_map$SYMBOL[match(ens_ids_clean, gene_map$ENSEMBL)]

# Keep only genes that could be mapped to gene symbols
keep_mapped <- !is.na(gene_symbols) & gene_symbols != ""

counts_qc2 <- counts_qc2[keep_mapped, , drop = FALSE]
gene_symbols <- gene_symbols[keep_mapped]

removed_unmapped_genes <- sum(!keep_mapped)

# Collapse duplicated gene symbols while keeping sparse matrix
collapse_sparse_rows <- function(mat, group) {
  group_factor <- factor(group, levels = unique(group))

  aggregation_matrix <- Matrix::sparseMatrix(
    i = seq_along(group_factor),
    j = as.integer(group_factor),
    x = 1,
    dims = c(length(group_factor), nlevels(group_factor))
  )

  collapsed <- Matrix::t(aggregation_matrix) %*% mat

  rownames(collapsed) <- levels(group_factor)
  colnames(collapsed) <- colnames(mat)

  collapsed
}

counts_gene_symbols <- collapse_sparse_rows(
  mat = counts_qc2,
  group = gene_symbols
)

# Keep matching metadata
meta <- sc_d@meta.data[colnames(counts_gene_symbols), , drop = FALSE]

# Rebuild Seurat object with gene symbols as rownames
sc_d_annotated <- CreateSeuratObject(
  counts = counts_gene_symbols,
  meta.data = meta,
  project = "pbmc_10k_annotated"
)

Idents(sc_d_annotated) <- "celltype"

# Save as RDS
saveRDS(sc_d_annotated, file = out_file)

# QC summary
cat("Start cells:", start_cells, "\n")
cat("Start genes:", start_genes, "\n")
cat("Removed cells with <500 expressed genes:", removed_cells_lt500, "\n")
cat("Removed genes expressed in <3 cells:", removed_genes_lt3cells, "\n")
cat("Removed unmapped Ensembl genes:", removed_unmapped_genes, "\n")
cat("Final cells:", ncol(sc_d_annotated), "\n")
cat("Final genes:", nrow(sc_d_annotated), "\n")
cat("Saved to:", out_file, "\n")

table(sc_d_annotated$celltype)
head(rownames(sc_d_annotated))
file.exists(out_file)