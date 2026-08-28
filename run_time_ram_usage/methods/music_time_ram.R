#!/usr/bin/env Rscript

# Run MuSiC on one pseudobulk matrix.
# The estimated proportions are deliberately not written to disk.

rm(list = ls())

suppressPackageStartupMessages({
  library(Seurat)
  library(SingleCellExperiment)
  library(MuSiC)
  library(Matrix)
})

# ---- fixed paths ------------------------------------------------------------
TRAIN_FILE <- paste0(
  "/mnt/ceph-hdd/cold/nhr_ni_starter_26854/bulk_deconvolution/",
  "data/data_derived/dengue/time_ram/train_dengue.RDS"
)

# ---- arguments --------------------------------------------------------------
args <- commandArgs(trailingOnly = TRUE)

if (length(args) < 1L || length(args) > 3L) {
  stop(
    paste(
      "usage: Rscript music_time_ram.R <bulk_file>",
      "[celltype_column] [patient_column]"
    ),
    call. = FALSE
  )
}

bulk_file       <- normalizePath(args[[1]], mustWork = TRUE)
celltype_column <- if (length(args) >= 2L) args[[2]] else "cell_type"
patient_column  <- if (length(args) >= 3L) args[[3]] else "patient"

cat("bulk file:      ", bulk_file, "\n", sep = "")
cat("single-cell ref:", TRAIN_FILE, "\n")
cat("cell-type field:", celltype_column, "\n")
cat("patient field:  ", patient_column, "\n", sep = "")

# ---- import -----------------------------------------------------------------
bulk_matrix <- readRDS(bulk_file)
single_cell <- readRDS(TRAIN_FILE)

if (is.data.frame(bulk_matrix)) {
  bulk_matrix <- as.matrix(bulk_matrix)
}
if (!is.matrix(bulk_matrix) && !inherits(bulk_matrix, "Matrix")) {
  stop("bulk_file must contain a genes x samples matrix", call. = FALSE)
}
if (is.null(rownames(bulk_matrix))) {
  stop("bulk matrix has no gene names", call. = FALSE)
}
if (is.null(colnames(bulk_matrix))) {
  colnames(bulk_matrix) <- sprintf("bulk_%d", seq_len(ncol(bulk_matrix)))
}
if (anyDuplicated(rownames(bulk_matrix))) {
  stop("bulk matrix contains duplicated gene names", call. = FALSE)
}
if (!inherits(single_cell, "Seurat")) {
  stop("TRAIN_FILE does not contain a Seurat object", call. = FALSE)
}
if (!"RNA" %in% Assays(single_cell)) {
  stop("single-cell reference has no RNA assay", call. = FALSE)
}

missing_metadata <- setdiff(
  c(celltype_column, patient_column),
  colnames(single_cell[[]])
)
if (length(missing_metadata) > 0L) {
  stop(
    sprintf(
      "missing single-cell metadata column(s): %s; available columns: %s",
      paste(missing_metadata, collapse = ", "),
      paste(colnames(single_cell[[]]), collapse = ", ")
    ),
    call. = FALSE
  )
}

# Keep only shared genes. This also reduces conversion time and RAM usage.
common_genes <- rownames(bulk_matrix)[
  rownames(bulk_matrix) %in% rownames(single_cell[["RNA"]])
]
if (length(common_genes) == 0L) {
  stop("bulk matrix and single-cell reference share no genes", call. = FALSE)
}

bulk_matrix <- bulk_matrix[common_genes, , drop = FALSE]
DefaultAssay(single_cell) <- "RNA"
single_cell <- subset(single_cell, features = common_genes)

# MuSiC uses these two metadata fields as categorical labels.
single_cell[[celltype_column]] <- factor(
  single_cell[[celltype_column]][, 1]
)
single_cell[[patient_column]] <- factor(
  single_cell[[patient_column]][, 1]
)

cat(sprintf(
  "running MuSiC on %d genes x %d pseudobulk samples\n",
  nrow(bulk_matrix), ncol(bulk_matrix)
))

# ---- deconvolution ----------------------------------------------------------
single_cell_sce <- as.SingleCellExperiment(single_cell, assay = "RNA")
rm(single_cell)
invisible(gc())

estimated_proportions <- MuSiC::music_prop(
  bulk.mtx = bulk_matrix,
  sc.sce = single_cell_sce,
  clusters = celltype_column,
  samples = patient_column,
  verbose = FALSE
)$Est.prop.weighted

if (nrow(estimated_proportions) != ncol(bulk_matrix)) {
  stop("MuSiC returned an unexpected number of samples", call. = FALSE)
}

cat(sprintf(
  "completed: %d samples x %d estimated cell types (not exported)\n",
  nrow(estimated_proportions), ncol(estimated_proportions)
))
