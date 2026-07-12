library(Seurat)
library(tibble)
library(data.table)


if(.Platform$OS.type == "unix"){
  os_prefix <- "/home/ag_bioinf/"
}else{
  os_prefix <- "G:/tiergenomik/AG_bioinf/"
}



# 1. Prepare sc_counts.txt and sc_celltypes.txt from Seurat object
# prepare_scaden_training <- function(seurat_path, celltype_col, output_dir) {
#   if (!dir.exists(output_dir)) dir.create(output_dir, recursive = TRUE)

#   sc_obj <- readRDS(seurat_path)

#   expr_mat <- as.matrix(sc_obj[["RNA"]]$counts)
#   cell_ids <- colnames(expr_mat)
#   gene_names <- rownames(expr_mat)

#   # metadata
#   meta <- sc_obj@meta.data[cell_ids, , drop=FALSE]
#   if (!(celltype_col %in% colnames(meta))) {
#     stop(sprintf("Column '%s' not found in metadata", celltype_col))
#   }
#   cell_types <- as.character(meta[[celltype_col]])


#   counts_df <- as.data.frame(t(expr_mat), check.names = FALSE)
#   colnames(counts_df) <- gene_names



#   fwrite(counts_df,
#          file = file.path(output_dir, "sc_counts.txt"),
#          sep = "\t", quote = FALSE, row.names = FALSE, col.names = TRUE)
 
#   labels_df <- data.frame(Celltype = cell_types)
#   fwrite(labels_df,
#          file = file.path(output_dir, "sc_celltypes.txt"),
#          sep="\t", quote=FALSE, row.names=FALSE,col.names = TRUE)

#   message("✅ Prepared SCaden training input in ", output_dir)
# }

prepare_scaden_training <- function(seurat_path, celltype_col, output_dir, chunk_size = 250) {
  if (!dir.exists(output_dir)) dir.create(output_dir, recursive = TRUE)

  sc_obj <- readRDS(seurat_path)

  counts <- sc_obj[["RNA"]]$counts
  gene_names <- rownames(counts)
  cell_ids <- colnames(counts)

  # CRITICAL: reorder metadata to match count matrix columns
  meta <- sc_obj@meta.data[cell_ids, , drop = FALSE]

  if (!(celltype_col %in% colnames(meta))) {
    stop(sprintf("Column '%s' not found in metadata", celltype_col))
  }

  if (!identical(rownames(meta), cell_ids)) {
    stop("Metadata row order does not match count matrix column order")
  }

  cell_types <- as.character(meta[[celltype_col]])

  if (length(cell_types) != ncol(counts)) {
    stop("Length of cell_types does not match number of cells in counts matrix")
  }

  # write cell types in EXACT same order as counts columns
  labels_df <- data.frame(Celltype = cell_types)
  fwrite(
    labels_df,
    file = file.path(output_dir, "sc_celltypes.txt"),
    sep = "\t",
    quote = FALSE,
    row.names = FALSE,
    col.names = TRUE
  )

  # write header for counts file
  counts_file <- file.path(output_dir, "sc_counts.txt")
  con <- file(counts_file, open = "wt")
  writeLines(paste(gene_names, collapse = "\t"), con)
  close(con)

  n_cells <- ncol(counts)

  for (start_idx in seq(1, n_cells, by = chunk_size)) {
    end_idx <- min(start_idx + chunk_size - 1, n_cells)
    idx <- start_idx:end_idx

    # transpose chunk -> cells x genes
    chunk_dense <- as.matrix(t(counts[, idx, drop = FALSE]))

    fwrite(
      as.data.table(chunk_dense),
      file = counts_file,
      sep = "\t",
      quote = FALSE,
      row.names = FALSE,
      col.names = FALSE,
      append = TRUE
    )

    rm(chunk_dense)
    gc()
    message("Wrote cells ", start_idx, "-", end_idx, " / ", n_cells)
  }

  rm(sc_obj, counts, meta, labels_df)
  gc()

  message("Prepared Scaden training input in ", output_dir)
}

prepare_scaden_training(
  paste0(os_prefix,"research/Ruff_Sergej/10_compare_deconvolution_methods/analysis/data_derived/dengue/split/train_dengue.RDS"),
  celltype_col = "cell_type",
  output_dir = paste0(os_prefix,"research/Ruff_Sergej/10_compare_deconvolution_methods/analysis/data_derived/dengue/split/scaden_input")
)



prepare_scaden_training(
  paste0(os_prefix,"research/Ruff_Sergej/10_compare_deconvolution_methods/analysis/data_derived/covid_immune_atlas/split/train_cov_imm.RDS"),
  celltype_col = "cell_type",
  output_dir = paste0(os_prefix,"research/Ruff_Sergej/10_compare_deconvolution_methods/analysis/data_derived/covid_immune_atlas/split/scaden_input")
)

# prepare_scaden_training(
#   "/home/sergej/Schreibtisch/program/10_compare_deconvolution_methods/analysis/data_derived/dengue/split/train_dengue.RDS",
#   celltype_col = "cell_type",
#   output_dir = "/home/sergej/Schreibtisch/program/scaden_run_benchmark/scaden_ref_sc/dengue"
# )



# prepare_scaden_training(
#   "/home/sergej/Schreibtisch/program/10_compare_deconvolution_methods/analysis/data_derived/covid_immune_atlas/split/train_cov_imm.RDS",
#   celltype_col = "cell_type",
#   output_dir = "/home/sergej/Schreibtisch/program/scaden_run_benchmark/scaden_ref_sc/covid"
# )
