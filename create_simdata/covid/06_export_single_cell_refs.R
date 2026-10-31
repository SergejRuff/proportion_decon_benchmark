#!/usr/bin/env Rscript
# Export the three single-cell references with the same Quasar exporter as
# 05_export_5had.R: RNA counts in X, cell metadata in obs, genes in var.

suppressPackageStartupMessages(library(Seurat))

source("/home/sergej/Schreibtisch/program/quasar/R/h5ad_importer_exporter.R")

input_dir <- "/home/sergej/Schreibtisch/cov_data"
output_dir <- "/home/sergej/Schreibtisch/program/proportion_decon_benchmark/create_simdata/covid"
input_files <- file.path(input_dir, c(
  "real_ref.RDS",
  "train_cov_imm.RDS",
  "train_healthy_ref.RDS"
))

# Keep existing exports by default; OVERWRITE=TRUE Rscript ... replaces them.
OVERWRITE <- tolower(Sys.getenv("OVERWRITE", "FALSE")) %in% c("true", "1", "yes")

missing_files <- input_files[!file.exists(input_files)]
if (length(missing_files))
  stop("Missing reference files:\n", paste(missing_files, collapse = "\n"))
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

for (input_file in input_files) {
  output_file <- file.path(output_dir, paste0(
    tools::file_path_sans_ext(basename(input_file)), ".h5ad"))
  if (file.exists(output_file) && !OVERWRITE) {
    message("Skipping existing export: ", output_file)
    next
  }

  message("Reading: ", input_file)
  ref <- readRDS(input_file)
  if (!inherits(ref, "Seurat") || !"RNA" %in% Assays(ref))
    stop("Expected a Seurat object with an RNA assay: ", input_file)
  if (!"counts" %in% Layers(ref[["RNA"]]))
    stop("RNA assay has no counts layer: ", input_file)

  # real_ref.RDS calls its labels 'celltype'. Retain that original column and
  # provide the same 'cell_type' field used by the COVID and healthy references.
  if (!"cell_type" %in% colnames(ref[[]])) {
    if (!"celltype" %in% colnames(ref[[]]))
      stop("Reference has no cell_type or celltype metadata: ", input_file)
    ref$cell_type <- ref$celltype
  }
  labels <- as.character(ref$cell_type)
  if (anyNA(labels) || any(!nzchar(trimws(labels))))
    stop("Reference contains missing cell-type labels: ", input_file)

  # AnnData needs column-order metadata for var. Give the exporter a gene
  # column when the Seurat feature metadata has no columns.
  if (!ncol(ref[["RNA"]][[]])) {
    rna <- ref[["RNA"]]
    rna[["gene"]] <- rownames(rna)
    ref[["RNA"]] <- rna
    rm(rna)
  }

  quasar_h5adexporter(
    object = ref,
    filename = output_file,
    assay = "RNA",
    layer = "counts",
    export_reductions = TRUE,
    overwrite = OVERWRITE,
    verbose = TRUE
  )

  message("Exported: ", output_file)
  rm(ref, labels)
  invisible(gc())
}

message("Finished exporting single-cell references to: ", output_dir)
