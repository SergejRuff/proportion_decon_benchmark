rm(list=ls())

if(.Platform$OS.type == "unix"){
  os_prefix <- "/home/ag_bioinf/"
}else{
  os_prefix <- "G:/tiergenomik/AG_bioinf/"
}

library(openxlsx)
source(paste0(os_prefix,'research/Ruff_Sergej/10_compare_deconvolution_methods/analysis/code/calculate_metrics/help_met.R'))
source(paste0(os_prefix,'research/Ruff_Sergej/10_compare_deconvolution_methods/analysis/code/methods/helper_functions.R'))
library(Seurat)
library(SingleCellExperiment)
library(tidyverse)

prepare_cibersortx_bulk <- function(
    bulk_dir,
    ref_file,
    output_dir,
    convert_to_tpm = FALSE,
    gene_length_kb = NULL
) {

  if (!dir.exists(output_dir)) {
    dir.create(output_dir, recursive = TRUE)
    message("Created output folder: ", output_dir)
  }


  ref_df <- read.table(ref_file, header = TRUE, sep = "\t",
                       stringsAsFactors = FALSE, check.names = FALSE)
  ref_genes <- ref_df[[1]]


  bulk_files <- list.files(bulk_dir, pattern = "\\.rds$", full.names = TRUE)
  if (length(bulk_files) == 0) {
    stop("No .rds files found in ", bulk_dir)
  }

  for (f in bulk_files) {
    message("\n📄 Processing: ", basename(f))


    bulk_mat <- readRDS(f)$bulk_expression_profiles
    if (is.null(rownames(bulk_mat))) {
      stop("Bulk file has no gene rownames: ", f)
    }


    common_genes <- intersect(rownames(bulk_mat), ref_genes)
    if (length(common_genes) == 0) {
      warning("No common genes for file: ", f, " — skipping")
      next
    }
    bulk_common <- bulk_mat[common_genes, , drop = FALSE]


    if (convert_to_tpm) {
      if (is.null(gene_length_kb)) {
        stop("TPM conversion requested but gene_length_kb not provided.")
      }
      if (!all(rownames(bulk_common) %in% names(gene_length_kb))) {
        stop("Gene length vector names must match gene symbols in data.")
      }
      gene_len <- gene_length_kb[rownames(bulk_common)]
      rpk <- sweep(bulk_common, 1, gene_len, "/")
      scale_factor <- colSums(rpk) / 1e6
      bulk_common <- sweep(rpk, 2, scale_factor, "/")
    }


    bulk_cibersort <- data.frame(
      GeneSymbol = rownames(bulk_common),
      bulk_common,
      check.names = FALSE
    )


    out_file <- file.path(
      output_dir,
      paste0(tools::file_path_sans_ext(basename(f)), ".txt")
    )


    write.table(
      bulk_cibersort,
      file = out_file,
      sep = "\t",
      quote = FALSE,
      row.names = FALSE
    )

    message("✅ Saved: ", out_file,
            " [Genes: ", length(common_genes),
            ", Samples: ", ncol(bulk_common), "]")
  }
}


output_dir_base <- paste0(os_prefix,'research/Ruff_Sergej/10_compare_deconvolution_methods/analysis/data_derived')
dengue_bulk_path <- file.path(output_dir_base,'dengue/pseudo_bulk')
ref_den <- paste0(os_prefix,'research/Ruff_Sergej/10_compare_deconvolution_methods/analysis/data_derived/dengue/split/cibersortx_sc/reference_singlecell_cibersort.txt')
den_out_bulk_path <- file.path(dengue_bulk_path,'cibersortx_input')
prepare_cibersortx_bulk(dengue_bulk_path,ref_den,den_out_bulk_path)


output_dir_base <- paste0(os_prefix,'research/Ruff_Sergej/10_compare_deconvolution_methods/analysis/data_derived')
cov_bulk_path <- file.path(output_dir_base,'covid_immune_atlas/pseudo_bulk')
ref_cov <- paste0(os_prefix,'research/Ruff_Sergej/10_compare_deconvolution_methods/analysis/data_derived/covid_immune_atlas/split/cibersortx_sc/reference_singlecell_cibersort.txt')
cov_out_bulk_path <- file.path(cov_bulk_path,'cibersortx_input')
prepare_cibersortx_bulk(cov_bulk_path,ref_cov,cov_out_bulk_path)
