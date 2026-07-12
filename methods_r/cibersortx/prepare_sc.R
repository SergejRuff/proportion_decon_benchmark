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

process_sc <-function(seurat_obj,
                      select_genes,
                        output_path,
                        celltype = 'cell_type'){

  sc <- readRDS(seurat_obj)

  select_genes <- readRDS(select_genes)

  sc <-  sc[select_genes$genes,]

  ref_extracted <- validate_and_extract_sc_data(sc)
  ref_e <- as.matrix(ref_extracted$expression)
  ref_m <- as.data.frame(ref_extracted$metadata)



  refMatrix <- quasar_create_ref(ref_e,ref_m,ct_col = celltype)$ref_matrix

  refDF <- data.frame(GeneSymbol = rownames(refMatrix), refMatrix, check.names = FALSE)

  write.table(refDF, file = paste0(output_path,"/reference_singlecell_cibersort.txt"), sep = "\t", quote = FALSE, row.names = FALSE)

}

dengue_train <- paste0(os_prefix,'research/Ruff_Sergej/10_compare_deconvolution_methods/analysis/data_derived/dengue/split/train_dengue.RDS')
sel_gene_col_den <- paste0(os_prefix,'research/Ruff_Sergej/10_compare_deconvolution_methods/analysis/data_derived/dengue/genes_for_quasar/dengue_genes_for_quasar.RDS')
output_den <- paste0(os_prefix,'research/Ruff_Sergej/10_compare_deconvolution_methods/analysis/data_derived/dengue/split/cibersortx_sc')
ensure_dir(output_den)
process_sc(dengue_train,sel_gene_col_den,output_den)





cov_train <- paste0(os_prefix,'research/Ruff_Sergej/10_compare_deconvolution_methods/analysis/data_derived/covid_immune_atlas/split/train_cov_imm.RDS')
sel_gene_col_cov <- paste0(os_prefix,'research/Ruff_Sergej/10_compare_deconvolution_methods/analysis/data_derived/covid_immune_atlas/genes_for_quasar/covimm_genes_for_quasar.RDS')
output_cov <- paste0(os_prefix,'research/Ruff_Sergej/10_compare_deconvolution_methods/analysis/data_derived/covid_immune_atlas/split/cibersortx_sc')
ensure_dir(output_cov)
process_sc(cov_train,sel_gene_col_cov,output_cov)
