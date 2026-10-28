rm(list = ls())

# Default: preserve existing results. Set OVERWRITE=TRUE to replace them.
OVERWRITE <- identical(toupper(trimws(Sys.getenv("OVERWRITE", "FALSE"))), "TRUE")

if(.Platform$OS.type == "unix"){
  os_prefix <- "/home/ag_bioinf/"
}else{
  os_prefix <- "G:/tiergenomik/AG_bioinf/"
}

library(BayesPrism)
library(SingleCellExperiment)
library(Seurat)
# Use the helper shipped with this runner when launched via Rscript.
script_arg <- grep("^--file=", commandArgs(), value = TRUE)
if (length(script_arg)) {
  script_dir <- dirname(sub("^--file=", "", script_arg[1L]))
  source(file.path(script_dir, "helper_functions.R"))
} else {
  source(paste0(os_prefix, "research/Ruff_Sergej/10_compare_deconvolution_methods/analysis/code/methods_python/helper_functions.R"))
}









# ================================ #
# Bayes test with cov data         #
# ================================ #

output_dir_base <- paste0(os_prefix,'research/Ruff_Sergej/10_compare_deconvolution_methods/analysis/data_derived')
cov_bulk_path <- file.path(output_dir_base,'covid_immune_atlas/pseudo_bulk_all')
cov_train <- paste0(os_prefix,'research/Ruff_Sergej/10_compare_deconvolution_methods/analysis/data_derived/covid_immune_atlas/split/train_cov_imm.RDS')
output_bayes_cov <- paste0(os_prefix,'research/Ruff_Sergej/10_compare_deconvolution_methods/analysis/output_results_exports/covid/bayes_output_',date)
sel_gene_col_cov <- paste0(os_prefix,'research/Ruff_Sergej/10_compare_deconvolution_methods/analysis/data_derived/covid_immune_atlas/genes_for_quasar/covimm_genes_5000_for_quasar.RDS')


run_bayesprism_bulk(
  overwrite = OVERWRITE,
  single_cell_path = cov_train,
  bulk_dir = cov_bulk_path,
  output_dir = output_bayes_cov,
  base_name = 'covid',celltype = "cell_type" #,select_gene_file = sel_gene_col_cov
)
