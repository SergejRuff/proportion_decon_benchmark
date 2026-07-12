rm(list = ls())

if(.Platform$OS.type == "unix"){
  os_prefix <- "/home/ag_bioinf/"
}else{
  os_prefix <- "G:/tiergenomik/AG_bioinf/"
}

library(BayesPrism)
library(SingleCellExperiment)
library(Seurat)
source(paste0(os_prefix,'research/Ruff_Sergej/10_compare_deconvolution_methods/analysis/code/methods/helper_functions.R'))





# ================================ #
# Bayes test with Dengue data      #
# ================================ #
date = format(Sys.time(), "%d%b%Y")
output_dir_base <- paste0(os_prefix,'research/Ruff_Sergej/10_compare_deconvolution_methods/analysis/data_derived')
dengue_bulk_path <- file.path(output_dir_base,'dengue/pseudo_bulk')
dengue_train <- paste0(os_prefix,'research/Ruff_Sergej/10_compare_deconvolution_methods/analysis/data_derived/dengue/split/train_dengue.RDS')
output_bayes_dengue <- paste0(os_prefix,'research/Ruff_Sergej/10_compare_deconvolution_methods/analysis/output_results_exports/dengue/bayes_output_',date)


# run_bayesprism_bulk(
#   single_cell_path = dengue_train,
#   bulk_dir = dengue_bulk_path,
#   output_dir = output_bayes_dengue,
#   base_name = 'dengue',celltype = "cell_type"
# )






# ================================ #
# Bayes test with cov data         #
# ================================ #

output_dir_base <- paste0(os_prefix,'research/Ruff_Sergej/10_compare_deconvolution_methods/analysis/data_derived')
cov_bulk_path <- file.path(output_dir_base,'covid_immune_atlas/pseudo_bulk')
cov_train <- paste0(os_prefix,'research/Ruff_Sergej/10_compare_deconvolution_methods/analysis/data_derived/covid_immune_atlas/split/train_cov_imm.RDS')
output_bayes_cov <- paste0(os_prefix,'research/Ruff_Sergej/10_compare_deconvolution_methods/analysis/output_results_exports/covid/bayes_output_',date)

run_bayesprism_bulk(
  single_cell_path = cov_train,
  bulk_dir = cov_bulk_path,
  output_dir = output_bayes_cov,
  base_name = 'covid',celltype = "cell_type"
)
