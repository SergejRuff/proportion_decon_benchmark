rm(list=ls())

if(.Platform$OS.type == "unix"){
  os_prefix <- "/home/ag_bioinf/"
}else{
  os_prefix <- "G:/tiergenomik/AG_bioinf/"
}

library(MuSiC)
library(SingleCellExperiment)
library(Seurat)
source(paste0(os_prefix,'research/Ruff_Sergej/10_compare_deconvolution_methods/analysis/code/methods/helper_functions.R'))


# ================================ #
# MuSiC test with Dengue data      #
# ================================ #

output_dir_base <- paste0(os_prefix,'research/Ruff_Sergej/10_compare_deconvolution_methods/analysis/data_derived')
dengue_bulk_path <- file.path(output_dir_base,'dengue/pseudo_bulk_all')
dengue_train <- paste0(os_prefix,'research/Ruff_Sergej/10_compare_deconvolution_methods/analysis/data_derived/dengue/split/train_dengue.RDS')
date = format(Sys.time(), "%d%b%Y")
output_music_dengue <- paste0(os_prefix,'research/Ruff_Sergej/10_compare_deconvolution_methods/analysis/output_results_exports/dengue/music_output_',date)

# run_music_bulk(
#   single_cell_path = dengue_train,
#   bulk_dir = dengue_bulk_path,
#   output_dir = output_music_dengue,
#   celltype_column = "cell_type",
#   patient_column = "sample_id",base_name = 'dengue'
# )

# ================================ #
# MuSiC test with cov data      #
# ================================ #

output_dir_base <- paste0(os_prefix,'research/Ruff_Sergej/10_compare_deconvolution_methods/analysis/data_derived')
cov_bulk_path <- file.path(output_dir_base,'covid_immune_atlas/pseudo_bulk_all')
cov_train <- paste0(os_prefix,'research/Ruff_Sergej/10_compare_deconvolution_methods/analysis/data_derived/covid_immune_atlas/split/train_cov_imm.RDS')
output_music_cov <- paste0(os_prefix,'research/Ruff_Sergej/10_compare_deconvolution_methods/analysis/output_results_exports/covid/music_output',date)

run_music_bulk(
  single_cell_path = cov_train,
  bulk_dir = cov_bulk_path,
  output_dir = output_music_cov,
  celltype_column = "cell_type",
  patient_column = "donor_id",base_name = 'covid'
)
