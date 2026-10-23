rm(list = ls())

# # ==== path handling for linux server/windows pc ==== #
# if(.Platform$OS.type == "unix"){
#   os_prefix <- "/home/ag_bioinf/"
# }else{
#   os_prefix <- "G:/tiergenomik/AG_bioinf/"
# }

# source(paste0(os_prefix,'research/Ruff_Sergej/10_compare_deconvolution_methods/analysis/code/create_simdata/create_sim_helper_functions.R'))

quasar <- list.files("/home/sergej/Schreibtisch/program/quasar/R/", full.names = TRUE)
lapply(quasar, source)
source('create_simdata/create_sim_helper_functions.R')

# ============================= #
# Create all output directories #
# ============================= #

# output_dir_base <- paste0(os_prefix,'research/Ruff_Sergej/10_compare_deconvolution_methods/analysis/data_derived')
# output_cov <- file.path(output_dir_base,'covid_immune_atlas/pseudo_bulk_train')
# ensure_dir(output_cov)

# train_cov <- readRDS(paste0(os_prefix,'research/Ruff_Sergej/10_compare_deconvolution_methods/analysis/data_derived/covid_immune_atlas/split/train_cov_imm.RDS'))


# output_dir_base <- "/home/sergej/Schreibtisch/program/10_compare_deconvolution_methods/analysis/data_derived"
# output_cov <- file.path(output_dir_base,'covid_immune_atlas/split/filtered/pseudo_bulk_train')
# ensure_dir(output_cov)

# train_cov <- readRDS('/home/sergej/Schreibtisch/program/10_compare_deconvolution_methods/analysis/data_derived/covid_immune_atlas/split/train_cov_imm.RDS')

output_dir_base <- '/home/sergej/Schreibtisch/program/10_compare_deconvolution_methods/analysis/data_derived'
output_cov <- paste0(output_dir_base,'/covid_immune_atlas/pseudo_bulk_train')
ensure_dir(output_cov)

train_cov <- readRDS('/home/sergej/Schreibtisch/program/10_compare_deconvolution_methods/analysis/data_derived/covid_immune_atlas/split/train_cov_imm.RDS')


generate_multiple_pseudobulks(output_dir = output_cov,
                              n_runs = 1,
                              n_bulk_samples = NULL,
                              cells_per_bulk = 500,
                              cell_type_column = "cell_type",
                              patient_id_column = 'donor_id',
                              seet = 100,
                              return_used_samples = TRUE,
                              return_patient_metadata = TRUE,
                              verbose = TRUE,
                              train_cov )