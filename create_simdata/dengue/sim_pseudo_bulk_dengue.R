rm(list = ls())

# ==== path handling for linux server/windows pc ==== #
if(.Platform$OS.type == "unix"){
  os_prefix <- "/home/ag_bioinf/"
}else{
  os_prefix <- "G:/tiergenomik/AG_bioinf/"
}

source(paste0(os_prefix,'research/Ruff_Sergej/10_compare_deconvolution_methods/analysis/code/create_simdata/create_sim_helper_functions.R'))

# ============================= #
# Create all output directories #
# ============================= #
output_dir_base <- paste0(os_prefix,'research/Ruff_Sergej/10_compare_deconvolution_methods/analysis/data_derived')
output_dengue <- file.path(output_dir_base,'dengue/pseudo_bulk_all')
ensure_dir(output_dengue)



test_dengue <- readRDS(paste0(os_prefix,'research/Ruff_Sergej/10_compare_deconvolution_methods/analysis/data_derived/dengue/split/test_dengue.RDS'))


generate_multiple_pseudobulks(output_dir = output_dengue,
                              n_runs = 10,
                              n_bulk_samples = 1000,
                              cells_per_bulk = 100,
                              cell_type_column = "cell_type",
                              patient_id_column = 'sample_id',
                              seet = 100,
                              return_used_samples = TRUE,
                              return_patient_metadata = TRUE,
                              verbose = TRUE,
                              test_dengue )
