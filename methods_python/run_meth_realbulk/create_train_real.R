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
output_cov <- file.path(output_dir_base,'real_bulk_pbmc_8k/pseudo_bulk_train')
ensure_dir(output_cov)

train_cov <- readRDS(paste0(os_prefix,'research/Ruff_Sergej/10_compare_deconvolution_methods/analysis/data_derived/real_bulk_pbmc_8k/ref/processed_seurat/pbmc6k_8k_10k_combined_processed.rds'))

train_cov <- subset(train_cov, subset = celltype != "Dendritics")
train_cov$celltype <- droplevels(train_cov$celltype)

generate_multiple_pseudobulks(output_dir = output_cov,
                              n_runs = 1,
                              n_bulk_samples = NULL,
                              cells_per_bulk = 500,
                              cell_type_column = "celltype",
                              patient_id_column = 'donor_id',
                              seet = 100,
                              return_used_samples = TRUE,
                              return_patient_metadata = TRUE,
                              verbose = TRUE,
                              train_cov )

# I renamed the resulting file to train_real.rds manually and used it in export_train_test.R