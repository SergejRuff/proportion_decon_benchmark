rm(list=ls())

if (.Platform$OS.type == "unix") {
  os_prefix <- "/home/ag_bioinf/"
} else {
  os_prefix <- "G:/tiergenomik/AG_bioinf/"
}

# Source helper functions
quasar <- list.files(paste0(os_prefix,"research/Ruff_Sergej/13_QUASAR/analysis/code/quasar/quasar_workflow/R"), full.names = TRUE)
lapply(quasar, source)
library(SingleCellExperiment)
library(Seurat)
source(paste0(os_prefix,'research/Ruff_Sergej/10_compare_deconvolution_methods/analysis/code/methods/helper_functions.R'))

#### ================= Paths ================= ####
output_dir_base <- paste0(os_prefix,'research/Ruff_Sergej/10_compare_deconvolution_methods/analysis/data_derived')

# Dengue paths severe
dengue_bulk_path_s <- file.path(output_dir_base,'dengue/pseudo_bulk_all')
dengue_train_s <- paste0(os_prefix,'research/Ruff_Sergej/10_compare_deconvolution_methods/analysis/data_derived/dengue/split/train_dengue.RDS')
date = format(Sys.time(), "%d%b%Y")
output_quasar_dengue_s <- paste0(os_prefix,'research/Ruff_Sergej/10_compare_deconvolution_methods/analysis/output_results_exports/dengue/quasar_output_',date)
# sel_gene_col_den_s <- paste0(os_prefix,'research/Ruff_Sergej/10_compare_deconvolution_methods/analysis/data_derived/dengue/genes_for_quasar/dengue_5000_genes_for_quasar.RDS')



# COVID paths
cov_bulk_path <- file.path(output_dir_base,'covid_immune_atlas/pseudo_bulk_all')
cov_train <- paste0(os_prefix,'research/Ruff_Sergej/10_compare_deconvolution_methods/analysis/data_derived/covid_immune_atlas/split/train_cov_imm.RDS')
output_quasar_cov <- paste0(os_prefix,'research/Ruff_Sergej/10_compare_deconvolution_methods/analysis/output_results_exports/covid/quasar_output_',date)
# sel_gene_col_cov <- paste0(os_prefix,'research/Ruff_Sergej/10_compare_deconvolution_methods/analysis/data_derived/covid_immune_atlas/genes_for_quasar/covimm_genes_5000_for_quasar.RDS')


## ---- 2. BOOTSTRAP FALSE (bootstrap_F) ----
message('\n Running BOOTSTRAP FALSE quasar\n')
#run_quasar_bulk_bootstrap_F
# run_quasar_bulk_no_bootstrap(ref_path = dengue_train_s,
#                             bulk_dir = dengue_bulk_path_s,
#                             output_dir = output_quasar_dengue_s,
#                             base_name = 'dengue',
#                             ct_name = "cell_type",
#                             patient_id_column = "sample_id",
#                             n_bulk_samples = 3000,
#                             cells_per_bulk = 500,
#                             seed= 1000000)



run_quasar_bulk_no_bootstrap(ref_path = cov_train,
                            bulk_dir = cov_bulk_path,
                            output_dir = output_quasar_cov,
                            base_name = "covid",
                            ct_name = "cell_type",
                            patient_id_column = "donor_id",
                            n_bulk_samples = 3000,
                            cells_per_bulk = 500,
                            seed= 30000000)


