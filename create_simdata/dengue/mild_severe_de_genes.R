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
output_dengue <- file.path(output_dir_base,'severe dengue/genes_for_quasar')
ensure_dir(output_dengue)



train_dengue <- readRDS(paste0(os_prefix,'research/Ruff_Sergej/10_compare_deconvolution_methods/analysis/data_derived/severe dengue/split/train_severe dengue.RDS'))



# get DE and variable genes
execution_time <- system.time({
  selected_genes <- quasar_gene_selector(train_dengue,
                                         "cell_type",
                                         total.genes = 5000,
                                         genes.per.cluster = 400,
                                         variable.genes = TRUE)

})



saveRDS(object = selected_genes,file = file.path(output_dengue,'dengue_5000_genes_for_quasar.RDS'))

print("Execution time for gene selector:")
print(execution_time)


# get DE and variable genes
execution_time <- system.time({
  selected_genes <- quasar_gene_selector(train_dengue,
                                         "cell_type",
                                         total.genes = 1000,
                                         genes.per.cluster = 75,
                                         variable.genes = TRUE)

})



saveRDS(object = selected_genes,file = file.path(output_dengue,'dengue_1000_genes_for_quasar.RDS'))

print("Execution time for gene selector:")
print(execution_time)




##################################################
##################################################


output_dengue <- file.path(output_dir_base,'mild dengue/genes_for_quasar')
ensure_dir(output_dengue)



train_dengue <- readRDS(paste0(os_prefix,'research/Ruff_Sergej/10_compare_deconvolution_methods/analysis/data_derived/mild dengue/split/train_mild dengue.RDS'))



# get DE and variable genes
execution_time <- system.time({
  selected_genes <- quasar_gene_selector(train_dengue,
                                         "cell_type",
                                         total.genes = 5000,
                                         genes.per.cluster = 400,
                                         variable.genes = TRUE)

})



saveRDS(object = selected_genes,file = file.path(output_dengue,'dengue_5000_genes_for_quasar.RDS'))

print("Execution time for gene selector:")
print(execution_time)


# get DE and variable genes
execution_time <- system.time({
  selected_genes <- quasar_gene_selector(train_dengue,
                                         "cell_type",
                                         total.genes = 1000,
                                         genes.per.cluster = 75,
                                         variable.genes = TRUE)

})



saveRDS(object = selected_genes,file = file.path(output_dengue,'dengue_1000_genes_for_quasar.RDS'))

print("Execution time for gene selector:")
print(execution_time)
