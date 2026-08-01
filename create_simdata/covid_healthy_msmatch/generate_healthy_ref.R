

rm(list=ls())

# ==== path handling for linux server/windows pc ==== #
if(.Platform$OS.type == "unix"){
  os_prefix <- "/home/ag_bioinf/"
}else{
  os_prefix <- "G:/tiergenomik/AG_bioinf/"
}

# ==== Import libraries ==== #
library(Seurat)
library(tidyverse)
library(SingleCellExperiment)
library(schard)

# helper functions
source(paste0(os_prefix,'research/Ruff_Sergej/10_compare_deconvolution_methods/analysis/code/create_simdata/create_sim_helper_functions.R'))

# ==== Set for reproducibility ==== #
set.seed(666)

# ============================= #
# Create all output directories #
# ============================= #
output_dir_base <- paste0(os_prefix,'research/Ruff_Sergej/10_compare_deconvolution_methods/analysis/data_derived')
output_cov <- file.path(output_dir_base,'covid_immune_atlas/split')
ensure_dir(output_cov)

# ========================================== #
# Load full COVID immune atlas dataset       #
# ========================================== #
cov <- schard::h5ad2seurat(paste0(os_prefix,'research/Ruff_Sergej/08_datacollection/covid_datasets/sc/covid_immune_atlas/covid_ds.h5ad'),use.raw=TRUE)

# Filter only COVID-19 cases, excluding remission
cov_only <- cov[, cov$disease %in% 'COVID-19']
cov_only <- subset(cov_only, subset = disease_general != "COVID-19 Remission")
