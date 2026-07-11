rm(list=ls())

if(.Platform$OS.type == "unix"){
  os_prefix <- "/home/ag_bioinf/"
}else{
  os_prefix <- "G:/tiergenomik/AG_bioinf/"
}


# Source helper functions
quasar <- list.files(paste0(os_prefix,"research/Ruff_Sergej/13_QUASAR/analysis/code/quasar/quasar_workflow/R"), full.names = TRUE)
lapply(quasar, source)

ensure_dir <- function(path) {
  if (!dir.exists(path)) {
    dir.create(path, recursive = TRUE)
    message("Folder created: ", path)
  } else {
    message("Folder already exists: ", path)
  }
}


test_bulk_path <- paste0(os_prefix,"research/Ruff_Sergej/10_compare_deconvolution_methods/analysis/data_derived/covid_immune_atlas/pseudo_bulk_all")
all_test_files <- list.files(test_bulk_path, full.names = TRUE)
train_bulk_path <- paste0(os_prefix,"research/Ruff_Sergej/10_compare_deconvolution_methods/analysis/data_derived/covid_immune_atlas/pseudo_bulk_train/train_bulk.rds")

all_files <- c(all_test_files,train_bulk_path)
