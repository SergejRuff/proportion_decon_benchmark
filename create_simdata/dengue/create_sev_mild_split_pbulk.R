#!/usr/bin/env Rscript


rm(list = ls())

# ==== Path handling for Linux/Windows ==== #
if (.Platform$OS.type == "unix") {
  os_prefix <- "/home/ag_bioinf/"
} else {
  os_prefix <- "G:/tiergenomik/AG_bioinf/"
}

# ==== Libraries ==== #
library(Seurat)
library(dplyr)
library(SingleCellExperiment)

# Helper functions for pseudobulk generation
source(paste0(
  os_prefix,
  "research/Ruff_Sergej/10_compare_deconvolution_methods/analysis/code/create_simdata/create_sim_helper_functions.R"
))

# ==== Seed for reproducibility ==== #
set.seed(666)

# ==== Paths ==== #
output_dir_base <- paste0(
  os_prefix,
  "research/Ruff_Sergej/10_compare_deconvolution_methods/analysis/data_derived"
)

# Input data path
input_path <- paste0(
  os_prefix,
  "research/Ruff_Sergej/08_datacollection/dengue/sc/sc_2/dengue_blood.rds"
)


ensure_dir(output_dir_base)


deng_b <- readRDS(input_path)


deng_b <- deng_b[, deng_b$disease %in% "dengue"]


deng_b <- subset(
  deng_b,
  subset = disease_subtype %in% c("severe dengue", "mild dengue")
)


min_cells <- 1000
cell_counts <- table(deng_b$cell_type)
keep_celltypes <- names(cell_counts[cell_counts >= min_cells])
deng_b <- subset(deng_b, subset = cell_type %in% keep_celltypes)


process_subtype <- function(severity) {

  message("\n=== Processing subtype: ", severity, " ===")

  # Filter by subtype
  sub_deng <- subset(deng_b, subset = disease_subtype == severity)

  meta <- sub_deng@meta.data %>%
    mutate(cell_id = rownames(.))

  patient_meta <- meta %>%
    select(sample_id, disease_subtype) %>%
    distinct()

  # Train/test patient split (50/50)
  train_patients <- patient_meta %>%
    group_by(disease_subtype) %>%
    sample_frac(0.5) %>%
    pull(sample_id)

  test_patients <- setdiff(patient_meta$sample_id, train_patients)

  train_cells <- meta %>% filter(sample_id %in% train_patients) %>% pull(cell_id)
  test_cells  <- meta %>% filter(sample_id %in% test_patients) %>% pull(cell_id)

  sub_train <- subset(sub_deng, cells = train_cells)
  sub_test  <- subset(sub_deng, cells = test_cells)

  # Output directories for subtype
  subtype_split_dir <- file.path(output_dir_base, paste0(severity, "/split"))
  subtype_pb_dir    <- file.path(output_dir_base, paste0(severity, "/pseudo_bulk"))
  ensure_dir(subtype_split_dir)
  ensure_dir(subtype_pb_dir)

  # Save train/test subsets
  saveRDS(sub_deng,   file = file.path(subtype_split_dir, paste0(severity, "_subset.RDS")))
  saveRDS(sub_train,  file = file.path(subtype_split_dir, paste0("train_", severity, ".RDS")))
  saveRDS(sub_test,   file = file.path(subtype_split_dir, paste0("test_", severity, ".RDS")))

  # === Pseudobulk generation === #
  generate_multiple_pseudobulks(
    output_dir           = subtype_pb_dir,
    n_runs               = 10,
    n_bulk_samples       = 1000,
    cells_per_bulk       = 100,
    cell_type_column     = "cell_type",
    patient_id_column    = "sample_id",
    seet                 = 100,
    return_used_samples  = TRUE,
    return_patient_metadata = TRUE,
    verbose              = TRUE,
    expr_var             = NULL,
    sub_test
  )

  message("Finished processing: ", severity)
}


# ==== Run for each subtype separately ==== #
process_subtype("severe dengue")
process_subtype("mild dengue")

message("\nAll done!")
