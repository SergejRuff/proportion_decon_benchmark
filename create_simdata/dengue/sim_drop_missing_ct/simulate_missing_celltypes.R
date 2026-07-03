rm(list = ls())

# ==== PATH HANDLING ==== #
if (.Platform$OS.type == "unix") {
  os_prefix <- "/home/ag_bioinf/"
} else {
  os_prefix <- "G:/tiergenomik/AG_bioinf/"
}

# ==== LIBRARIES ==== #
library(Seurat)
library(tidyverse)
library(SingleCellExperiment)

source(paste0(
  os_prefix,
  "research/Ruff_Sergej/10_compare_deconvolution_methods/analysis/code/create_simdata/create_sim_helper_functions.R"
))

set.seed(666)

# ===================================================== #
#                 1. SPLIT DATA                         #
# ===================================================== #

# ==== OUTPUT DIRECTORIES ==== #
output_dir_base    <- paste0(os_prefix, "research/Ruff_Sergej/10_compare_deconvolution_methods/analysis/data_derived")
output_dengue_split <- file.path(output_dir_base, "dengue/split_missing_ct")
ensure_dir(output_dengue_split)

# ==== LOAD DATA & FILTER ==== #
deng_b <- readRDS(paste0(
  os_prefix,
  "research/Ruff_Sergej/08_datacollection/dengue/sc/sc_2/dengue_blood.rds"
))

# Keep only dengue patients with severe/mild subtypes
deng_b <- deng_b[, deng_b$disease %in% "dengue"]
deng_b <- subset(deng_b, subset = disease_subtype %in% c("severe dengue", "mild dengue"))

meta <- deng_b@meta.data %>%
  mutate(cell_id = rownames(.))

# ==== PATIENT SPLIT ==== #
patient_meta <- meta %>%
  select(sample_id, disease_subtype) %>%
  distinct()

train_patients <- patient_meta %>%
  group_by(disease_subtype) %>%
  sample_frac(0.5) %>%
  pull(sample_id)

test_patients <- setdiff(patient_meta$sample_id, train_patients)

train_cells <- meta %>% filter(sample_id %in% train_patients) %>% pull(cell_id)
test_cells  <- meta %>% filter(sample_id %in% test_patients) %>% pull(cell_id)

deng_b_train <- subset(deng_b, cells = train_cells)
deng_b_test  <- subset(deng_b, cells = test_cells)

# ==== SAVE SPLIT ==== #
saveRDS(object = deng_b,       file = file.path(output_dengue_split, "dengue_subset.RDS"))
saveRDS(object = deng_b_train, file = file.path(output_dengue_split, "train_dengue.RDS"))
saveRDS(object = deng_b_test,  file = file.path(output_dengue_split, "test_dengue.RDS"))

# ===================================================== #
#     2. DEFINE NEW FUNCTION FOR BG PSEUDO-BULKS        #
# ===================================================== #

generate_multiple_pseudobulks_bg <- function(
    output_dir,
    n_runs,
    n_bulk_samples,
    cells_per_bulk,
    expr_var = NULL,
    cell_type_column = "cell_type",
    patient_id_column = NULL,
    seet = 1,
    return_used_samples = FALSE,
    return_patient_metadata = FALSE,
    verbose = FALSE,
    ...,
    select_ct = NULL,
    add_perc_background = 0
) {
  if (!dir.exists(output_dir)) {
    dir.create(output_dir, recursive = TRUE)
  }

  for (run_idx in seq_len(n_runs)) {
    cat(sprintf("Generating pseudobulk dataset %d of %d...\n", run_idx, n_runs))

    run_seed <- seet + ((run_idx - 1) * 1000)

    res <- quasar_sim_bulk(
      ...,
      n_bulk_samples       = n_bulk_samples,
      cells_per_bulk       = cells_per_bulk,
      expr_var             = expr_var,
      cell_type_column     = cell_type_column,
      patient_id_column    = patient_id_column,
      select_ct            = select_ct,
      add_perc_background  = add_perc_background,
      seet                 = run_seed,
      return_used_samples  = return_used_samples,
      return_patient_metadata = return_patient_metadata,
      verbose              = verbose
    )

    output_file <- file.path(output_dir, paste0("pseudobulk_run_", run_idx, ".rds"))
    saveRDS(res, output_file)

    if (verbose) {
      cat(sprintf("\nSaved pseudobulk dataset %d to %s\n", run_idx, output_file))
    }
  }

  cat("\n✅ All pseudobulk datasets with hidden background generated and saved.\n")
}

# ===================================================== #
#     3. GENERATE PSEUDO-BULKS WITH HIDDEN BACKGROUND   #
# ===================================================== #

output_dengue_pb <- file.path(output_dir_base, "dengue/pseudo_bulk_hidden_bg")
ensure_dir(output_dengue_pb)

test_dengue <- readRDS(file.path(output_dengue_split, "test_dengue.RDS"))

# ==== Identify 5 most frequent cell types for select_ct ==== #
#meta_test <- test_dengue@meta.data %>%
#  mutate(cell_id = rownames(.))
meta_test <- as.data.frame(test_dengue@meta.data) %>%
  tibble::rownames_to_column("cell_id")

meta_test$cell_type <- as.character(meta_test$cell_type)

select_ct <- meta_test %>%
  dplyr::count(cell_type, sort = TRUE) %>%
  dplyr::slice_head(n = 5) %>%
  dplyr::pull(cell_type)

cat("Selected major cell types (select_ct):\n")
print(select_ct)

# ==== Generate background-inclusive pseudo-bulks ==== #
generate_multiple_pseudobulks_bg(
  output_dir = output_dengue_pb,
  n_runs = 10,
  n_bulk_samples = 1000,
  cells_per_bulk = 100,
  expr_var = NULL,
  cell_type_column = "cell_type",
  patient_id_column = "sample_id",
  seet = 1,
  return_used_samples = TRUE,
  return_patient_metadata = TRUE,
  verbose = TRUE,
  test_dengue,
  select_ct = select_ct,     # top 5 frequent types in test set
  add_perc_background = c(0.1, 0.3)   # 20% background cells
)

cat("✅ Hidden background pseudo-bulk generation complete.\n")


# ===================================================== #
#     4. CREATE TRAIN DATA WITH MAJOR CELL TYPES ONLY   #
# ===================================================== #

train_dengue <- readRDS(file.path(output_dengue_split, "train_dengue.RDS"))

train_major <- subset(train_dengue, subset = cell_type %in% select_ct)

saveRDS(train_major, file = file.path(output_dengue_split, "train_major.RDS"))

cat("✅ train_major.RDS saved with only selected major cell types.\n")
