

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

# ===================================================== #
# Collapse cell types BEFORE splitting                  #
# ===================================================== #
cov_only$cell_type_original <- as.character(cov_only$cell_type)
cov_only$cell_type <- as.character(cov_only$cell_type)

# plasmablasts
cov_only$cell_type[cov_only$cell_type %in% c(
  "IgG plasmablast",
  "plasmablast"
)] <- "plasmablast"

# B cells
cov_only$cell_type[cov_only$cell_type %in% c(
  "memory B cell",
  "naive B cell",
  "transitional stage B cell"
)] <- "B cell"

# CD4 T cells
cov_only$cell_type[cov_only$cell_type %in% c(
  "activated CD4-positive, alpha-beta T cell, human",
  "central memory CD4-positive, alpha-beta T cell",
  "naive thymus-derived CD4-positive, alpha-beta T cell"
)] <- "CD4 T cell"

# CD8 T cells
cov_only$cell_type[cov_only$cell_type %in% c(
  "effector memory CD8-positive, alpha-beta T cell",
  "naive thymus-derived CD8-positive, alpha-beta T cell"
)] <- "CD8 T cell"

cov_only$cell_type <- as.factor(cov_only$cell_type)

cat("Cell types after collapsing:\n")
print(sort(table(cov_only$cell_type), decreasing = TRUE))
cat("\n")

# ===================================================== #
# Remove lymphocyte cell type after collapsing           #
# ===================================================== #
cov_only <- subset(
  cov_only,
  subset = cell_type != "lymphocyte"
)

cov_only$cell_type <- droplevels(as.factor(cov_only$cell_type))

cat("Cell types after removing lymphocyte:\n")
print(sort(table(cov_only$cell_type), decreasing = TRUE))
cat("\n")

# ===================================================== #
# Remove cell types found in only one donor BEFORE split
# ===================================================== #
meta_before_split <- cov_only@meta.data %>%
  dplyr::mutate(cell_id = rownames(.))

celltype_donor_summary <- meta_before_split %>%
  dplyr::group_by(cell_type) %>%
  dplyr::summarise(
    n_donors = dplyr::n_distinct(donor_id),
    n_cells = dplyr::n(),
    .groups = "drop"
  ) %>%
  dplyr::arrange(n_donors, n_cells)

celltypes_one_donor <- celltype_donor_summary %>%
  dplyr::filter(n_donors <= 1) %>%
  dplyr::pull(cell_type)

if(length(celltypes_one_donor) > 0){
  cat("Removing cell types present in only one donor before split:\n")
  print(celltypes_one_donor)
  cat("\n")
  
  cov_only <- subset(cov_only, subset = !(cell_type %in% celltypes_one_donor))
} else {
  cat("No cell types found that are restricted to only one donor.\n\n")
}

cat("Cell types after one-donor removal:\n")
print(sort(table(cov_only$cell_type), decreasing = TRUE))
cat("\n")

# Extract metadata for patient-based splitting
meta <- cov_only@meta.data %>%
  dplyr::mutate(cell_id = rownames(.))

patient_meta <- meta %>%
  dplyr::select(donor_id, disease_general) %>%
  dplyr::distinct()

# =============================== #
# Step 1: Split patients 50/50    #
# =============================== #
train_patients <- patient_meta %>%
  dplyr::group_by(disease_general) %>%
  dplyr::sample_frac(0.5) %>%      # Equal number of patients per disease category
  dplyr::pull(donor_id)

test_patients <- setdiff(patient_meta$donor_id, train_patients)

train_cells <- meta %>% dplyr::filter(donor_id %in% train_patients) %>% dplyr::pull(cell_id)
test_cells  <- meta %>% dplyr::filter(donor_id %in% test_patients) %>% dplyr::pull(cell_id)

cov_train <- subset(cov_only, cells = train_cells)
cov_test  <- subset(cov_only, cells = test_cells)



# ===================================================== #
# Step 2: Cell-level QC separately on train and test    #
# remove cells with <200 genes and >5% mitochondrial    #
# ===================================================== #

# ----- TRAIN ----- #
DefaultAssay(cov_train) <- "RNA"
cov_train[["percent.mt"]] <- PercentageFeatureSet(cov_train, pattern = "^MT-|^mt-")


train_counts <- cov_train[["RNA"]]$counts
train_n_genes_detected <- Matrix::colSums(train_counts > 0)

cov_train$n_genes_detected <- train_n_genes_detected

cov_train <- subset(
  cov_train,
  subset = n_genes_detected >= 200 & percent.mt <= 5
)

# ----- TEST ----- #
DefaultAssay(cov_test) <- "RNA"
cov_test[["percent.mt"]] <- PercentageFeatureSet(cov_test, pattern = "^MT-|^mt-")


test_counts <-cov_test[["RNA"]]$counts
test_n_genes_detected <- Matrix::colSums(test_counts > 0)

cov_test$n_genes_detected <- test_n_genes_detected

cov_test <- subset(
  cov_test,
  subset = n_genes_detected >= 200 & percent.mt <= 5
)

cat("\nAfter cell-level QC:\n")
cat("Train cells:", ncol(cov_train), "\n")
cat("Test cells:", ncol(cov_test), "\n")

# re-check remaining violations
train_counts <- cov_train[["RNA"]]$counts
test_counts  <- cov_test[["RNA"]]$counts

cat("Train cells with <200 genes remaining:", sum(Matrix::colSums(train_counts > 0) < 200), "\n")
cat("Test cells with <200 genes remaining:", sum(Matrix::colSums(test_counts > 0) < 200), "\n")
cat("Train cells with >5% mt remaining:", sum(cov_train$percent.mt > 5), "\n")
cat("Test cells with >5% mt remaining:", sum(cov_test$percent.mt > 5), "\n\n")

# ===================================================== #
# Step 3: Gene filtering on TRAIN ONLY                  #
# remove genes expressed in fewer than 3 train cells    #
# ===================================================== #
train_counts <- cov_train[["RNA"]]$counts
genes_per_train <- Matrix::rowSums(train_counts > 0)

genes_to_keep <- names(genes_per_train)[genes_per_train >= 3]

cov_train <- subset(cov_train, features = genes_to_keep)
cov_test  <- subset(cov_test,  features = intersect(genes_to_keep, rownames(cov_test)))


cov_test <- subset(cov_test, features = rownames(cov_train))

cat("After train-only gene filtering:\n")
cat("Train genes:", nrow(cov_train), "\n")
cat("Test genes:", nrow(cov_test), "\n")


train_counts <- cov_train[["RNA"]]$counts
test_counts  <- cov_test[["RNA"]]$counts

cat("Train genes in <3 cells remaining:", sum(Matrix::rowSums(train_counts > 0) < 3), "\n")
cat("Test genes in <3 cells remaining:", sum(Matrix::rowSums(test_counts > 0) < 3), "\n\n")


stopifnot(identical(rownames(cov_train), rownames(cov_test)))


# =============================== #
# Step 4: Filter cell types in    #
# train set, then match in test   #
# =============================== #
train_cell_type_counts <- table(cov_train$cell_type)
cell_types_to_keep <- names(train_cell_type_counts)[train_cell_type_counts >= 1000]

cov_train <- subset(cov_train, subset = cell_type %in% cell_types_to_keep)
cov_test <- subset(cov_test, subset = cell_type %in% cell_types_to_keep)

# =============================== #
# Step 5: Summary table           #
# =============================== #
summary_df <- data.frame(
  cell_type = sort(unique(cov_train$cell_type)),
  train_cells = sapply(sort(unique(cov_train$cell_type)), function(ct) sum(cov_train$cell_type == ct)),
  test_cells = sapply(sort(unique(cov_test$cell_type)), function(ct) sum(cov_test$cell_type == ct))
) %>%
  mutate(
    percentage = round(100 * train_cells / sum(train_cells), 1)
  )


cat("\nFiltered balanced cell type summary:\n")
print(summary_df)
# ----------------------------------------------------- #
# Add per-patient contribution information to summary_df #
# ----------------------------------------------------- #

train_patient_contrib <- cov_train@meta.data %>%
  dplyr::count(cell_type, donor_id, name = "n_cells") %>%
  dplyr::group_by(cell_type) %>%
  dplyr::mutate(
    pct_within_celltype = round(100 * n_cells / sum(n_cells), 1)
  ) %>%
  dplyr::arrange(cell_type, desc(n_cells), donor_id) %>%
  dplyr::ungroup()

test_patient_contrib <- cov_test@meta.data %>%
  dplyr::count(cell_type, donor_id, name = "n_cells") %>%
  dplyr::group_by(cell_type) %>%
  dplyr::mutate(
    pct_within_celltype = round(100 * n_cells / sum(n_cells), 1)
  ) %>%
  dplyr::arrange(cell_type, desc(n_cells), donor_id) %>%
  dplyr::ungroup()

train_patient_summary <- train_patient_contrib %>%
  dplyr::group_by(cell_type) %>%
  dplyr::summarise(
    train_n_patients = dplyr::n(),
    train_top_patient = donor_id[which.max(n_cells)][1],
    train_top_patient_cells = max(n_cells),
    train_top_patient_pct = max(pct_within_celltype),
    train_patient_contributions = paste0(
      donor_id, ": ", n_cells, " (", pct_within_celltype, "%)",
      collapse = "; "
    ),
    .groups = "drop"
  )

test_patient_summary <- test_patient_contrib %>%
  dplyr::group_by(cell_type) %>%
  dplyr::summarise(
    test_n_patients = dplyr::n(),
    test_top_patient = donor_id[which.max(n_cells)][1],
    test_top_patient_cells = max(n_cells),
    test_top_patient_pct = max(pct_within_celltype),
    test_patient_contributions = paste0(
      donor_id, ": ", n_cells, " (", pct_within_celltype, "%)",
      collapse = "; "
    ),
    .groups = "drop"
  )

summary_df <- summary_df %>%
  dplyr::left_join(train_patient_summary, by = "cell_type") %>%
  dplyr::left_join(test_patient_summary, by = "cell_type")

cat("\nFiltered balanced dengue summary:\n")
print(summary_df)

# Optional: print suspicious dominant contributions
cat("\nCell types where one TRAIN patient contributes >50%:\n")
print(summary_df %>% dplyr::filter(train_top_patient_pct > 50) %>%
        dplyr::select(cell_type, train_top_patient, train_top_patient_cells, train_top_patient_pct))

cat("\nCell types where one TEST patient contributes >50%:\n")
print(summary_df %>% dplyr::filter(test_top_patient_pct > 50) %>%
        dplyr::select(cell_type, test_top_patient, test_top_patient_cells, test_top_patient_pct))

# Optional long-format table if you want easier downstream inspection
patient_contrib_long <- dplyr::bind_rows(
  train_patient_contrib %>% dplyr::mutate(split = "train"),
  test_patient_contrib %>% dplyr::mutate(split = "test")
) %>%
  dplyr::select(split, cell_type, donor_id, n_cells, pct_within_celltype)

# =============================== #
# Step 6: Save results            #
# =============================== #
write.csv(summary_df, file = file.path(output_cov,'balanced_celltype_summary_filtered.csv'), row.names = FALSE)
write.csv(patient_contrib_long,
          file = file.path(output_cov, 'patient_contribution_per_celltype_long.csv'),
          row.names = FALSE)
saveRDS(object = cov_only, file = file.path(output_cov,'cov_immun_subset.RDS'))
saveRDS(object = cov_train, file = file.path(output_cov,'train_cov_imm.RDS'))
saveRDS(object = cov_test, file = file.path(output_cov,'test_cov_imm.RDS'))
