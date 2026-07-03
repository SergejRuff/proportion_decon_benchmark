
rm(list=ls())

# ==== Path handling for linux server/windows pc ==== #
if(.Platform$OS.type == "unix"){
  os_prefix <- "/home/ag_bioinf/"
}else{
  os_prefix <- "G:/tiergenomik/AG_bioinf/"
}

# ==== Import libraries ==== #
library(Seurat)
library(tidyverse)
library(SingleCellExperiment)

# Helper functions
source(paste0(os_prefix,'research/Ruff_Sergej/10_compare_deconvolution_methods/analysis/code/create_simdata/create_sim_helper_functions.R'))

# ==== Set for reproducibility ==== #
set.seed(123)

# ============================= #
# Create all output directories #
# ============================= #
output_dir_base <- paste0(os_prefix,'research/Ruff_Sergej/10_compare_deconvolution_methods/analysis/data_derived')
output_dengue <- file.path(output_dir_base,'dengue/split')
ensure_dir(output_dengue)

# =============================== #
# Load dengue blood dataset       #
# =============================== #
deng_b <- readRDS(paste0(os_prefix,"research/Ruff_Sergej/08_datacollection/dengue/sc/sc_2/dengue_blood.rds"))

# Keep only dengue cases with relevant subtypes
deng_b <- deng_b[, deng_b$disease %in% "dengue"]
deng_b <- subset(deng_b, subset = disease_subtype %in% c("severe dengue", "mild dengue"))

# Remove it since its not one obvious cell type but the combination of two
deng_b <- subset(deng_b, subset = cell_type != "Cycling T/NK cell")

# Extract metadata
meta <- deng_b@meta.data %>%
  dplyr::mutate(cell_id = rownames(.))

patient_meta <- meta %>%
  dplyr::select(sample_id, disease_subtype) %>%
  dplyr::distinct()

# =============================== #
# Step 1: Split patients equally  #
# =============================== #
train_patients <- patient_meta %>%
  dplyr::group_by(disease_subtype) %>%
  dplyr::sample_frac(0.5) %>%
  dplyr::pull(sample_id)

test_patients <- setdiff(patient_meta$sample_id, train_patients)

train_cells <- meta %>% dplyr::filter(sample_id %in% train_patients) %>% dplyr::pull(cell_id)
test_cells  <- meta %>% dplyr::filter(sample_id %in% test_patients) %>% dplyr::pull(cell_id)

deng_b_train <- subset(deng_b, cells = train_cells)
deng_b_test  <- subset(deng_b, cells = test_cells)

# ===================================================== #
# Step 2: Cell-level QC separately on train and test    #
# remove cells with <200 genes and >5% mitochondrial    #
# ===================================================== #

# ----- TRAIN ----- #
DefaultAssay(deng_b_train) <- "RNA"
deng_b_train[["percent.mt"]] <- PercentageFeatureSet(deng_b_train, pattern = "^MT-|^mt-")


train_counts <- deng_b_train[["RNA"]]$counts
train_n_genes_detected <- Matrix::colSums(train_counts > 0)

deng_b_train$n_genes_detected <- train_n_genes_detected

deng_b_train <- subset(
  deng_b_train,
  subset = n_genes_detected >= 200 & percent.mt <= 5
)

# ----- TEST ----- #
DefaultAssay(deng_b_test) <- "RNA"
deng_b_test[["percent.mt"]] <- PercentageFeatureSet(deng_b_test, pattern = "^MT-|^mt-")


test_counts <-deng_b_test[["RNA"]]$counts
test_n_genes_detected <- Matrix::colSums(test_counts > 0)

deng_b_test$n_genes_detected <- test_n_genes_detected

deng_b_test <- subset(
  deng_b_test,
  subset = n_genes_detected >= 200 & percent.mt <= 5
)

cat("\nAfter cell-level QC:\n")
cat("Train cells:", ncol(deng_b_train), "\n")
cat("Test cells:", ncol(deng_b_test), "\n")

# re-check remaining violations
train_counts <- deng_b_train[["RNA"]]$counts
test_counts  <- deng_b_test[["RNA"]]$counts

cat("Train cells with <200 genes remaining:", sum(Matrix::colSums(train_counts > 0) < 200), "\n")
cat("Test cells with <200 genes remaining:", sum(Matrix::colSums(test_counts > 0) < 200), "\n")
cat("Train cells with >5% mt remaining:", sum(deng_b_train$percent.mt > 5), "\n")
cat("Test cells with >5% mt remaining:", sum(deng_b_test$percent.mt > 5), "\n\n")

# ===================================================== #
# Step 3: Gene filtering on TRAIN ONLY                  #
# remove genes expressed in fewer than 3 train cells    #
# ===================================================== #
train_counts <- deng_b_train[["RNA"]]$counts
genes_per_train <- Matrix::rowSums(train_counts > 0)

genes_to_keep <- names(genes_per_train)[genes_per_train >= 3]

deng_b_train <- subset(deng_b_train, features = genes_to_keep)
deng_b_test  <- subset(deng_b_test,  features = intersect(genes_to_keep, rownames(deng_b_test)))


deng_b_test <- subset(deng_b_test, features = rownames(deng_b_train))

cat("After train-only gene filtering:\n")
cat("Train genes:", nrow(deng_b_train), "\n")
cat("Test genes:", nrow(deng_b_test), "\n")


train_counts <- deng_b_train[["RNA"]]$counts
test_counts  <- deng_b_test[["RNA"]]$counts

cat("Train genes in <3 cells remaining:", sum(Matrix::rowSums(train_counts > 0) < 3), "\n")
cat("Test genes in <3 cells remaining:", sum(Matrix::rowSums(test_counts > 0) < 3), "\n\n")


stopifnot(identical(rownames(deng_b_train), rownames(deng_b_test)))


# =============================== #
# Step 2: Filter cell types in    #
# train set only (>= 1000 cells)  #
# =============================== #
min_cells <- 1000
train_cell_type_counts <- table(deng_b_train$cell_type)
keep_celltypes <- names(train_cell_type_counts[train_cell_type_counts >= min_cells])

deng_b_train <- subset(deng_b_train, subset = cell_type %in% keep_celltypes)
deng_b_test  <- subset(deng_b_test, subset = cell_type %in% keep_celltypes)


# # ===================================================== #
# # Step 5: Cap donor-dominated cell types                #
# # ===================================================== #

# # ----- CD14 monocyte in TRAIN ----- #
# cd14_cap <- 529

# train_meta <- deng_b_train@meta.data %>%
#   dplyr::mutate(cell_id = rownames(.))

# cd14_cells_keep <- train_meta %>%
#   dplyr::filter(cell_type == "CD14 monocyte") %>%
#   dplyr::group_by(sample_id) %>%
#   dplyr::group_modify(~ .x[sample(seq_len(nrow(.x)), size = min(nrow(.x), cd14_cap)), , drop = FALSE]) %>%
#   dplyr::ungroup() %>%
#   dplyr::pull(cell_id)

# other_train_cells <- train_meta %>%
#   dplyr::filter(cell_type != "CD14 monocyte") %>%
#   dplyr::pull(cell_id)

# deng_b_train <- subset(deng_b_train, cells = c(other_train_cells, cd14_cells_keep))

# # ----- Plasma cell in TEST ----- #
# plasma_cap <- 3433

# test_meta <- deng_b_test@meta.data %>%
#   dplyr::mutate(cell_id = rownames(.))

# plasma_cells_keep <- test_meta %>%
#   dplyr::filter(cell_type == "Plasma cell") %>%
#   dplyr::group_by(sample_id) %>%
#   dplyr::group_modify(~ .x[sample(seq_len(nrow(.x)), size = min(nrow(.x), plasma_cap)), , drop = FALSE]) %>%
#   dplyr::ungroup() %>%
#   dplyr::pull(cell_id)

# other_test_cells <- test_meta %>%
#   dplyr::filter(cell_type != "Plasma cell") %>%
#   dplyr::pull(cell_id)

# deng_b_test <- subset(deng_b_test, cells = c(other_test_cells, plasma_cells_keep))

# # ----- Memory CD8 T cell in TRAIN ----- #
# memcd8_cap <- 500

# train_meta <- deng_b_train@meta.data %>%
#   dplyr::mutate(cell_id = rownames(.))

# memcd8_cells_keep <- train_meta %>%
#   dplyr::filter(cell_type == "Memory CD8 T cell") %>%
#   dplyr::group_by(sample_id) %>%
#   dplyr::group_modify(~ .x[sample(seq_len(nrow(.x)), size = min(nrow(.x), memcd8_cap)), , drop = FALSE]) %>%
#   dplyr::ungroup() %>%
#   dplyr::pull(cell_id)

# other_train_cells <- train_meta %>%
#   dplyr::filter(cell_type != "Memory CD8 T cell") %>%
#   dplyr::pull(cell_id)

# deng_b_train <- subset(deng_b_train, cells = c(other_train_cells, memcd8_cells_keep))

# cat("After donor caps:\n")
# cat("Train cells:", ncol(deng_b_train), "\n")
# cat("Test cells:", ncol(deng_b_test), "\n\n")

# # Re-check that capped cell types still satisfy minimum train count if desired
# train_cell_type_counts_after_cap <- table(deng_b_train$cell_type)
# keep_celltypes_after_cap <- names(train_cell_type_counts_after_cap[train_cell_type_counts_after_cap >= min_cells])

# deng_b_train <- subset(deng_b_train, subset = cell_type %in% keep_celltypes_after_cap)
# deng_b_test  <- subset(deng_b_test, subset = cell_type %in% keep_celltypes_after_cap)

# =============================== #
# Step 4: Create summary table    #
# =============================== #
summary_df <- data.frame(
  cell_type = sort(unique(deng_b_train$cell_type)),
  train_cells = sapply(sort(unique(deng_b_train$cell_type)), function(ct) sum(deng_b_train$cell_type == ct)),
  test_cells = sapply(sort(unique(deng_b_train$cell_type)), function(ct) sum(deng_b_test$cell_type == ct))
) %>%
  mutate(
    percentage = round(100 * train_cells / sum(train_cells), 1)
  )

# ----------------------------------------------------- #
# Add per-patient contribution information to summary_df #
# ----------------------------------------------------- #

train_patient_contrib <- deng_b_train@meta.data %>%
  dplyr::count(cell_type, sample_id, name = "n_cells") %>%
  dplyr::group_by(cell_type) %>%
  dplyr::mutate(
    pct_within_celltype = round(100 * n_cells / sum(n_cells), 1)
  ) %>%
  dplyr::arrange(cell_type, desc(n_cells), sample_id) %>%
  dplyr::ungroup()

test_patient_contrib <- deng_b_test@meta.data %>%
  dplyr::count(cell_type, sample_id, name = "n_cells") %>%
  dplyr::group_by(cell_type) %>%
  dplyr::mutate(
    pct_within_celltype = round(100 * n_cells / sum(n_cells), 1)
  ) %>%
  dplyr::arrange(cell_type, desc(n_cells), sample_id) %>%
  dplyr::ungroup()

train_patient_summary <- train_patient_contrib %>%
  dplyr::group_by(cell_type) %>%
  dplyr::summarise(
    train_n_patients = dplyr::n(),
    train_top_patient = sample_id[which.max(n_cells)][1],
    train_top_patient_cells = max(n_cells),
    train_top_patient_pct = max(pct_within_celltype),
    train_patient_contributions = paste0(
      sample_id, ": ", n_cells, " (", pct_within_celltype, "%)",
      collapse = "; "
    ),
    .groups = "drop"
  )

test_patient_summary <- test_patient_contrib %>%
  dplyr::group_by(cell_type) %>%
  dplyr::summarise(
    test_n_patients = dplyr::n(),
    test_top_patient = sample_id[which.max(n_cells)][1],
    test_top_patient_cells = max(n_cells),
    test_top_patient_pct = max(pct_within_celltype),
    test_patient_contributions = paste0(
      sample_id, ": ", n_cells, " (", pct_within_celltype, "%)",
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
  dplyr::select(split, cell_type, sample_id, n_cells, pct_within_celltype)

print(summary_df)
# =============================== #
# Step 6: Save results            #
# =============================== #
write.csv(summary_df,
          file = file.path(output_dengue, 'balanced_celltype_summary_dengue_filtered.csv'),
          row.names = FALSE)

write.csv(patient_contrib_long,
          file = file.path(output_dengue, 'patient_contribution_per_celltype_long.csv'),
          row.names = FALSE)
saveRDS(object = deng_b, file = file.path(output_dengue, 'dengue_subset.RDS'))
saveRDS(object = deng_b_train, file = file.path(output_dengue, 'train_dengue.RDS'))
saveRDS(object = deng_b_test, file = file.path(output_dengue, 'test_dengue.RDS'))
