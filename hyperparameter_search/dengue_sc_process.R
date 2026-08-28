rm(list = ls())

# ==== Import libraries ==== #
library(Seurat)
library(tidyverse)
library(SingleCellExperiment)
library(MCMCpack)
library(Matrix)

# ==== Source quasar ==== #
quasar <- list.files("/home/sergej/Schreibtisch/program/quasar/R/", full.names = TRUE)
invisible(lapply(quasar, source))

# ==== Set for reproducibility ==== #
set.seed(123)

# ============================= #
# Helper + output directories   #
# ============================= #
ensure_dir <- function(path) {
  if (!dir.exists(path)) dir.create(path, recursive = TRUE)
  invisible(path)
}

output_dengue <- "/home/sergej/Schreibtisch/program/proportion_decon_benchmark/hyperparameter_search/data"
output_sc     <- "/home/sergej/Schreibtisch/program/dengue_sc"

ensure_dir(output_dengue)
ensure_dir(output_sc)

# =============================== #
# Load dengue blood dataset       #
# =============================== #
deng_b <- readRDS(file.path(output_sc, "dengue_blood.rds"))

# Remove "Cycling T/NK cell" since its not one obvious cell type but the
# combination of two, and "Hematopoietic stem cell" as well
drop_celltypes <- c("Cycling T/NK cell", "Hematopoietic stem cell")
deng_b <- subset(deng_b, subset = cell_type %in% drop_celltypes, invert = TRUE)

deng_b$cell_type <- droplevels(factor(deng_b$cell_type))

cat("\nCell types retained:\n")
print(table(deng_b$cell_type))

# Extract metadata
meta <- deng_b@meta.data %>%
  dplyr::mutate(cell_id = rownames(.))

patient_meta <- meta %>%
  dplyr::select(sample_id, disease_subtype) %>%
  dplyr::distinct()

# ============================================= #
# Step 1: Split patients 70% train / 30% test   #
# stratified by disease_subtype                 #
# ============================================= #
train_patients <- patient_meta %>%
  dplyr::group_by(disease_subtype) %>%
  dplyr::sample_frac(0.7) %>%
  dplyr::pull(sample_id)

test_patients <- setdiff(patient_meta$sample_id, train_patients)

cat("\nPatient split (70/30):\n")
cat("Train patients:", length(train_patients), "\n")
cat("Test patients: ", length(test_patients), "\n")
print(
  patient_meta %>%
    dplyr::mutate(split = ifelse(sample_id %in% train_patients, "train", "test")) %>%
    dplyr::count(disease_subtype, split) %>%
    tidyr::pivot_wider(names_from = split, values_from = n, values_fill = 0)
)

train_cells <- meta %>% dplyr::filter(sample_id %in% train_patients) %>% dplyr::pull(cell_id)
test_cells  <- meta %>% dplyr::filter(sample_id %in% test_patients)  %>% dplyr::pull(cell_id)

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
deng_b_train$n_genes_detected <- Matrix::colSums(train_counts > 0)

deng_b_train <- subset(
  deng_b_train,
  subset = n_genes_detected >= 200 & percent.mt <= 5
)

# ----- TEST ----- #
DefaultAssay(deng_b_test) <- "RNA"
deng_b_test[["percent.mt"]] <- PercentageFeatureSet(deng_b_test, pattern = "^MT-|^mt-")

test_counts <- deng_b_test[["RNA"]]$counts
deng_b_test$n_genes_detected <- Matrix::colSums(test_counts > 0)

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
# Step 4: Filter cell types in    #
# train set only (>= 1000 cells)  #
# =============================== #
min_cells <- 1000
train_cell_type_counts <- table(deng_b_train$cell_type)
keep_celltypes <- names(train_cell_type_counts[train_cell_type_counts >= min_cells])

deng_b_train <- subset(deng_b_train, subset = cell_type %in% keep_celltypes)
deng_b_test  <- subset(deng_b_test,  subset = cell_type %in% keep_celltypes)

summary_df <- data.frame(
  cell_type   = sort(unique(deng_b_train$cell_type)),
  train_cells = sapply(sort(unique(deng_b_train$cell_type)), function(ct) sum(deng_b_train$cell_type == ct)),
  test_cells  = sapply(sort(unique(deng_b_train$cell_type)), function(ct) sum(deng_b_test$cell_type == ct))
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
  dplyr::mutate(pct_within_celltype = round(100 * n_cells / sum(n_cells), 1)) %>%
  dplyr::arrange(cell_type, desc(n_cells), sample_id) %>%
  dplyr::ungroup()

test_patient_contrib <- deng_b_test@meta.data %>%
  dplyr::count(cell_type, sample_id, name = "n_cells") %>%
  dplyr::group_by(cell_type) %>%
  dplyr::mutate(pct_within_celltype = round(100 * n_cells / sum(n_cells), 1)) %>%
  dplyr::arrange(cell_type, desc(n_cells), sample_id) %>%
  dplyr::ungroup()

train_patient_summary <- train_patient_contrib %>%
  dplyr::group_by(cell_type) %>%
  dplyr::summarise(
    train_n_patients        = dplyr::n(),
    train_top_patient       = sample_id[which.max(n_cells)][1],
    train_top_patient_cells = max(n_cells),
    train_top_patient_pct   = max(pct_within_celltype),
    train_patient_contributions = paste0(
      sample_id, ": ", n_cells, " (", pct_within_celltype, "%)",
      collapse = "; "
    ),
    .groups = "drop"
  )

test_patient_summary <- test_patient_contrib %>%
  dplyr::group_by(cell_type) %>%
  dplyr::summarise(
    test_n_patients        = dplyr::n(),
    test_top_patient       = sample_id[which.max(n_cells)][1],
    test_top_patient_cells = max(n_cells),
    test_top_patient_pct   = max(pct_within_celltype),
    test_patient_contributions = paste0(
      sample_id, ": ", n_cells, " (", pct_within_celltype, "%)",
      collapse = "; "
    ),
    .groups = "drop"
  )

summary_df <- summary_df %>%
  dplyr::left_join(train_patient_summary, by = "cell_type") %>%
  dplyr::left_join(test_patient_summary,  by = "cell_type")

cat("\nFiltered balanced dengue summary:\n")
print(summary_df)

cat("\nCell types where one TRAIN patient contributes >50%:\n")
print(summary_df %>% dplyr::filter(train_top_patient_pct > 50) %>%
        dplyr::select(cell_type, train_top_patient, train_top_patient_cells, train_top_patient_pct))

cat("\nCell types where one TEST patient contributes >50%:\n")
print(summary_df %>% dplyr::filter(test_top_patient_pct > 50) %>%
        dplyr::select(cell_type, test_top_patient, test_top_patient_cells, test_top_patient_pct))

patient_contrib_long <- dplyr::bind_rows(
  train_patient_contrib %>% dplyr::mutate(split = "train"),
  test_patient_contrib  %>% dplyr::mutate(split = "test")
) %>%
  dplyr::select(split, cell_type, sample_id, n_cells, pct_within_celltype)

# =============================================== #
# Step 5: Save single-cell objects (input folder)  #
# =============================================== #
saveRDS(object = deng_b,       file = file.path(output_sc, "dengue_subset.RDS"))
saveRDS(object = deng_b_train, file = file.path(output_sc, "train_dengue.RDS"))
saveRDS(object = deng_b_test,  file = file.path(output_sc, "test_dengue.RDS"))

rm(deng_b)
gc()
# ============================================================ #
# Step 6: Simulate pseudo-bulks with quasar_sim_bulk           #
# TRAIN: 500 cells/sample, n = ct * 1000 (n_bulk_samples=NULL) #
# TEST : 100 cells/sample, n = ct * 1000 (n_bulk_samples=NULL) #
# ============================================================ #

# Fix the cell-type order so train and test columns line up
celltype_order <- sort(unique(as.character(deng_b_train$cell_type)))

cat("\nSimulating TRAIN pseudo-bulks...\n")
train_bulk <- quasar_sim_bulk(
  deng_b_train,
  n_bulk_samples          = NULL,        # -> length(celltype_order) * 1000
  cells_per_bulk          = 500,
  mode                    = "bulk",
  cell_type_column                 = "cell_type",
  patient_id_column       = "sample_id",
  select_ct               = celltype_order,
  dirich_alpha            = 1,
  seet                    = 123,
  return_patient_metadata = TRUE,
  return_signature_matrix = FALSE,
  verbose                 = TRUE
)

rm(deng_b_train)
gc()

cat("\nSimulating TEST pseudo-bulks...\n")
test_bulk <- quasar_sim_bulk(
  deng_b_test,
  n_bulk_samples          = NULL,        # -> length(celltype_order) * 1000
  cells_per_bulk          = 100,
  mode                    = "bulk",
  cell_type_column                 = "cell_type",
  patient_id_column       = "sample_id",
  select_ct               = celltype_order,
  dirich_alpha            = 1,
  seet                    = 456,
  return_patient_metadata = TRUE,
  return_signature_matrix = FALSE,
  verbose                 = TRUE
)

rm(deng_b_test)
gc()

stopifnot(identical(colnames(train_bulk$ground_truth_proportions),
                    colnames(test_bulk$ground_truth_proportions)))

cat("\nTrain bulk:", dim(train_bulk$bulk_expression_profiles), "\n")
cat("Test bulk: ", dim(test_bulk$bulk_expression_profiles), "\n")

# =============================== #
# Step 7: Save results            #
# =============================== #

# --- CSV summaries --- #
write.csv(summary_df,
          file = file.path(output_dengue, "balanced_celltype_summary_dengue_filtered.csv"),
          row.names = FALSE)

write.csv(patient_contrib_long,
          file = file.path(output_dengue, "patient_contribution_per_celltype_long.csv"),
          row.names = FALSE)




# --- Pseudo-bulk objects as RDS (expression matrices are too big for CSV) --- #
saveRDS(train_bulk, file = file.path(output_dengue, "train_pseudobulk_dengue.RDS"))
saveRDS(test_bulk,  file = file.path(output_dengue, "test_pseudobulk_dengue.RDS"))





cat("\nDone.\n")
cat("Single-cell objects ->", output_sc, "\n")
cat("Summaries + pseudo-bulks ->", output_dengue, "\n")