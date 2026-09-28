rm(list=ls())

library(Seurat)
library(dplyr)

hiv <- readRDS("/home/sergej/Schreibtisch/program/10_compare_deconvolution_methods/analysis/data_derived/hiv_data/HIV_blood.rds")

table(hiv$cell_type)

table(hiv$disease)

# control HIV infection 
#   15633         31980

# CD14 monocyte     CD16 monocyte      CD16 NK cell      CD56 NK cell              cDC1 
#              6805              1142              5057               267                31 
#              cDC2   GZMB CD8 T cell   GZMK CD8 T cell         MAIT cell     Memory B cell 
#               312              4513              7307               499              1916 
# Memory CD4 T cell      Naive B cell  Naive CD4 T cell  Naive CD8 T cell        Neutrophil 
#              8787              2225              4400              2772                57 
#               pDC       Plasma cell         Treg cell 
#               142               155              1226 


table(hiv$subject_id)
# CTRL-09 CTRL-13 CTRL-29 CTRL-31  HIV-37  HIV-44  HIV-70  HIV-71  HIV-72  HIV-73  HIV-75 
#    3295    4387    1247    6704    6452    5342    2020    4139    5197    4519    4311 
# 4 conrol and 7 hiv

hiv$cell_type_original <- as.character(hiv$cell_type)
hiv$cell_type <- as.character(hiv$cell_type)

hiv$cell_type[hiv$cell_type %in% c(
  "Memory CD4 T cell",
  "Naive CD4 T cell",
  "Treg cell"
)] <- "CD4 T cell"

hiv$cell_type[hiv$cell_type %in% c(
  "GZMB CD8 T cell",
  "GZMK CD8 T cell",
  "Naive CD8 T cell"
)] <- "CD8 T cell"

hiv$cell_type[hiv$cell_type %in% c(
  "Memory B cell",
  "Naive B cell"
)] <- "B cell"

hiv$cell_type[hiv$cell_type %in% c(
  "CD16 NK cell",
  "CD56 NK cell"
)] <- "NK cell"

hiv$cell_type[hiv$cell_type %in% c(
  "cDC1",
  "cDC2",
  "pDC"
)] <- "dendritic cell"

hiv <- hiv[, !(hiv$cell_type %in% c("MAIT cell", "Neutrophil", "Plasma cell"))]
hiv$cell_type <- droplevels(factor(hiv$cell_type))

print(sort(table(hiv$cell_type), decreasing = TRUE))


DefaultAssay(hiv) <- "RNA"
hiv[["percent.mt"]] <- PercentageFeatureSet(hiv, pattern = "^MT-|^mt-")


train_counts <- hiv[["RNA"]]$counts
train_n_genes_detected <- Matrix::colSums(train_counts > 0)

hiv$n_genes_detected <- train_n_genes_detected

hiv <- subset(
  hiv,
  subset = n_genes_detected >= 200 & percent.mt <= 5
)


cat("Train cells:", ncol(hiv), "\n")

# re-check remaining violations
train_counts <- hiv[["RNA"]]$counts

cat("Train cells with <200 genes remaining:", sum(Matrix::colSums(train_counts > 0) < 200), "\n")

cat("Train cells with >5% mt remaining:", sum(hiv$percent.mt > 5), "\n")


# ===================================================== #
# Step 3: Gene filtering on TRAIN ONLY                  #
# remove genes expressed in fewer than 3 train cells    #
# ===================================================== #
train_counts <- hiv[["RNA"]]$counts
genes_per_train <- Matrix::rowSums(train_counts > 0)

genes_to_keep <- names(genes_per_train)[genes_per_train >= 3]

hiv <- subset(hiv, features = genes_to_keep)





cat("After train-only gene filtering:\n")
cat("Train genes:", nrow(hiv), "\n")



train_counts <- hiv[["RNA"]]$counts


cat("Train genes in <3 cells remaining:", sum(Matrix::rowSums(train_counts > 0) < 3), "\n")


saveRDS(hiv,"/home/sergej/Schreibtisch/program/10_compare_deconvolution_methods/analysis/data_derived/hiv_data/HIV_blood_processed.rds")

