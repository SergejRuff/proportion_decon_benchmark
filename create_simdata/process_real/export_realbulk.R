rm(list=ls())





library(Seurat)
library(tidyverse)
library(SingleCellExperiment)




set.seed(666)

if (.Platform$OS.type == "unix") {
  os_prefix <- "/home/ag_bioinf/"
} else {
  os_prefix <- "G:/tiergenomik/AG_bioinf/"
}

# output_cov <- paste0(os_prefix, "research/Ruff_Sergej/10_compare_deconvolution_methods/analysis/data_derived/real_bulk_pbmc_8k/bulk")
output_cov <- "/home/sergej/Schreibtisch/program/10_compare_deconvolution_methods/analysis/data_derived/real_bulk_pbmc_8k/bulk/"
if (!dir.exists(output_cov)) dir.create(output_cov, recursive = TRUE)



rds_dir <- file.path(output_cov, "rds_files")
 
read_gene_matrix <- function(path) {
  tmp <- read.delim(path, header = TRUE, check.names = FALSE)
  mat <- as.matrix(tmp[, -1, drop = FALSE])
  storage.mode(mat) <- "numeric"
  rownames(mat) <- make.unique(as.character(tmp[[1]]))
  mat
}
 
read_proportions <- function(path) {
  as.matrix(read.delim(path, header = TRUE, check.names = FALSE, row.names = 1))
}
 
match_pair <- function(expr, prop) {
  common <- intersect(colnames(expr), rownames(prop))
  list(
    ground_truth_proportions = prop[common, , drop = FALSE],
    bulk_expression_profiles = expr[, common, drop = FALSE]
  )
}
 
expr_107011 <- as.matrix(read.delim(
  file.path(output_cov, "GSE107011_Processed_data_TPM.txt"),
  header = TRUE, check.names = FALSE, row.names = 1))
pbmc_cols <- grep("_PBMC$", colnames(expr_107011), value = TRUE)
expr_107011 <- expr_107011[, pbmc_cols, drop = FALSE]
colnames(expr_107011) <- sub("_PBMC$", "", colnames(expr_107011))
prop_107011 <- read_proportions(file.path(
  output_cov,
  "ground_truth_GSE107011_MonacoS13_PBMC_bulkRNAseq_flowCytometry_cellFractions.txt"))
 
expr_107572 <- read_gene_matrix(file.path(output_cov, "GSE107572_raw_count_PBMC_RNAseq.txt"))
prop_107572 <- read_proportions(file.path(output_cov, "ground_truth_GSE107572.txt"))
 
expr_120502 <- read_gene_matrix(file.path(output_cov, "GSE120502_raw_counts_GRCh38.p13_NCBI.tsv"))
prop_120502 <- read_proportions(file.path(output_cov, "ground_truth_GSE120502.txt"))
 
micro_path <- file.path(output_cov, "GSE65133_non-normalized.txt")
micro_lines <- readLines(micro_path)
header_idx <- grep("^ID_REF", micro_lines)[1]
gsm_idx <- grep("GSM[0-9]+", micro_lines)[1]
gsm_ids <- strsplit(micro_lines[gsm_idx], "\t")[[1]]
gsm_ids <- gsm_ids[nzchar(gsm_ids)]
micro_raw <- read.delim(micro_path, skip = header_idx - 1, header = TRUE, check.names = FALSE)
sample_cols <- grepl("^SAMPLE", colnames(micro_raw))
expr_65133 <- as.matrix(micro_raw[, sample_cols])
# storage.mode(expr_65133) <- "numeric"
rownames(expr_65133) <- micro_raw[[1]]
colnames(expr_65133) <- gsm_ids
# expr_65133 <- 2^expr_65133 - 1
# expr_65133[expr_65133 < 0] <- 0
 
prop_65133 <- read.delim(file.path(
  output_cov,
  "ground_truth_GSE65133_Newman_PBMC_microarray_flowCytometry_cellFractions.txt"),
  header = TRUE, check.names = FALSE, row.names = 1)
prop_65133 <- prop_65133[order(as.integer(sub("-.*$", "", rownames(prop_65133)))), , drop = FALSE]
prop_65133 <- as.matrix(prop_65133)
rownames(prop_65133) <- gsm_ids
 
GSE107011 <- match_pair(expr_107011, prop_107011)
GSE107572 <- match_pair(expr_107572, prop_107572)
GSE120502 <- match_pair(expr_120502, prop_120502)
GSE65133 <- match_pair(expr_65133, prop_65133)
 
# saveRDS(GSE107011, file.path(rds_dir, "GSE107011.rds"))
# saveRDS(GSE107572, file.path(rds_dir, "GSE107572.rds"))
# saveRDS(GSE120502, file.path(rds_dir, "GSE120502.rds"))
#saveRDS(GSE65133, file.path(rds_dir, "GSE65133.rds"))


