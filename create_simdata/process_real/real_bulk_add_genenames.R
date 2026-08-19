rm(list=ls())

library(AnnotationDbi)
library(illuminaHumanv4.db)
library(org.Hs.eg.db)
library(readr)
library(dplyr)

path_rds = "/home/sergej/Schreibtisch/program/10_compare_deconvolution_methods/analysis/data_derived/real_bulk_pbmc_8k/bulk/rds_files"

rds_files = list.files(path_rds,pattern = ".rds",full.names = TRUE)

gse107001 = readRDS(rds_files[[1]])
gse120502 = readRDS(rds_files[[3]])
gse65133 = readRDS(rds_files[[4]])
gse120502_gene_names <- read_tsv(
  list.files(path_rds, pattern = "\\.tsv$", full.names = TRUE),
  show_col_types = FALSE
)

expr <- gse65133$bulk_expression_profiles
ids <- rownames(expr)

gene_symbols <- AnnotationDbi::mapIds(
  illuminaHumanv4.db,
  keys = ids,
  keytype = "PROBEID",
  column = "SYMBOL",
  multiVals = "first"
)

head(gene_symbols)

keep <- !is.na(gene_symbols) & gene_symbols != ""

expr_filtered <- expr[keep, ]
gene_symbols_filtered <- gene_symbols[keep]
probe_ids_filtered <- ids[keep]

# Replace rownames with gene symbols
rownames(expr_filtered) <- make.unique(gene_symbols_filtered)


gse65133$bulk_expression_profiles <- expr_filtered


gse65133$probe_ids <- probe_ids_filtered


saveRDS(gse65133, file = rds_files[[4]])


expr <- gse107001$bulk_expression_profiles
ids <- rownames(expr)

# Remove Ensembl version numbers, e.g. ENSG00000223972.5 -> ENSG00000223972
ids_clean <- sub("\\..*$", "", ids)

gene_symbols <- AnnotationDbi::mapIds(
  org.Hs.eg.db,
  keys = ids_clean,
  keytype = "ENSEMBL",
  column = "SYMBOL",
  multiVals = "first"
)

head(gene_symbols)


keep <- !is.na(gene_symbols) & gene_symbols != ""

expr_filtered <- expr[keep, ]
gene_symbols_filtered <- gene_symbols[keep]
ensembl_ids_filtered <- ids[keep]

rownames(expr_filtered) <- make.unique(gene_symbols_filtered)

gse107001$bulk_expression_profiles <- expr_filtered

# Store original Ensembl IDs as backup
gse107001$ensembl_ids <- ensembl_ids_filtered

saveRDS(gse107001, file = rds_files[[1]])



gse120502_gene_names <- read_tsv(
  list.files(path_rds, pattern = "\\.tsv$", full.names = TRUE),
  show_col_types = FALSE
)

# Load GSE120502 object
gse120502 <- readRDS(rds_files[[3]])

expr <- gse120502$bulk_expression_profiles

# Current rownames are NCBI GeneIDs
ids <- rownames(expr)

# Make sure GeneID is character for matching
gse120502_gene_names <- gse120502_gene_names %>%
  mutate(GeneID = as.character(GeneID))

ids <- as.character(ids)

# Match GeneID to gene Symbol
gene_symbols <- gse120502_gene_names$Symbol[
  match(ids, gse120502_gene_names$GeneID)
]

head(gene_symbols)

keep <- !is.na(gene_symbols) & gene_symbols != ""

expr_filtered <- expr[keep, ]
gene_symbols_filtered <- gene_symbols[keep]
gene_ids_filtered <- ids[keep]

# Replace rownames with gene symbols
rownames(expr_filtered) <- make.unique(gene_symbols_filtered)

# Put filtered expression matrix back into object
gse120502$bulk_expression_profiles <- expr_filtered

# Store original GeneIDs as backup
gse120502$gene_ids <- gene_ids_filtered


saveRDS(gse120502, file = rds_files[[3]])
