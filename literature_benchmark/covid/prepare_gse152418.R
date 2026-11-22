#!/usr/bin/env Rscript
## COVID-19 literature cohort: GSE152418 (Arunachalam et al., Science 2020, doi:10.1126/science.abc6261).
## Bulk RNA-seq of PBMCs, 17 healthy donors and 17 COVID-19 samples (Moderate / Severe / ICU, plus
## one convalescent sample), Atlanta cohort. No per-sample cell-type truth: the evaluation uses the
## directions of composition changes in COVID-19 PBMCs reported in the literature (expected_changes).
## Downloads the GEO files if missing, maps Ensembl IDs to gene symbols (duplicates summed) and writes
## the same list layout as the other literature cohorts:
##   bulk_expression_profiles  genes x samples, raw counts, gene symbols
##   sample_metadata           one row per sample (rownames = sample names of the count matrix)
##   expected_changes          reported directions, with sources
## Usage:  Rscript prepare_gse152418.R [output_dir]
## Output: <output_dir>/GSE152418_bulk.rds  -> upload to <LIT_DATA_DIR>/covid/GSE152418_bulk.rds

suppressPackageStartupMessages({
  library(Matrix)
  library(AnnotationDbi)
  library(org.Hs.eg.db)
})

args <- commandArgs(trailingOnly = TRUE)
OUT_DIR <- if (length(args)) args[[1]] else "/home/sergej/Schreibtisch/arunachalam_covid"
RAW_DIR <- file.path(OUT_DIR, "raw")
dir.create(RAW_DIR, recursive = TRUE, showWarnings = FALSE)

geo <- "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE152nnn/GSE152418/"
files <- c(counts = "GSE152418_p20047_Study1_RawCounts.txt.gz", matrix = "GSE152418_series_matrix.txt.gz")
urls  <- c(counts = paste0(geo, "suppl/", files[["counts"]]), matrix = paste0(geo, "matrix/", files[["matrix"]]))
for (k in names(files)) {
  target <- file.path(RAW_DIR, files[[k]])
  if (!file.exists(target)) {
    status <- system2("curl", c("-fL", "--retry", "3", shQuote(urls[[k]]), "-o", shQuote(target)))
    if (status != 0L) stop("Download failed: ", urls[[k]])
  }
}

## counts: Ensembl IDs x samples -> gene symbols (duplicated symbols summed)
counts <- as.matrix(read.delim(gzfile(file.path(RAW_DIR, files[["counts"]])), row.names = 1, check.names = FALSE))
storage.mode(counts) <- "double"
stopifnot(all(is.finite(counts)), all(counts >= 0))
sym <- unname(mapIds(org.Hs.eg.db, keys = sub("\\..*$", "", rownames(counts)), keytype = "ENSEMBL",
                     column = "SYMBOL", multiVals = "first"))
ok <- !is.na(sym) & sym != ""
expr <- as.matrix(fac2sparse(factor(sym[ok])) %*% counts[ok, , drop = FALSE])
expr <- expr[rowSums(expr) > 0, , drop = FALSE]

## sample metadata from the series matrix
lines <- readLines(gzfile(file.path(RAW_DIR, files[["matrix"]])))
field <- function(tag) {
  l <- lines[startsWith(lines, tag)]
  lapply(strsplit(l, "\t"), function(v) gsub('^"|"$', "", v[-1]))
}
title <- field("!Sample_title")[[1]]
gsm   <- field("!Sample_geo_accession")[[1]]
chars <- field("!Sample_characteristics_ch1")
char_value <- function(key) {
  hit <- Filter(function(v) any(startsWith(v, paste0(key, ":"))), chars)
  if (!length(hit)) return(rep(NA_character_, length(title)))
  trimws(sub("^[^:]+:", "", hit[[1]]))
}
severity <- char_value("severity")
md <- data.frame(sample = title, gsm = gsm,
                 disease_state = char_value("disease state"),
                 severity = severity,
                 group = ifelse(severity == "Healthy", "Healthy", ifelse(severity == "Convalescent", "Convalescent", "COVID")),
                 days_since_symptom_onset = suppressWarnings(as.numeric(char_value("days_post_symptom_onset"))),
                 sex = char_value("gender"))
covid_id <- regmatches(title, regexpr("[nN][cC][oO][vV]0*[0-9]+", title))
md$donor_id <- title
is_cov <- grepl("[nN][cC][oO][vV]0*[0-9]+", title)
md$donor_id[is_cov] <- sprintf("nCoV%03d", as.integer(sub("^[nN][cC][oO][vV]0*", "", covid_id)))
md$severity <- factor(md$severity, levels = c("Healthy", "Moderate", "Severe", "ICU", "Convalescent"))
rownames(md) <- md$sample
if (!setequal(rownames(md), colnames(expr))) stop("Sample names of counts and series matrix differ")
md <- md[colnames(expr), , drop = FALSE]

## reported directions in COVID-19 PBMCs (proportion of PBMCs, stronger with severity); cell-type
## names as in the atlas reference after renaming in run_quasar_literature.R
expected_changes <- data.frame(
  cell_type = c("CD4", "CD8", "NK", "Mono_Classical"),
  expected_direction = c("decrease", "decrease", "decrease", "increase"),
  comparison = "COVID-19 vs healthy PBMCs; stronger with severity",
  source = c("T-cell lymphopenia in severe COVID-19; scRNA-seq of PBMCs, Cell Discovery 2020 (doi:10.1038/s41421-020-00225-2)",
             "CD8 T cells reduced in COVID-19 PBMCs, particularly in severe cases; Cell Discovery 2020 (doi:10.1038/s41421-020-00225-2); Engineering 2021 (doi:10.1016/j.eng.2021.05.009)",
             "NK cells reduced in severe COVID-19 PBMCs; Cell Discovery 2020 (doi:10.1038/s41421-020-00225-2)",
             "CD14+ (classical) monocytes increased in severe COVID-19 PBMCs; Cell Discovery 2020 (doi:10.1038/s41421-020-00225-2); Engineering 2021 (doi:10.1016/j.eng.2021.05.009)"))

out <- list(
  bulk_expression_profiles = expr,
  sample_metadata = md,
  expected_changes = expected_changes,
  source = list(geo = "GSE152418", paper = "Arunachalam et al., Science 2020, doi:10.1126/science.abc6261",
                files = files, gene_ids = "Ensembl -> symbol (org.Hs.eg.db), duplicates summed"))
path <- file.path(OUT_DIR, "GSE152418_bulk.rds")
saveRDS(out, path)
message(sprintf("Saved %s: %d genes x %d samples", path, nrow(expr), ncol(expr)))
print(table(md$severity))
print(md[, c("donor_id", "group", "severity", "days_since_symptom_onset")], row.names = FALSE)
