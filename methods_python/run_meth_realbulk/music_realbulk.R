rm(list = ls())

if (.Platform$OS.type == "unix") {
  os_prefix <- "/home/ag_bioinf/"
} else {
  os_prefix <- "G:/tiergenomik/AG_bioinf/"
}

library(MuSiC)
library(SingleCellExperiment)
library(Seurat)
source(paste0(os_prefix, 'research/Ruff_Sergej/10_compare_deconvolution_methods/analysis/code/methods_python/helper_functions.R'))

date <- format(Sys.time(), "%d%b%Y")

bulk_dir <- paste0(
  os_prefix,
  'research/Ruff_Sergej/10_compare_deconvolution_methods/analysis/data_derived/real_bulk_pbmc_8k/bulk/rds_files'
)

sc_ref <- paste0(
  os_prefix,
  'research/Ruff_Sergej/10_compare_deconvolution_methods/analysis/data_derived/real_bulk_pbmc_8k/ref/processed_seurat/pbmc6k_8k_10k_combined_processed.rds'
)

output_music <- paste0(
  os_prefix,
  'research/Ruff_Sergej/10_compare_deconvolution_methods/analysis/output_results_exports/covid_mismatch/music_realbulk_',
  date
)

tsv_out <- paste0(
  os_prefix,
  'research/Ruff_Sergej/10_compare_deconvolution_methods/analysis/code/methods_python/run_meth_realbulk/output/music'
)

dir.create(output_music, recursive = TRUE, showWarnings = FALSE)
dir.create(tsv_out, recursive = TRUE, showWarnings = FALSE)

stopifnot(file.exists(sc_ref), dir.exists(bulk_dir))

bulk_files <- list.files(bulk_dir, pattern = "\\.rds$", full.names = TRUE,
                         ignore.case = TRUE)

bulk_numbers <- as.numeric(gsub("\\D", "", basename(bulk_files)))
bulk_files <- bulk_files[order(bulk_numbers)]

dataset_names <- tools::file_path_sans_ext(basename(bulk_files))

cat("bulk datasets in processing order:\n")
print(data.frame(index = seq_along(dataset_names), dataset = dataset_names))

ref <- readRDS(sc_ref)
cat("reference:", nrow(ref), "genes x", ncol(ref), "cells\n")
print(table(ref$celltype))
print(table(ref$donor_id))

chk <- readRDS(bulk_files[1])
cat("shared genes with", dataset_names[1], ":",
    length(intersect(rownames(ref), rownames(chk$bulk_expression_profiles))), "\n")
cat("ref genes e.g.:", paste(head(rownames(ref), 3), collapse = ", "), "\n")
cat("bulk genes e.g.:",
    paste(head(rownames(chk$bulk_expression_profiles), 3), collapse = ", "), "\n")

rm(ref, chk); gc()

run_music_bulk(
  single_cell_path = sc_ref,
  bulk_dir         = bulk_dir,
  output_dir       = output_music,
  celltype_column  = "celltype",
  patient_column   = "donor_id",
  base_name        = 'realbulk'
)

get_idx <- function(f) as.integer(sub(".*_(\\d+)_music_result\\.rds$", "\\1", basename(f)))

write_props <- function(mat, file) {
  mat <- as.matrix(mat)
  df <- data.frame(sample = rownames(mat), mat, check.names = FALSE,
                   stringsAsFactors = FALSE)
  write.table(df, file = file, sep = "\t", quote = FALSE,
              row.names = FALSE, col.names = TRUE)
  dim(mat)
}

res_files <- list.files(output_music, pattern = "_music_result\\.rds$",
                        full.names = TRUE)
res_files <- res_files[order(get_idx(res_files))]

for (f in res_files) {
  i <- get_idx(f)

  if (i < 1L || i > length(dataset_names)) {
    warning("no dataset name for index ", i, ", skipping ", basename(f))
    next
  }

  ds <- dataset_names[i]
  m <- as.matrix(readRDS(f))

  saveRDS(m, file.path(tsv_out, sprintf("%s_music.rds", ds)))
  d <- write_props(m, file.path(tsv_out, sprintf("%s_music.tsv", ds)))

  cat(sprintf("%-12s (index %d): %d x %d\n", ds, i, d[1], d[2]))
  gc()
}

cat("\nresults:", output_music, "\ntsv:", tsv_out, "\n")