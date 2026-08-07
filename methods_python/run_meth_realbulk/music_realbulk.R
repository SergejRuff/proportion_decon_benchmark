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

DROP_CELLTYPES <- c("Dendritics")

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

clean_bulk_dir <- file.path(output_music, "bulk_cleaned")

dir.create(output_music, recursive = TRUE, showWarnings = FALSE)
dir.create(tsv_out, recursive = TRUE, showWarnings = FALSE)
dir.create(clean_bulk_dir, recursive = TRUE, showWarnings = FALSE)

stopifnot(file.exists(sc_ref), dir.exists(bulk_dir))

collapse_dupe_genes <- function(m) {
  m <- as.matrix(m)
  base <- sub("\\.[0-9]+$", "", rownames(m))
  n_dup <- sum(duplicated(base))
  if (n_dup == 0L) {
    rownames(m) <- base
    return(m)
  }
  cat("    collapsing", n_dup, "duplicate symbol rows ->",
      length(unique(base)), "unique\n")
  v <- apply(m, 1, function(x) var(x, na.rm = TRUE))
  v[!is.finite(v)] <- -Inf
  ord <- order(base, -v)
  m <- m[ord, , drop = FALSE]
  base <- base[ord]
  m <- m[!duplicated(base), , drop = FALSE]
  rownames(m) <- base[!duplicated(base)]
  m
}

sanitise_bulk <- function(X, ds) {
  X <- as.matrix(X)
  storage.mode(X) <- "double"

  cat("  ", ds, ": ", nrow(X), " genes x ", ncol(X), " samples\n", sep = "")

  n_bad <- sum(!is.finite(X))
  if (n_bad) {
    cat("    zeroing", n_bad, "non-finite value(s)\n")
    X[!is.finite(X)] <- 0
  }

  n_neg <- sum(X < 0)
  if (n_neg) {
    cat("    clipping", n_neg, "negative value(s) to zero\n")
    X[X < 0] <- 0
  }

  X <- collapse_dupe_genes(X)

  keep_g <- rowSums(X) > 0
  if (!all(keep_g)) {
    cat("    dropping", sum(!keep_g), "all-zero gene(s)\n")
    X <- X[keep_g, , drop = FALSE]
  }

  keep_s <- colSums(X) > 0
  if (!all(keep_s)) {
    cat("    dropping", sum(!keep_s), "zero-sum sample(s):",
        paste(colnames(X)[!keep_s], collapse = ", "), "\n")
    X <- X[, keep_s, drop = FALSE]
  }

  cat("    after cleaning: ", nrow(X), " genes x ", ncol(X), " samples",
      "  range ", sprintf("%.2f", min(X)), " to ", sprintf("%.2f", max(X)),
      "\n", sep = "")

  X
}

bulk_files <- list.files(bulk_dir, pattern = "\\.rds$", full.names = TRUE,
                         ignore.case = TRUE)

bulk_numbers <- as.numeric(gsub("\\D", "", basename(bulk_files)))
bulk_files <- bulk_files[order(bulk_numbers)]

dataset_names <- tools::file_path_sans_ext(basename(bulk_files))

cat("bulk datasets in processing order:\n")
print(data.frame(index = seq_along(dataset_names), dataset = dataset_names))

cat("\ncleaning bulk matrices\n")

for (k in seq_along(bulk_files)) {
  b <- readRDS(bulk_files[k])
  b$bulk_expression_profiles <- sanitise_bulk(b$bulk_expression_profiles,
                                              dataset_names[k])
  saveRDS(b, file.path(clean_bulk_dir,
                       sprintf("%02d_%s.rds", k, dataset_names[k])))
  rm(b)
}

sc_d <- readRDS(sc_ref)

cat("\nreference before filtering:", nrow(sc_d), "genes x", ncol(sc_d), "cells\n")
print(table(sc_d$celltype, sc_d$donor_id))

sc_d <- subset(sc_d, subset = celltype != "Dendritics")
sc_d$celltype <- droplevels(factor(as.character(sc_d$celltype)))

cat("\nreference after removing", paste(DROP_CELLTYPES, collapse = ", "), ":",
    nrow(sc_d), "genes x", ncol(sc_d), "cells\n")

ct_tab <- table(sc_d$celltype, sc_d$donor_id)
print(ct_tab)

if (any(ct_tab == 0)) {
  zp <- which(ct_tab == 0, arr.ind = TRUE)
  cat("\nWARNING: cell type x donor combinations with zero cells:\n")
  print(data.frame(celltype = rownames(ct_tab)[zp[, 1]],
                   donor_id = colnames(ct_tab)[zp[, 2]],
                   row.names = NULL))
}

chk <- readRDS(list.files(clean_bulk_dir, full.names = TRUE)[1])
cat("\nshared genes with", dataset_names[1], ":",
    length(intersect(rownames(sc_d),
                     rownames(chk$bulk_expression_profiles))), "\n")
cat("ref genes e.g.:", paste(head(rownames(sc_d), 3), collapse = ", "), "\n")
cat("bulk genes e.g.:",
    paste(head(rownames(chk$bulk_expression_profiles), 3), collapse = ", "), "\n")
rm(chk)

sc_ref_filtered <- file.path(output_music, "pbmc_ref_no_dendritics.rds")
saveRDS(sc_d, sc_ref_filtered)
cat("\nfiltered reference written to:", sc_ref_filtered, "\n\n")

rm(sc_d); gc()

run_music_bulk(
  single_cell_path = sc_ref_filtered,
  bulk_dir         = clean_bulk_dir,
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

  cat(sprintf("%-12s (index %d): %d x %d  [%s]\n", ds, i, d[1], d[2],
              paste(colnames(m), collapse = ", ")))
  gc()
}

cat("\nresults:", output_music, "\ntsv:", tsv_out, "\n")