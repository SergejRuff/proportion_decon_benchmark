rm(list = ls())

if (.Platform$OS.type == "unix") {
  os_prefix <- "/home/ag_bioinf/"
} else {
  os_prefix <- "G:/tiergenomik/AG_bioinf/"
}

library(BayesPrism)
library(SingleCellExperiment)
library(Seurat)
source(paste0(os_prefix, 'research/Ruff_Sergej/10_compare_deconvolution_methods/analysis/code/methods_python/helper_functions.R'))

date <- format(Sys.time(), "%d%b%Y")

output_dir_base <- paste0(os_prefix, 'research/Ruff_Sergej/10_compare_deconvolution_methods/analysis/data_derived')
cov_bulk_path   <- file.path(output_dir_base, 'covid_immune_atlas/pseudo_bulk_all')
cov_train       <- paste0(os_prefix, 'research/Ruff_Sergej/10_compare_deconvolution_methods/analysis/data_derived/covid_immune_atlas/split/train_healthy_ref.RDS')

output_bayes_mismatch <- paste0(os_prefix, 'research/Ruff_Sergej/10_compare_deconvolution_methods/analysis/output_results_exports/mismatch/bayes_healthy_ref_', date)
tsv_out <- paste0(os_prefix, 'research/Ruff_Sergej/10_compare_deconvolution_methods/analysis/code/methods_python/output/cov_mismatch_healthy')

dir.create(output_bayes_mismatch, recursive = TRUE, showWarnings = FALSE)
dir.create(tsv_out, recursive = TRUE, showWarnings = FALSE)

base_nm <- 'covid_healthy'

ref <- readRDS(cov_train)

if (inherits(ref[["RNA"]], "Assay5")) {
  message("[INFO] converting Assay5 -> Assay")
  cnt <- LayerData(ref, assay = "RNA", layer = "counts")
  meta <- ref[[]]
  options(Seurat.object.assay.version = "v3")
  ref <- CreateSeuratObject(counts = cnt, meta.data = meta, assay = "RNA",
                            min.cells = 0, min.features = 0)
  rm(cnt); gc()
}

ref@assays$RNA@counts <- as.matrix(ref@assays$RNA@counts)
ref$cell_type <- droplevels(factor(as.character(ref$cell_type)))
ref <- ref[, !is.na(ref$cell_type)]
Idents(ref) <- ref$cell_type

print(table(ref$cell_type))

cov_train_v3 <- file.path(output_bayes_mismatch, "healthy_ref_v3.RDS")
saveRDS(ref, cov_train_v3)
rm(ref); gc()

run_bayesprism_bulk(
  single_cell_path = cov_train_v3,
  bulk_dir         = cov_bulk_path,
  output_dir       = output_bayes_mismatch,
  base_name        = base_nm,
  celltype         = "cell_type"
)

get_idx <- function(f) as.integer(sub(".*_(\\d+)_bayesprism_result\\.rds$", "\\1", basename(f)))

extract_bayes <- function(x) {
  th <- x@posterior.theta_f
  if (isS4(th) && .hasSlot(th, "theta")) th <- th@theta
  as.matrix(th)
}

write_props <- function(mat, file) {
  df <- data.frame(sample = rownames(mat), mat, check.names = FALSE,
                   stringsAsFactors = FALSE)
  write.table(df, file = file, sep = "\t", quote = FALSE,
              row.names = FALSE, col.names = TRUE)
  dim(mat)
}

res_files <- list.files(output_bayes_mismatch, pattern = "_bayesprism_result\\.rds$",
                        full.names = TRUE)
res_files <- res_files[order(get_idx(res_files))]

for (f in res_files) {
  i <- get_idx(f)
  m <- extract_bayes(readRDS(f))
  saveRDS(m, file.path(tsv_out, sprintf("%s_%d_bayesprism.rds", base_nm, i)))
  d <- write_props(m, file.path(tsv_out, sprintf("%s_%d_bayesprism.tsv", base_nm, i)))
  cat(sprintf("run %2d: %d x %d\n", i, d[1], d[2]))
  gc()
}