rm(list = ls())

library(BayesPrism)
library(SingleCellExperiment)
library(Seurat)
library(SeuratObject)

PROJ <- "/mnt/ceph-hdd/cold/nhr_ni_starter_26854/bulk_deconvolution"

source(file.path(PROJ, "proportion_decon_benchmark/methods_python/helper_functions.R"))

date <- format(Sys.time(), "%d%b%Y")

DROP_CELLTYPES <- c("Dendritics")

bulk_dir <- file.path(PROJ, "data/data_derived/real_bulk/bulk")

sc_ref <- file.path(PROJ,
                    "data/data_derived/real_bulk/pbmc6k_8k_10k_combined_processed.RDS")

out_root <- file.path(PROJ, "output/bayesprism_real")

output_bayes <- file.path(out_root, paste0("run_", date))
tsv_out <- file.path(out_root, "predictions")

dir.create(output_bayes, recursive = TRUE, showWarnings = FALSE)
dir.create(tsv_out, recursive = TRUE, showWarnings = FALSE)

stopifnot(file.exists(sc_ref), dir.exists(bulk_dir))

base_nm <- 'realbulk'

as_v3_assay <- function(obj) {
  layers <- SeuratObject::Layers(obj[["RNA"]])

  if (inherits(obj[["RNA"]], "Assay") && identical(layers, "counts")) {
    cat("  assay already classic Assay with a single counts layer\n")
    return(obj)
  }

  cat("  assay class:", class(obj[["RNA"]])[1],
      "| layers:", paste(layers, collapse = ", "), "\n")

  if (length(grep("^counts", layers)) > 1L) {
    cat("  joining split layers\n")
    obj <- SeuratObject::JoinLayers(obj)
  }

  cnt <- SeuratObject::LayerData(obj, assay = "RNA", layer = "counts")
  meta <- obj[[]]

  old <- getOption("Seurat.object.assay.version")
  options(Seurat.object.assay.version = "v3")
  on.exit(options(Seurat.object.assay.version = old), add = TRUE)

  out <- SeuratObject::CreateSeuratObject(
    counts = cnt, meta.data = meta, assay = "RNA",
    min.cells = 0, min.features = 0
  )

  for (cn in colnames(meta)) out[[cn]] <- meta[[cn]]

  cat("  converted to:", class(out[["RNA"]])[1],
      "| layers:", paste(SeuratObject::Layers(out[["RNA"]]), collapse = ", "),
      "\n")

  rm(cnt); gc(verbose = FALSE)
  out
}

bulk_files <- list.files(bulk_dir, pattern = "\\.rds$", full.names = TRUE,
                         ignore.case = TRUE)

if (length(bulk_files) == 0L) stop("No .rds bulk files found in: ", bulk_dir)

bulk_numbers <- as.numeric(gsub("\\D", "", basename(bulk_files)))
bulk_files <- bulk_files[order(bulk_numbers)]
bulk_numbers <- bulk_numbers[order(bulk_numbers)]

dataset_names <- tools::file_path_sans_ext(basename(bulk_files))
names(dataset_names) <- as.character(bulk_numbers)

cat("bulk datasets in processing order:\n")
print(data.frame(index = bulk_numbers, dataset = dataset_names,
                 row.names = NULL))

ref <- readRDS(sc_ref)

cat("\nreference before filtering:", nrow(ref), "genes x", ncol(ref), "cells\n")
print(table(ref$celltype, ref$donor_id))

cat("\nchecking assay format\n")
ref <- as_v3_assay(ref)

if (length(DROP_CELLTYPES)) {
  present <- intersect(DROP_CELLTYPES, unique(as.character(ref$celltype)))

  if (length(present)) {
    n_before <- ncol(ref)
    ref <- ref[, !(as.character(ref$celltype) %in% present)]
    cat("\nremoved", paste(present, collapse = ", "), ":",
        n_before - ncol(ref), "cells dropped\n")
  }
}

ref$celltype <- droplevels(factor(as.character(ref$celltype)))
ref <- ref[, !is.na(ref$celltype)]
Idents(ref) <- ref$celltype

cat("\nreference after filtering:", nrow(ref), "genes x", ncol(ref), "cells\n")
print(table(ref$celltype, ref$donor_id))

chk <- readRDS(bulk_files[1])
cat("\nshared genes with", dataset_names[1], ":",
    length(intersect(rownames(ref),
                     rownames(chk$bulk_expression_profiles))), "\n")
cat("ref genes e.g.:", paste(head(rownames(ref), 3), collapse = ", "), "\n")
cat("bulk genes e.g.:",
    paste(head(rownames(chk$bulk_expression_profiles), 3), collapse = ", "), "\n")
rm(chk)

cat("\ndensifying counts for BayesPrism\n")
ref@assays$RNA@counts <- as.matrix(ref@assays$RNA@counts)
cat("counts matrix:", nrow(ref@assays$RNA@counts), "x",
    ncol(ref@assays$RNA@counts),
    sprintf("(%.1f GB dense)",
            as.numeric(nrow(ref@assays$RNA@counts)) *
              ncol(ref@assays$RNA@counts) * 8 / 1024^3), "\n")

sc_ref_prepared <- file.path(output_bayes, "pbmc_ref_prepared.RDS")
saveRDS(ref, sc_ref_prepared)
cat("\nprepared reference written to:", sc_ref_prepared, "\n\n")

rm(ref); gc()

run_bayesprism_bulk(
  single_cell_path = sc_ref_prepared,
  bulk_dir         = bulk_dir,
  output_dir       = output_bayes,
  base_name        = base_nm,
  celltype         = "celltype"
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

res_files <- list.files(output_bayes, pattern = "_bayesprism_result\\.rds$",
                        full.names = TRUE)
res_files <- res_files[order(get_idx(res_files))]

for (f in res_files) {
  i <- get_idx(f)
  ds <- dataset_names[[as.character(i)]]

  if (is.null(ds)) {
    warning("no dataset name for index ", i, ", skipping ", basename(f))
    next
  }

  m <- extract_bayes(readRDS(f))

  saveRDS(m, file.path(tsv_out, sprintf("%s_bayesprism.rds", ds)))
  d <- write_props(m, file.path(tsv_out, sprintf("%s_bayesprism.tsv", ds)))

  cat(sprintf("%-12s (index %d): %d x %d  [%s]\n", ds, i, d[1], d[2],
              paste(colnames(m), collapse = ", ")))
  gc()
}

cat("\nresults:", output_bayes, "\ntsv:", tsv_out, "\n")