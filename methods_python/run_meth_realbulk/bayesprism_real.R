rm(list = ls())

# Default: preserve existing results. Set OVERWRITE=TRUE to replace them.
OVERWRITE <- identical(toupper(trimws(Sys.getenv("OVERWRITE", "FALSE"))), "TRUE")

write_output <- function(writer, object, file, ...) {
  if (is.character(file) && length(file) == 1L &&
      file.exists(file) && !OVERWRITE) return(invisible(NULL))
  writer(object, file, ...)
}

if (.Platform$OS.type == "unix") {
  os_prefix <- "/home/ag_bioinf/"
} else {
  os_prefix <- "G:/tiergenomik/AG_bioinf/"
}

library(BayesPrism)
library(SingleCellExperiment)
library(Seurat)
library(SeuratObject)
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

output_bayes <- paste0(
  os_prefix,
  'research/Ruff_Sergej/10_compare_deconvolution_methods/analysis/output_results_exports/covid_mismatch/bayes_realbulk_',
  date
)

tsv_out <- paste0(
  os_prefix,
  'research/Ruff_Sergej/10_compare_deconvolution_methods/analysis/code/methods_python/run_meth_realbulk/output/bayesprism'
)

clean_bulk_dir <- tempfile("bayesprism_bulk_")

dir.create(output_bayes, recursive = TRUE, showWarnings = FALSE)
dir.create(tsv_out, recursive = TRUE, showWarnings = FALSE)
dir.create(clean_bulk_dir, recursive = TRUE, showWarnings = FALSE)

stopifnot(file.exists(sc_ref), dir.exists(bulk_dir))

base_nm <- 'realbulk'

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
if (length(bulk_files) != 8L) {
  stop("Expected 8 real-bulk RDS files in ", bulk_dir,
       "; found ", length(bulk_files))
}

bulk_files <- sort(bulk_files)
bulk_indices <- seq_along(bulk_files)
dataset_names <- tools::file_path_sans_ext(basename(bulk_files))
names(dataset_names) <- as.character(bulk_indices)
message("Overwrite existing results: ", OVERWRITE)
print(data.frame(index = bulk_indices - 1L, dataset = dataset_names, row.names = NULL))
completed <- file.exists(file.path(tsv_out, paste0(dataset_names, "_bayesprism.tsv")))
if (!OVERWRITE && any(completed)) {
  message("Skipping existing predictions: ", paste(dataset_names[completed], collapse = ", "))
  bulk_files <- bulk_files[!completed]
  bulk_indices <- bulk_indices[!completed]
  dataset_names <- dataset_names[!completed]
}
if (!length(bulk_files)) quit(save = "no", status = 0)

cat("\ncleaning bulk matrices\n")

for (k in seq_along(bulk_files)) {
  b <- readRDS(bulk_files[k])
  b$bulk_expression_profiles <- sanitise_bulk(b$bulk_expression_profiles,
                                              dataset_names[k])
  write_output(saveRDS, b, file.path(clean_bulk_dir,
                       sprintf("bulk_%d.rds", bulk_indices[k])))
  rm(b)
}

ref <- readRDS(sc_ref)

cat("\nreference before filtering:", nrow(ref), "genes x", ncol(ref), "cells\n")
print(table(ref$celltype, ref$donor_id))

cat("\nchecking assay format\n")
ref <- as_v3_assay(ref)

# Remove case-insensitive duplicate gene names
genes <- rownames(ref)
genes_upper <- toupper(genes)

dup <- duplicated(genes_upper)

if (any(dup)) {
  cat("\nFound", sum(dup), "case-insensitive duplicate genes:\n")

  affected <- duplicated(genes_upper) |
              duplicated(genes_upper, fromLast = TRUE)

  print(genes[affected])

  # Retain the first occurrence of each gene
  ref <- subset(ref, features = genes[!dup])
}

stopifnot(!anyDuplicated(toupper(rownames(ref))))

cat("Reference after removing duplicates:",
    nrow(ref), "genes x", ncol(ref), "cells\n")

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

chk <- readRDS(list.files(clean_bulk_dir, full.names = TRUE)[1])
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
write_output(saveRDS, ref, sc_ref_prepared)
cat("\nprepared reference written to:", sc_ref_prepared, "\n\n")

rm(ref); gc()

run_bayesprism_bulk(
  single_cell_path = sc_ref_prepared,
  bulk_dir         = clean_bulk_dir,
  output_dir       = output_bayes,
  base_name        = base_nm,
  celltype         = "celltype",
  overwrite        = OVERWRITE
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
  write_output(write.table, df, file = file, sep = "\t", quote = FALSE,
              row.names = FALSE, col.names = TRUE)
  dim(mat)
}

res_files <- file.path(output_bayes,
                       paste0(base_nm, "_", bulk_indices, "_bayesprism_result.rds"))
res_files <- res_files[file.exists(res_files)]

for (f in res_files) {
  i <- get_idx(f)

  if (!as.character(i) %in% names(dataset_names)) {
    warning("no dataset name for index ", i, ", skipping ", basename(f))
    next
  }

  ds <- dataset_names[[as.character(i)]]
  m <- extract_bayes(readRDS(f))

  write_output(saveRDS, m, file.path(tsv_out, sprintf("%s_bayesprism.rds", ds)))
  d <- write_props(m, file.path(tsv_out, sprintf("%s_bayesprism.tsv", ds)))

  cat(sprintf("%-12s (index %d): %d x %d  [%s]\n", ds, i, d[1], d[2],
              paste(colnames(m), collapse = ", ")))
  gc()
}

cat("\nresults:", output_bayes, "\ntsv:", tsv_out, "\n")