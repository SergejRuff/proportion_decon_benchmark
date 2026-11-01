rm(list = ls())

# Default: preserve existing results. Set OVERWRITE=TRUE to replace them.
OVERWRITE <- identical(toupper(trimws(Sys.getenv("OVERWRITE", "FALSE"))), "TRUE")

write_output <- function(writer, object, file, ...) {
  if (is.character(file) && length(file) == 1L &&
      file.exists(file) && !OVERWRITE) return(invisible(NULL))
  writer(object, file, ...)
}

library(BayesPrism)
library(SingleCellExperiment)
library(Seurat)
library(SeuratObject)

PROJ <- "/mnt/ceph-hdd/cold/nhr_ni_starter_26854/bulk_deconvolution"

source(file.path(PROJ, "proportion_decon_benchmark/methods_python/helper_functions.R"))

# A zero-based CLI argument or Slurm task ID selects one of the eight datasets.
args <- commandArgs(trailingOnly = TRUE)
task_arg <- if (length(args)) args[1L] else
  Sys.getenv("SLURM_ARRAY_TASK_ID", unset = NA_character_)
task_id <- NA_integer_
if (!is.na(task_arg)) {
  task_id <- suppressWarnings(as.integer(task_arg))
  if (!grepl("^[0-9]+$", task_arg) || is.na(task_id)) {
    stop("Array index must be a non-negative integer: ", task_arg)
  }
}
# Keep standalone output names; array tasks get separate summaries and caches.
task_tag <- if (is.na(task_id)) "" else paste0("_task", task_id)

date <- format(Sys.time(), "%d%b%Y")

DROP_CELLTYPES <- c("Dendritics")

bulk_dir <- file.path(PROJ, "data/data_derived/real_bulk/bulk")

sc_ref <- file.path(PROJ,
                    "data/data_derived/real_bulk/pbmc6k_8k_10k_combined_processed.RDS")

out_root <- file.path(PROJ, "output/bayesprism_real")

output_bayes <- file.path(out_root, paste0("run_", date, task_tag))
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
if (length(bulk_files) != 8L) {
  stop("Expected 8 real-bulk RDS files in ", bulk_dir,
       "; found ", length(bulk_files))
}

if (length(bulk_files) == 0L) stop("No .rds bulk files found in: ", bulk_dir)

bulk_files <- sort(bulk_files)
bulk_indices <- seq_along(bulk_files)

dataset_names <- tools::file_path_sans_ext(basename(bulk_files))
names(dataset_names) <- as.character(bulk_indices)

cat("bulk datasets in processing order:\n")
print(data.frame(index = bulk_indices - 1L, dataset = dataset_names,
                 row.names = NULL))

if (!is.na(task_id)) {
  if (task_id >= length(bulk_files)) {
    stop("Array index ", task_id, " out of range for ", length(bulk_files),
         " bulk files.")
  }
  bulk_files <- bulk_files[task_id + 1L]
  bulk_indices <- bulk_indices[task_id + 1L]
  dataset_names <- dataset_names[task_id + 1L]
  message("Array task ", task_id, ": ", dataset_names)
} else {
  message("No array index set, processing all bulk files sequentially")
}

message("Overwrite existing results: ", OVERWRITE)
completed <- file.exists(file.path(tsv_out, paste0(dataset_names, "_bayesprism.tsv")))
if (!OVERWRITE && any(completed)) {
  message("Skipping existing predictions: ", paste(dataset_names[completed], collapse = ", "))
  bulk_files <- bulk_files[!completed]
  bulk_indices <- bulk_indices[!completed]
  dataset_names <- dataset_names[!completed]
}
if (!length(bulk_files)) quit(save = "no", status = 0)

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
write_output(saveRDS, ref, sc_ref_prepared)
cat("\nprepared reference written to:", sc_ref_prepared, "\n\n")

rm(ref); gc()

# The helper scans its input directory. Give it only the selected files,
# using stable numeric names so arbitrary dataset filenames map back correctly.
run_selected_bayesprism <- function() {
  selected_dir <- tempfile("bayesprism_bulk_")
  if (!dir.create(selected_dir)) stop("Cannot create input directory: ", selected_dir)
  on.exit(unlink(selected_dir, recursive = TRUE), add = TRUE)
  staged_files <- file.path(selected_dir, sprintf("bulk_%d.rds", bulk_indices))
  if (!all(file.symlink(normalizePath(bulk_files, mustWork = TRUE), staged_files))) {
    stop("Cannot stage selected BayesPrism bulk files")
  }

  run_bayesprism_bulk(
    single_cell_path = sc_ref_prepared,
    bulk_dir         = selected_dir,
    output_dir       = output_bayes,
    base_name        = base_nm,
    celltype         = "celltype",
    overwrite        = OVERWRITE
  )
}
run_selected_bayesprism()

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
  ds <- dataset_names[[as.character(i)]]

  if (is.null(ds)) {
    warning("no dataset name for index ", i, ", skipping ", basename(f))
    next
  }

  m <- extract_bayes(readRDS(f))

  write_output(saveRDS, m, file.path(tsv_out, sprintf("%s_bayesprism.rds", ds)))
  d <- write_props(m, file.path(tsv_out, sprintf("%s_bayesprism.tsv", ds)))

  cat(sprintf("%-12s (index %d): %d x %d  [%s]\n", ds, i, d[1], d[2],
              paste(colnames(m), collapse = ", ")))
  gc()
}

cat("\nresults:", output_bayes, "\ntsv:", tsv_out, "\n")
