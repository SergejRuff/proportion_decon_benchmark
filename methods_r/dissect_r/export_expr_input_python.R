#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(Matrix)
})

PROJ <- "/mnt/ceph-hdd/cold/nhr_ni_starter_26854"

INPUT_ROOT <- file.path(
  PROJ,
  "bulk_deconvolution/output/r_implementations/dissect_10seeds_default5/needed_for_expr"
)

SIM_DATA_PATH <- file.path(INPUT_ROOT, "train_sim_data_with_layers.rds")
TEST_DIR      <- file.path(INPUT_ROOT, "test")

OUT_DIR <- file.path(INPUT_ROOT, "python")

dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)

timestamp <- function() format(Sys.time(), "%Y-%m-%d %H:%M:%S")

log_msg <- function(fmt, ...) {
  message("[", timestamp(), "] ", sprintf(fmt, ...))
}

write_lines_file <- function(x, path) {
  writeLines(as.character(x), path)
}

write_sparse <- function(matrix_object, path) {
  ## Matrix Market keeps these on disk at a fraction of the dense size and is
  ## read directly by scipy.io.mmread.
  sparse <- methods::as(
    methods::as(as.matrix(matrix_object), "CsparseMatrix"),
    "dgCMatrix"
  )
  Matrix::writeMM(sparse, path)
  invisible(path)
}

## ---------------------------------------------------------------------------
## Training reference
## ---------------------------------------------------------------------------

if (!file.exists(SIM_DATA_PATH)) {
  stop(
    "Simulated training data not found: ", SIM_DATA_PATH,
    "\nRun build_dissect_expr_inputs.R first."
  )
}

log_msg("Reading simulated training data: %s", SIM_DATA_PATH)
sim_data <- readRDS(SIM_DATA_PATH)

if (is.null(sim_data$layers)) {
  stop("`sim_data` has no `layers`.")
}

celltype_names <- sim_data$celltype_names
gene_names <- sim_data$gene_names
sample_names <- rownames(sim_data$X)

log_msg(
  "Training: %d samples x %d genes | %d cell types",
  nrow(sim_data$X), ncol(sim_data$X), length(celltype_names)
)

train_dir <- file.path(OUT_DIR, "train")
dir.create(train_dir, recursive = TRUE, showWarnings = FALSE)

log_msg("Writing training bulk")
write_sparse(sim_data$X, file.path(train_dir, "X.mtx"))

log_msg("Writing training proportions")
write.table(
  as.data.frame(sim_data$props, check.names = FALSE),
  file = file.path(train_dir, "props.tsv"),
  sep = "\t",
  quote = FALSE,
  row.names = TRUE,
  col.names = NA
)

write_lines_file(gene_names, file.path(train_dir, "genes.txt"))
write_lines_file(sample_names, file.path(train_dir, "samples.txt"))
write_lines_file(celltype_names, file.path(train_dir, "celltypes.txt"))

layer_dir <- file.path(train_dir, "layers")
dir.create(layer_dir, recursive = TRUE, showWarnings = FALSE)

for (k in seq_along(celltype_names)) {
  ct <- celltype_names[k]
  safe <- gsub("[/ ]", "_", ct)

  log_msg("Writing layer %d/%d: %s", k, length(celltype_names), ct)

  write_sparse(
    sim_data$layers[[ct]],
    file.path(layer_dir, paste0("layer_", sprintf("%02d", k), "_", safe, ".mtx"))
  )
}

## The index file preserves the mapping between file order and cell-type name,
## because the file names are sanitised.
write.table(
  data.frame(
    index = seq_along(celltype_names),
    celltype = celltype_names,
    file = paste0(
      "layer_", sprintf("%02d", seq_along(celltype_names)), "_",
      gsub("[/ ]", "_", celltype_names), ".mtx"
    ),
    stringsAsFactors = FALSE
  ),
  file = file.path(layer_dir, "layer_index.tsv"),
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)

## ---------------------------------------------------------------------------
## Test datasets
## ---------------------------------------------------------------------------

test_files <- list.files(
  TEST_DIR,
  pattern = "^pseudobulk_run_[0-9]+\\.rds$",
  full.names = TRUE
)

if (length(test_files) == 0L) {
  stop("No prepared test files found in: ", TEST_DIR)
}

run_numbers <- suppressWarnings(
  as.integer(sub(".*pseudobulk_run_([0-9]+)\\.rds$", "\\1", basename(test_files)))
)
test_files <- test_files[order(run_numbers)]

test_out <- file.path(OUT_DIR, "test")
dir.create(test_out, recursive = TRUE, showWarnings = FALSE)

for (test_path in test_files) {
  dataset_id <- tools::file_path_sans_ext(basename(test_path))
  log_msg("Writing test dataset: %s", dataset_id)

  test_object <- readRDS(test_path)

  target <- file.path(test_out, dataset_id)
  dir.create(target, recursive = TRUE, showWarnings = FALSE)

  ## Stored genes x samples. Transposed here so Python receives samples x genes,
  ## which is the AnnData convention.
  bulk <- t(as.matrix(test_object$bulk))

  write_sparse(bulk, file.path(target, "X.mtx"))
  write_lines_file(colnames(bulk), file.path(target, "genes.txt"))
  write_lines_file(rownames(bulk), file.path(target, "samples.txt"))

  ## Ground-truth proportions, already restricted and ordered to the training
  ## cell types by build_dissect_expr_inputs.R.
  write.table(
    as.data.frame(test_object$fractions, check.names = FALSE),
    file = file.path(target, "fractions.tsv"),
    sep = "\t",
    quote = FALSE,
    row.names = TRUE,
    col.names = NA
  )

  rm(test_object, bulk)
  gc(verbose = FALSE)
}

log_msg("Done. Python inputs in %s", OUT_DIR)