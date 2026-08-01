#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(Matrix)
})

PROJ <- "/mnt/ceph-hdd/cold/nhr_ni_starter_26854"

DATA_ROOT <- file.path(
  PROJ,
  "bulk_deconvolution/data/data_derived/covid_immune_atlas"
)

TRAIN_PATH <- file.path(DATA_ROOT, "rdsfiles", "train_bulk.rds")
TEST_DIR   <- file.path(DATA_ROOT, "rdsfiles", "test")
SC_PATH    <- file.path(DATA_ROOT, "sc_ref", "train_cov_imm.RDS")

OUT_DIR <- file.path(
  PROJ,
  "bulk_deconvolution/output/r_implementations/dissect_10seeds_default5/needed_for_expr"
)

CELLTYPE_COL <- "cell_type"

VALIDATE <- TRUE
VALIDATION_TOLERANCE <- 1e-6

dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)

timestamp <- function() format(Sys.time(), "%Y-%m-%d %H:%M:%S")

log_msg <- function(fmt, ...) {
  message("[", timestamp(), "] ", sprintf(fmt, ...))
}


extract_sc_counts <- function(path, celltype_col) {
  log_msg("Reading single-cell reference: %s", path)
  sc <- readRDS(path)

  if (!inherits(sc, "Seurat")) {
    stop("Expected a Seurat object at: ", path)
  }

  meta <- sc@meta.data

  if (!celltype_col %in% colnames(meta)) {
    stop(
      "Column '", celltype_col, "' not found in meta.data. Available: ",
      paste(colnames(meta), collapse = ", ")
    )
  }

  counts <- NULL

  if ("LayerData" %in% getNamespaceExports("SeuratObject")) {
    counts <- tryCatch(
      SeuratObject::LayerData(sc, assay = "RNA", layer = "counts"),
      error = function(e) NULL
    )
  }

  if (is.null(counts)) {
    counts <- tryCatch(
      sc[["RNA"]]$counts,
      error = function(e) NULL
    )
  }

  if (is.null(counts)) {
    counts <- methods::slot(sc[["RNA"]], "counts")
  }

  if (is.null(counts)) {
    stop("Could not extract a counts matrix from the Seurat object.")
  }

  if (is.null(rownames(counts))) {
    stop("Single-cell counts matrix has no gene names.")
  }

  if (is.null(colnames(counts))) {
    stop("Single-cell counts matrix has no cell names.")
  }

  celltypes <- as.character(meta[[celltype_col]])
  names(celltypes) <- rownames(meta)

  if (!all(colnames(counts) %in% names(celltypes))) {
    stop("Some cells in the counts matrix are absent from meta.data.")
  }

  celltypes <- celltypes[colnames(counts)]

  if (!inherits(counts, "dgCMatrix")) {
    counts <- methods::as(methods::as(counts, "CsparseMatrix"), "dgCMatrix")
  }

  log_msg(
    "Single-cell matrix: %d genes x %d cells | %d cell types",
    nrow(counts), ncol(counts), length(unique(celltypes))
  )

  list(counts = counts, celltypes = celltypes)
}


resolve_cell_positions <- function(entry, cell_names) {
 
  if (length(entry) == 0L) {
    return(integer(0))
  }

  labels <- names(entry)

  if (!is.null(labels) && all(nzchar(labels))) {
    positions <- match(labels, cell_names)

    if (anyNA(positions)) {
      missing <- unique(labels[is.na(positions)])
      stop(
        "Cells absent from the single-cell reference: ",
        paste(utils::head(missing, 5), collapse = ", "),
        if (length(missing) > 5) " ..." else ""
      )
    }

    return(positions)
  }

  positions <- as.integer(entry)

  if (anyNA(positions) || any(positions < 1L) ||
      any(positions > length(cell_names))) {
    stop("Cell indices are out of range for the single-cell reference.")
  }

  positions
}

build_layers <- function(used_samples_by_ct, counts, celltype_names,
                         sample_names, gene_names) {
  n_samples <- length(used_samples_by_ct)
  n_cells <- ncol(counts)
  cell_names <- colnames(counts)

  log_msg(
    "Reconstructing layers for %d samples x %d cell types",
    n_samples, length(celltype_names)
  )

  layers <- setNames(
    vector("list", length(celltype_names)),
    celltype_names
  )

  progress <- utils::txtProgressBar(
    min = 0,
    max = length(celltype_names),
    style = 3
  )
  on.exit(close(progress), add = TRUE)

  for (k in seq_along(celltype_names)) {
    ct <- celltype_names[k]

    row_positions <- integer(0)
    col_positions <- integer(0)

    for (i in seq_len(n_samples)) {
      entry <- used_samples_by_ct[[i]][[ct]]

      if (is.null(entry) || length(entry) == 0L) {
        next
      }

      positions <- resolve_cell_positions(entry, cell_names)

      row_positions <- c(row_positions, positions)
      col_positions <- c(col_positions, rep.int(i, length(positions)))
    }

    if (length(row_positions) == 0L) {
      layers[[ct]] <- matrix(
        0,
        nrow = n_samples,
        ncol = length(gene_names),
        dimnames = list(sample_names, gene_names)
      )
      utils::setTxtProgressBar(progress, k)
      next
    }

  
    W <- Matrix::sparseMatrix(
      i = row_positions,
      j = col_positions,
      x = 1,
      dims = c(n_cells, n_samples)
    )

    contribution <- Matrix::t(counts %*% W)

    layer <- as.matrix(contribution)
    dimnames(layer) <- list(sample_names, gene_names)
    layers[[ct]] <- layer

    rm(W, contribution)
    gc(verbose = FALSE)

    utils::setTxtProgressBar(progress, k)
  }

  layers
}


get_component <- function(object, name, path) {
  if (is.null(object[[name]])) {
    stop("Object in ", path, " has no component `$", name, "`.")
  }
  object[[name]]
}

orient_bulk <- function(expression, gene_names) {

  expression <- as.matrix(expression)

  if (!is.null(rownames(expression)) &&
      length(intersect(rownames(expression), gene_names)) >
      length(intersect(colnames(expression), gene_names))) {
    expression <- t(expression)
  }

  storage.mode(expression) <- "double"
  expression
}

## ---------------------------------------------------------------------------
## Main
## ---------------------------------------------------------------------------

log_msg("Output directory: %s", OUT_DIR)

if (!file.exists(TRAIN_PATH)) stop("Training file not found: ", TRAIN_PATH)
if (!file.exists(SC_PATH))    stop("Single-cell file not found: ", SC_PATH)
if (!dir.exists(TEST_DIR))    stop("Test directory not found: ", TEST_DIR)

sc <- extract_sc_counts(SC_PATH, CELLTYPE_COL)
sc_counts <- sc$counts
gene_names <- rownames(sc_counts)

log_msg("Reading training pseudobulk: %s", TRAIN_PATH)
train_object <- readRDS(TRAIN_PATH)

train_expression <- orient_bulk(
  get_component(train_object, "bulk_expression_profiles", TRAIN_PATH),
  gene_names
)

train_props <- as.matrix(
  get_component(train_object, "ground_truth_proportions", TRAIN_PATH)
)
storage.mode(train_props) <- "double"

used_samples <- get_component(train_object, "used_samples_by_ct", TRAIN_PATH)

if (length(used_samples) != nrow(train_expression)) {
  stop(
    "used_samples_by_ct has ", length(used_samples),
    " entries but the bulk matrix has ", nrow(train_expression), " samples."
  )
}

celltype_names <- colnames(train_props)
sample_names <- rownames(train_expression)

if (is.null(sample_names)) {
  sample_names <- paste0("sample_", seq_len(nrow(train_expression)))
  rownames(train_expression) <- sample_names
}

if (!identical(rownames(train_props), sample_names)) {
  if (all(sample_names %in% rownames(train_props))) {
    train_props <- train_props[sample_names, , drop = FALSE]
  } else {
    rownames(train_props) <- sample_names
  }
}

entry_celltypes <- unique(unlist(lapply(used_samples, names)))
missing_celltypes <- setdiff(celltype_names, entry_celltypes)

if (length(missing_celltypes)) {
  stop(
    "Cell types present in the proportions but absent from used_samples_by_ct: ",
    paste(missing_celltypes, collapse = ", ")
  )
}

sc_celltypes <- unique(sc$celltypes)
unknown <- setdiff(celltype_names, sc_celltypes)

if (length(unknown)) {
  log_msg(
    "WARNING: cell types not present in the reference metadata: %s",
    paste(unknown, collapse = ", ")
  )
}


common_genes <- intersect(colnames(train_expression), gene_names)

if (length(common_genes) == 0L) {
  stop("No shared genes between the pseudobulk matrix and the reference.")
}

log_msg(
  "Genes: %d in bulk, %d in reference, %d shared",
  ncol(train_expression), length(gene_names), length(common_genes)
)

layers <- build_layers(
  used_samples_by_ct = used_samples,
  counts = sc_counts,
  celltype_names = celltype_names,
  sample_names = sample_names,
  gene_names = gene_names
)

layers <- lapply(layers, function(layer) layer[, common_genes, drop = FALSE])
names(layers) <- celltype_names

train_expression <- train_expression[, common_genes, drop = FALSE]


if (VALIDATE) {
  log_msg("Validating that the layers sum to the stored pseudobulk")

  reconstructed <- Reduce(`+`, layers)

  absolute <- abs(reconstructed - train_expression)
  scale_ref <- pmax(abs(train_expression), 1)
  relative <- absolute / scale_ref

  log_msg("Max absolute deviation: %.6g", max(absolute))
  log_msg("Max relative deviation: %.6g", max(relative))
  log_msg(
    "Correlation of summed layers with stored bulk: %.8f",
    stats::cor(as.vector(reconstructed), as.vector(train_expression))
  )

  if (max(relative) > VALIDATION_TOLERANCE) {
    log_msg(
      paste(
        "WARNING: summed layers differ from the stored pseudobulk.",
        "This is expected when the stored matrix was normalised, downsampled,",
        "or built on a different gene set. Inspect before use."
      )
    )
  } else {
    log_msg("Layers reproduce the stored pseudobulk exactly.")
  }

  rm(reconstructed, absolute, relative, scale_ref)
  gc(verbose = FALSE)
}

## ---------------------------------------------------------------------------
## Assemble and write
## ---------------------------------------------------------------------------

sim_data <- list(
  X = train_expression,
  props = train_props,
  cells = NULL,
  gene_names = common_genes,
  celltype_names = celltype_names,
  layers = layers,
  batch = NULL,
  type = "bulk"
)

sim_file <- file.path(OUT_DIR, "train_sim_data_with_layers.rds")

log_msg("Writing simulated training data with layers: %s", sim_file)
saveRDS(sim_data, sim_file, compress = TRUE)

## Test files are copied through with a consistent gene set so the expression
## script can read them without repeating the alignment logic.
test_files <- list.files(
  TEST_DIR,
  pattern = "^pseudobulk_run_[0-9]+\\.rds$",
  full.names = TRUE
)

run_numbers <- suppressWarnings(
  as.integer(sub(".*pseudobulk_run_([0-9]+)\\.rds$", "\\1", basename(test_files)))
)
test_files <- test_files[order(run_numbers)]

log_msg("Preparing %d test files", length(test_files))

test_dir_out <- file.path(OUT_DIR, "test")
dir.create(test_dir_out, recursive = TRUE, showWarnings = FALSE)

test_summary <- vector("list", length(test_files))

for (i in seq_along(test_files)) {
  test_path <- test_files[i]
  dataset_id <- tools::file_path_sans_ext(basename(test_path))

  test_object <- readRDS(test_path)

  test_expression <- as.matrix(
    get_component(test_object, "bulk_expression_profiles", test_path)
  )

  ## dissect_expr() expects genes x samples for `bulk`.
  if (length(intersect(colnames(test_expression), common_genes)) >
      length(intersect(rownames(test_expression), common_genes))) {
    test_expression <- t(test_expression)
  }

  storage.mode(test_expression) <- "double"

  shared <- intersect(rownames(test_expression), common_genes)

  if (length(shared) == 0L) {
    stop("No shared genes between ", dataset_id, " and the training gene set.")
  }

  test_expression <- test_expression[shared, , drop = FALSE]

  test_props <- as.matrix(
    get_component(test_object, "ground_truth_proportions", test_path)
  )
  storage.mode(test_props) <- "double"

  if (!all(celltype_names %in% colnames(test_props))) {
    stop(
      "Test proportions for ", dataset_id,
      " are missing cell types: ",
      paste(setdiff(celltype_names, colnames(test_props)), collapse = ", ")
    )
  }

  test_props <- test_props[, celltype_names, drop = FALSE]

  if (!identical(rownames(test_props), colnames(test_expression))) {
    if (all(colnames(test_expression) %in% rownames(test_props))) {
      test_props <- test_props[colnames(test_expression), , drop = FALSE]
    } else {
      stop("Cannot align test proportions with the bulk samples: ", dataset_id)
    }
  }

  out_file <- file.path(test_dir_out, paste0(dataset_id, ".rds"))

  saveRDS(
    list(
      bulk = test_expression,
      fractions = test_props,
      genes = shared,
      celltypes = celltype_names
    ),
    out_file,
    compress = TRUE
  )

  test_summary[[i]] <- data.frame(
    dataset = dataset_id,
    source_file = test_path,
    prepared_file = out_file,
    n_genes = nrow(test_expression),
    n_samples = ncol(test_expression),
    n_celltypes = ncol(test_props),
    stringsAsFactors = FALSE
  )

  log_msg(
    "%s: %d genes x %d samples",
    dataset_id, nrow(test_expression), ncol(test_expression)
  )

  rm(test_object, test_expression, test_props)
  gc(verbose = FALSE)
}

summary_df <- do.call(rbind, test_summary)

write.table(
  summary_df,
  file.path(OUT_DIR, "prepared_inputs_summary.tsv"),
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)

log_msg("Training samples: %d", nrow(train_expression))
log_msg("Training genes: %d", ncol(train_expression))
log_msg("Cell types: %s", paste(celltype_names, collapse = ", "))
log_msg("Done. Outputs in %s", OUT_DIR)