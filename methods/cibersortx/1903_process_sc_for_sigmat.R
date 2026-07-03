rm(list = ls())

library(Seurat)
library(SingleCellExperiment)
library(Matrix)
library(data.table)

# ============================================================
# Paths
# ============================================================
if (.Platform$OS.type == "unix") {
  os_prefix <- "/home/ag_bioinf/"
} else {
  os_prefix <- "G:/tiergenomik/AG_bioinf/"
}

# den_train <- paste0(
#   os_prefix,
#   "research/Ruff_Sergej/10_compare_deconvolution_methods/analysis/data_derived/dengue/split/train_dengue.RDS"
# )

den_train <- paste0(
  os_prefix,
  "research/Ruff_Sergej/10_compare_deconvolution_methods/analysis/data_derived/covid_immune_atlas/split/train_cov_imm.RDS"
)

# out_dir <- paste0(
#   os_prefix,
#   "research/Ruff_Sergej/10_compare_deconvolution_methods/analysis/data_derived/dengue/cibersortx/"
# )

out_dir <- paste0(
  os_prefix,
  "research/Ruff_Sergej/10_compare_deconvolution_methods/analysis/data_derived/covid_immune_atlas/cibersortx/"
)

dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

# ============================================================
# Load Seurat object
# ============================================================
sc_d <- readRDS(den_train)

# ============================================================
# Helpers
# ============================================================
sanitize_cibersortx_labels <- function(x) {
  x <- as.character(x)
  x <- trimws(x)
  x[x %in% c("", "NA", "NaN", "NULL")] <- NA_character_
  x <- gsub("\\.", "-", x)
  x <- gsub("[\t\r\n]+", " ", x)
  x <- gsub("\\s+", " ", x)
  x
}

collapse_duplicate_genes_sparse <- function(mat, gene_symbols) {
  gene_symbols <- as.character(gene_symbols)
  keep <- !is.na(gene_symbols) & gene_symbols != ""

  mat <- mat[keep, , drop = FALSE]
  gene_symbols <- gene_symbols[keep]

  if (!anyDuplicated(gene_symbols)) {
    rownames(mat) <- gene_symbols
    return(mat)
  }

  f <- factor(gene_symbols, levels = unique(gene_symbols))

  mapping <- Matrix::sparseMatrix(
    i = as.integer(f),
    j = seq_along(gene_symbols),
    x = 1,
    dims = c(nlevels(f), length(gene_symbols)),
    dimnames = list(levels(f), NULL)
  )

  collapsed <- mapping %*% mat
  collapsed
}

get_counts_fast <- function(seu, assay = "RNA", layer = "counts") {
  if (!inherits(seu, "Seurat")) {
    stop("`seu` must be a Seurat object.")
  }

  if (!assay %in% names(seu@assays)) {
    stop("Assay '", assay, "' not found.")
  }

  mat = seu[[assay]][layer]

  if (is.null(mat)) {
    stop("Failed to extract matrix from assay/layer.")
  }

  if (!inherits(mat, c("dgCMatrix", "matrix"))) {
    mat <- as(mat, "dgCMatrix")
  }

  mat
}

write_reference_fast <- function(mat, labels, output_file, chunk_nrows = 5000) {
  # mat: genes x cells
  # labels: length = ncol(mat)
  # output format:
  # first row = GeneSymbol + phenotype label for each cell
  # remaining rows = gene expression matrix

  stopifnot(ncol(mat) == length(labels))

  # header line
  header <- data.table::data.table(t(c("GeneSymbol", labels)))
  data.table::fwrite(
    header,
    file = output_file,
    sep = "\t",
    col.names = FALSE,
    row.names = FALSE,
    quote = FALSE
  )

  # chunked append using fwrite (much faster than write.table)
  n <- nrow(mat)
  starts <- seq.int(1, n, by = chunk_nrows)

  for (s in starts) {
    e <- min(s + chunk_nrows - 1L, n)
    idx <- s:e

    block <- as.matrix(mat[idx, , drop = FALSE])
    block_dt <- data.table::as.data.table(block)
    block_dt <- cbind(
      data.table::data.table(GeneSymbol = rownames(mat)[idx]),
      block_dt
    )

    data.table::fwrite(
      block_dt,
      file = output_file,
      sep = "\t",
      append = TRUE,
      col.names = FALSE,
      row.names = FALSE,
      quote = FALSE
    )
  }

  invisible(output_file)
}

# ============================================================
# Main export
# ============================================================
export_cibersortx_sc_reference_fast <- function(
  seu,
  out_dir,
  file_prefix = "sc_d",
  celltype_col = "cell_type",
  assay = "RNA",
  layer = "counts",
  gene_symbol_col = NULL,
  min_cells = 5,
  drop_labels = c("Unknown", "unknown", "Unassigned", "unassigned", "Doublet", "doublet"),
  remove_zero_genes = TRUE,
  dense_threshold_gb = 8,
  chunk_nrows = 5000
) {
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

  output_file <- file.path(out_dir, paste0(file_prefix, "_cibersortx_sc_reference.txt"))
  qc_file <- file.path(out_dir, paste0(file_prefix, "_cibersortx_celltype_counts.tsv"))
  retained_cells_file <- file.path(out_dir, paste0(file_prefix, "_cibersortx_retained_cells.tsv"))
  summary_file <- file.path(out_dir, paste0(file_prefix, "_cibersortx_export_summary.tsv"))

  message("Extracting counts...")
  t0 <- Sys.time()
  mat <- get_counts_fast(seu = seu, assay = assay, layer = layer)
  message("Counts extracted in ", round(difftime(Sys.time(), t0, units = "secs"), 2), " sec")

  if (!celltype_col %in% colnames(seu[[]])) {
    stop("Metadata column '", celltype_col, "' not found.")
  }

  message("Filtering cells...")
  t1 <- Sys.time()

  common_cells <- intersect(colnames(mat), colnames(seu))
  if (length(common_cells) == 0) {
    stop("No overlapping cell names between matrix and metadata.")
  }

  mat <- mat[, common_cells, drop = FALSE]

  labels <- seu[[celltype_col, drop = TRUE]]
  labels <- labels[match(common_cells, colnames(seu))]
  names(labels) <- common_cells

  labels <- sanitize_cibersortx_labels(labels)
  drop_labels <- sanitize_cibersortx_labels(drop_labels)

  keep_cells <- !is.na(labels) & labels != ""

  if (!is.null(drop_labels) && length(drop_labels) > 0) {
    keep_cells <- keep_cells & !(labels %in% drop_labels)
  }

  # keep only cells with non-zero library size
  keep_cells <- keep_cells & (Matrix::colSums(mat) > 0)

  if (!any(keep_cells)) {
    stop("No cells remain after filtering.")
  }

  mat <- mat[, keep_cells, drop = FALSE]
  labels <- labels[keep_cells]

  phenotype_counts_before <- sort(table(labels), decreasing = TRUE)
  keep_types <- names(phenotype_counts_before)[phenotype_counts_before >= min_cells]

  if (length(keep_types) == 0) {
    stop("No phenotype has at least ", min_cells, " cells.")
  }

  keep_cells2 <- labels %in% keep_types
  mat <- mat[, keep_cells2, drop = FALSE]
  labels <- labels[keep_cells2]

  phenotype_counts_after <- sort(table(labels), decreasing = TRUE)

  message("Cell filtering done in ", round(difftime(Sys.time(), t1, units = "secs"), 2), " sec")

  message("Processing genes...")
  t2 <- Sys.time()

  if (is.null(gene_symbol_col)) {
    gene_symbols <- rownames(mat)
  } else {
    feat_meta <- tryCatch(seu[[assay]][[]], error = function(e) NULL)
    if (is.null(feat_meta)) {
      stop("Could not access feature metadata for assay '", assay, "'.")
    }
    if (!gene_symbol_col %in% colnames(feat_meta)) {
      stop("Feature metadata column '", gene_symbol_col, "' not found.")
    }
    gene_symbols <- feat_meta[rownames(mat), gene_symbol_col, drop = TRUE]
  }

  gene_symbols <- as.character(gene_symbols)
  gene_symbols <- trimws(gene_symbols)
  gene_symbols[gene_symbols == ""] <- NA_character_
  gene_symbols <- gsub("[\t\r\n]+", " ", gene_symbols)

  keep_genes <- !is.na(gene_symbols) & gene_symbols != ""
  mat <- mat[keep_genes, , drop = FALSE]
  gene_symbols <- gene_symbols[keep_genes]

  mat <- collapse_duplicate_genes_sparse(mat, gene_symbols)

  if (remove_zero_genes) {
    keep_gene_expr <- Matrix::rowSums(mat) > 0
    mat <- mat[keep_gene_expr, , drop = FALSE]
  }

  if (nrow(mat) == 0) stop("No genes remain after filtering.")
  if (ncol(mat) == 0) stop("No cells remain after filtering.")

  message("Gene processing done in ", round(difftime(Sys.time(), t2, units = "secs"), 2), " sec")

  # Save metadata outputs
  retained_cells_df <- data.table::data.table(
    cell_barcode = colnames(mat),
    phenotype = as.character(labels)
  )
  data.table::fwrite(retained_cells_df, retained_cells_file, sep = "\t")

  qc_df <- data.table::data.table(
    phenotype = names(phenotype_counts_after),
    n_cells = as.integer(phenotype_counts_after)
  )
  data.table::fwrite(qc_df, qc_file, sep = "\t")

  # Decide whether full dense write is feasible
  estimated_dense_gb <- (nrow(mat) * ncol(mat) * 8) / 1024^3

  summary_df <- data.table::data.table(
    output_file = normalizePath(output_file, winslash = "/", mustWork = FALSE),
    qc_file = normalizePath(qc_file, winslash = "/", mustWork = FALSE),
    retained_cells_file = normalizePath(retained_cells_file, winslash = "/", mustWork = FALSE),
    assay = assay,
    layer = layer,
    celltype_col = celltype_col,
    n_genes = nrow(mat),
    n_cells = ncol(mat),
    min_cells = min_cells,
    estimated_dense_gb = round(estimated_dense_gb, 3)
  )
  data.table::fwrite(summary_df, summary_file, sep = "\t")

  message("Writing reference matrix...")
  t3 <- Sys.time()

  old_opts <- options(scipen = 999)
  on.exit(options(old_opts), add = TRUE)

  if (estimated_dense_gb <= dense_threshold_gb) {
    # Fast path: densify once, write once
    message("Using dense fast-write mode (estimated size: ",
            round(estimated_dense_gb, 2), " GB).")

    dense_mat <- as.matrix(mat)
    export_dt <- data.table::as.data.table(dense_mat)
    export_dt <- cbind(
      data.table::data.table(GeneSymbol = rownames(mat)),
      export_dt
    )

    # set column names to phenotype labels
    colnames(export_dt) <- c("GeneSymbol", labels)

    data.table::fwrite(
      export_dt,
      file = output_file,
      sep = "\t",
      quote = FALSE
    )

  } else {
    # Lower-memory path: write by chunks
    message("Using chunked fwrite mode (estimated dense size: ",
            round(estimated_dense_gb, 2), " GB).")

    write_reference_fast(
      mat = mat,
      labels = labels,
      output_file = output_file,
      chunk_nrows = chunk_nrows
    )
  }

  message("Reference write done in ", round(difftime(Sys.time(), t3, units = "secs"), 2), " sec")
  message("Export completed.")
  message("Reference file: ", normalizePath(output_file, winslash = "/", mustWork = FALSE))
  message("Cell-type counts: ", normalizePath(qc_file, winslash = "/", mustWork = FALSE))
  message("Retained cells: ", normalizePath(retained_cells_file, winslash = "/", mustWork = FALSE))
  message("Summary: ", normalizePath(summary_file, winslash = "/", mustWork = FALSE))

  invisible(list(
    output_file = normalizePath(output_file, winslash = "/", mustWork = FALSE),
    qc_file = normalizePath(qc_file, winslash = "/", mustWork = FALSE),
    retained_cells_file = normalizePath(retained_cells_file, winslash = "/", mustWork = FALSE),
    summary_file = normalizePath(summary_file, winslash = "/", mustWork = FALSE),
    phenotype_counts = phenotype_counts_after,
    estimated_dense_gb = estimated_dense_gb
  ))
}

validate_cibersortx_reference <- function(file, min_cells = 5) {
  header <- strsplit(readLines(file, n = 1), "\t", fixed = TRUE)[[1]]
  labels <- header[-1]
  counts <- sort(table(labels), decreasing = TRUE)

  list(
    n_cells = length(labels),
    n_phenotypes = length(counts),
    min_cells_required = min_cells,
    all_phenotypes_meet_threshold = all(counts >= min_cells),
    phenotype_counts = counts
  )
}

# ============================================================
# Run export
# ============================================================
res <- export_cibersortx_sc_reference_fast(
  seu = sc_d,
  out_dir = out_dir,
  file_prefix = "sc_d",
  celltype_col = "cell_type",
  assay = "RNA",
  layer = "counts",
  gene_symbol_col = NULL,
  min_cells = 5,
  drop_labels = c("Unknown", "unknown", "Unassigned", "unassigned", "Doublet", "doublet"),
  remove_zero_genes = TRUE,
  dense_threshold_gb = 8,
  chunk_nrows = 5000
)

print(res$phenotype_counts)

val <- validate_cibersortx_reference(
  file = res$output_file,
  min_cells = 5
)

print(val)