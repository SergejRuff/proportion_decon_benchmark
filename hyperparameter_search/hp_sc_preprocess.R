hp_read_10x_h5 <- function(h5_file) {
  shape <- as.integer(rhdf5::h5read(h5_file, "matrix/shape"))
  counts <- Matrix::sparseMatrix(
    i = as.integer(rhdf5::h5read(h5_file, "matrix/indices")) + 1L,
    p = as.integer(rhdf5::h5read(h5_file, "matrix/indptr")),
    x = as.numeric(rhdf5::h5read(h5_file, "matrix/data")),
    dims = shape
  )
  symbols <- as.character(rhdf5::h5read(h5_file, "matrix/features/name"))
  barcodes <- as.character(rhdf5::h5read(h5_file, "matrix/barcodes"))
  rhdf5::h5closeAll()
  colnames(counts) <- barcodes
  hp_aggregate_duplicate_symbols(counts, symbols)
}

hp_aggregate_duplicate_symbols <- function(counts, symbols) {
  unique_symbols <- unique(symbols)
  if (length(unique_symbols) == length(symbols)) {
    rownames(counts) <- symbols
    return(counts)
  }
  aggregation <- Matrix::sparseMatrix(
    i = match(symbols, unique_symbols),
    j = seq_along(symbols),
    x = 1,
    dims = c(length(unique_symbols), length(symbols))
  )
  aggregated <- methods::as(aggregation %*% counts, "CsparseMatrix")
  rownames(aggregated) <- unique_symbols
  colnames(aggregated) <- colnames(counts)
  aggregated
}

hp_assert_raw_counts <- function(counts, label) {
  if (any(counts@x < 0)) stop(label, ": negative counts")
  if (any(counts@x != round(counts@x))) stop(label, ": non-integer counts")
  if (anyDuplicated(rownames(counts))) stop(label, ": duplicated gene symbols")
  if (anyDuplicated(colnames(counts))) stop(label, ": duplicated cell barcodes")
  n_ensembl_rows <- sum(grepl("^ENSG[0-9]+(\\.[0-9]+)?$", rownames(counts)))
  if (n_ensembl_rows > 0.01 * nrow(counts)) stop(label, ": row names are not gene symbols")
  invisible(TRUE)
}

hp_read_healthy_breast <- function(raw_dir, config) {
  h5_files <- sort(list.files(file.path(raw_dir, "GSE164898"), pattern = "\\.h5$", full.names = TRUE))
  if (!length(h5_files)) stop("No GSE164898 h5 files found")
  per_library <- lapply(h5_files, function(h5_file) {
    library_id <- sub("^GSM[0-9]+_(.*)_filtered_feature_bc_matrix\\.h5$", "\\1", basename(h5_file))
    gsm_id <- sub("^(GSM[0-9]+)_.*$", "\\1", basename(h5_file))
    counts <- hp_read_10x_h5(h5_file)
    colnames(counts) <- paste0(library_id, "_", colnames(counts))
    donor_id <- if (grepl("Pool", library_id)) "D6-D10_Pool" else library_id
    list(
      counts = counts,
      cell_metadata = data.frame(
        cell_id = colnames(counts),
        library_id = library_id,
        gsm_id = gsm_id,
        donor_id = donor_id,
        row.names = colnames(counts),
        stringsAsFactors = FALSE
      )
    )
  })
  gene_sets <- lapply(per_library, function(x) rownames(x$counts))
  if (!all(vapply(gene_sets, identical, logical(1), gene_sets[[1]]))) stop("GSE164898 libraries differ in genes")
  counts <- do.call(cbind, lapply(per_library, `[[`, "counts"))
  cell_metadata <- do.call(rbind, lapply(per_library, `[[`, "cell_metadata"))
  hp_assert_raw_counts(counts, "GSE164898")

  n_genes_detected <- Matrix::colSums(counts > 0)
  mito_rows <- grepl("^MT-", rownames(counts))
  mito_percent <- 100 * Matrix::colSums(counts[mito_rows, , drop = FALSE]) / pmax(Matrix::colSums(counts), 1)
  cell_metadata$n_genes_detected <- n_genes_detected
  cell_metadata$mito_percent <- mito_percent
  keep <- n_genes_detected >= config$min_genes_per_cell & mito_percent < config$max_mito_percent
  hp_log("GSE164898: kept ", sum(keep), " of ", length(keep), " cells after QC")
  list(counts = counts[, keep, drop = FALSE], cell_metadata = cell_metadata[keep, , drop = FALSE])
}

hp_read_wu_tumour <- function(raw_dir) {
  base <- file.path(raw_dir, "GSE176078", "Wu_etal_2021_BRCA_scRNASeq")
  genes <- data.table::fread(file.path(base, "count_matrix_genes.tsv"), header = FALSE)[[1]]
  barcodes <- data.table::fread(file.path(base, "count_matrix_barcodes.tsv"), header = FALSE)[[1]]
  header <- readLines(file.path(base, "count_matrix_sparse.mtx"), n = 1)
  if (!grepl("integer", header)) stop("GSE176078 matrix is not stored as integer counts")
  hp_log("Reading GSE176078 count matrix")
  triplets <- data.table::fread(
    file.path(base, "count_matrix_sparse.mtx"),
    skip = 2, header = FALSE, colClasses = c("integer", "integer", "numeric")
  )
  counts <- Matrix::sparseMatrix(
    i = triplets[[1]], j = triplets[[2]], x = triplets[[3]],
    dims = c(length(genes), length(barcodes))
  )
  rm(triplets)
  gc(verbose = FALSE)
  colnames(counts) <- barcodes
  counts <- hp_aggregate_duplicate_symbols(counts, genes)
  hp_assert_raw_counts(counts, "GSE176078")

  metadata <- data.table::fread(file.path(base, "metadata.csv"), data.table = FALSE)
  colnames(metadata)[1] <- "cell_id"
  rownames(metadata) <- metadata$cell_id
  metadata <- metadata[colnames(counts), , drop = FALSE]
  if (anyNA(metadata$celltype_major)) stop("GSE176078 cells without celltype_major")
  metadata$donor_id <- metadata$orig.ident
  list(counts = counts, cell_metadata = metadata)
}

hp_log_normalize <- function(counts) {
  library_sizes <- Matrix::colSums(counts)
  normalized <- counts
  normalized@x <- log1p(normalized@x / rep.int(library_sizes, diff(normalized@p)) * 1e4)
  normalized
}

hp_transfer_wu_labels <- function(healthy, tumour, config) {
  reference_labels <- tumour$cell_metadata$celltype_major
  usable <- reference_labels != "Cancer Epithelial"
  set.seed(config$seeds$singler_reference)
  reference_cells <- unlist(lapply(split(which(usable), reference_labels[usable]), function(idx) {
    if (length(idx) > config$singler_reference_cells_per_label) {
      idx[sample.int(length(idx), config$singler_reference_cells_per_label)]
    } else {
      idx
    }
  }), use.names = FALSE)
  shared_genes <- intersect(rownames(healthy$counts), rownames(tumour$counts))
  hp_log("SingleR label transfer: ", length(reference_cells), " Wu reference cells, ",
         ncol(healthy$counts), " healthy cells, ", length(shared_genes), " shared genes")
  prediction <- SingleR::SingleR(
    test = hp_log_normalize(healthy$counts[shared_genes, , drop = FALSE]),
    ref = hp_log_normalize(tumour$counts[shared_genes, reference_cells, drop = FALSE]),
    labels = reference_labels[reference_cells],
    de.method = "classic",
    BPPARAM = BiocParallel::MulticoreParam(workers = config$n_workers)
  )
  data.frame(
    cell_id = colnames(healthy$counts),
    singler_label = prediction$labels,
    singler_pruned_label = prediction$pruned.labels,
    singler_delta_next = prediction$delta.next,
    row.names = colnames(healthy$counts),
    stringsAsFactors = FALSE
  )
}

hp_drop_small_donor_groups <- function(cells, cell_metadata, min_cells, label) {
  group <- paste(cell_metadata[cells, "donor_id"], cell_metadata[cells, "cell_type"], sep = " | ")
  group_size <- table(group)
  small_groups <- names(group_size)[group_size < min_cells]
  if (length(small_groups)) {
    hp_log(label, ": removing ", sum(group %in% small_groups), " cells in donor x cell-type groups with < ",
           min_cells, " cells (", paste(sprintf("%s: %d", small_groups, group_size[small_groups]), collapse = "; "), ")")
  }
  cells[!group %in% small_groups]
}

hp_filter_genes_by_detection <- function(counts, min_cells) {
  detected <- Matrix::rowSums(counts > 0)
  rownames(counts)[detected >= min_cells]
}

hp_make_reference <- function(counts, cell_metadata, cells, genes, split_name, dataset_name) {
  reference_counts <- counts[genes, cells, drop = FALSE]
  reference_metadata <- cell_metadata[cells, , drop = FALSE]
  reference_metadata$split <- split_name
  reference_metadata$dataset <- dataset_name
  stopifnot(identical(colnames(reference_counts), rownames(reference_metadata)))
  stopifnot(!anyNA(reference_metadata$cell_type))
  hp_assert_raw_counts(reference_counts, paste(dataset_name, split_name))
  list(counts = reference_counts, cell_metadata = reference_metadata)
}

hp_reference_files <- function(config, dataset) {
  processed <- hp_dataset_dirs(config, dataset)$processed
  stats::setNames(
    file.path(processed, paste0("sc_", config$splits, "_reference.rds")),
    config$splits
  )
}
