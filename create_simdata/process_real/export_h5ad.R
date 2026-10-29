rm(list = ls())

overwrite <- FALSE
annotate_GSE65133 <- FALSE

library(Seurat)

if (isTRUE(annotate_GSE65133)) {
  library(AnnotationDbi)
  library(illuminaHumanv4.db)
}

quasar <- list.files("/home/sergej/Schreibtisch/program/quasar/R/", full.names = TRUE)
lapply(quasar, source)
source('create_simdata/create_sim_helper_functions.R')

ensure_dir <- function(path) {
  if (!dir.exists(path)) {
    dir.create(path, recursive = TRUE)
    message("Folder created: ", path)
  } else {
    message("Folder already exists: ", path)
  }
}

base_dir <- "/home/sergej/Schreibtisch/program/10_compare_deconvolution_methods/analysis/data_derived/real_bulk_pbmc_8k"

ref_path  <- file.path(base_dir, "ref/processed_seurat/pbmc6k_8k_10k_combined_processed.rds")
bulk_dir  <- file.path(base_dir, "bulk/rds_files")
output_dir <- file.path(base_dir, "h5ad_files")
pb_out_dir <- file.path(base_dir, "pseudo_bulk_train")
pb_out_rds <- file.path(pb_out_dir, "pbmc_healthy_pb.RDS")
ref_out_rds <- file.path(pb_out_dir, "pbmc_ref_filtered.RDS")
pb_out_h5ad <- file.path(output_dir, "pbmc_healthy_pb.h5ad")

ensure_dir(output_dir)
ensure_dir(pb_out_dir)

skip_existing <- function(path, overwrite = FALSE) {
  if (!overwrite && file.exists(path)) {
    message("Skipping existing file: ", path)
    return(TRUE)
  }
  FALSE
}

export_bulk_h5ad <- function(bulk, output_file, label, overwrite = FALSE) {
  if (skip_existing(output_file, overwrite)) {
    return(invisible(NULL))
  }

  if (!"bulk_expression_profiles" %in% names(bulk)) {
    stop("Object does not contain 'bulk_expression_profiles': ", label)
  }

  if (!"ground_truth_proportions" %in% names(bulk)) {
    stop("Object does not contain 'ground_truth_proportions': ", label)
  }

  bulk_mat <- bulk$bulk_expression_profiles

  if (is.null(colnames(bulk_mat))) {
    stop("Bulk matrix has no sample names: ", label)
  }

  bulk_obs <- data.frame(
    sample = colnames(bulk_mat),
    row.names = colnames(bulk_mat),
    check.names = FALSE
  )

  prop_mat <- as.matrix(bulk$ground_truth_proportions)

  if (nrow(prop_mat) != ncol(bulk_mat)) {
    if (ncol(prop_mat) == ncol(bulk_mat)) {
      prop_mat <- t(prop_mat)
    } else {
      stop(
        "ground_truth_proportions dimensions do not match bulk samples in: ",
        label,
        "\nExpected rows or columns = ", ncol(bulk_mat),
        ", but got ", nrow(prop_mat), " x ", ncol(prop_mat)
      )
    }
  }

  if (!is.null(rownames(prop_mat))) {
    if (!all(colnames(bulk_mat) %in% rownames(prop_mat))) {
      stop("Not all bulk sample names are present in ground_truth_proportions rownames: ",
           label)
    }
    prop_mat <- prop_mat[colnames(bulk_mat), , drop = FALSE]
  }

  rownames(prop_mat) <- colnames(bulk_mat)

  if (is.null(colnames(prop_mat))) {
    colnames(prop_mat) <- paste0("prop_", seq_len(ncol(prop_mat)))
  }

  message("Bulk matrix: ", nrow(bulk_mat), " genes x ", ncol(bulk_mat), " samples")
  message("Proportions: ", nrow(prop_mat), " samples x ", ncol(prop_mat), " cell types")
  message("Cell types: ", paste(colnames(prop_mat), collapse = ", "))

  quasar_h5adexporter(
    object = bulk_mat,
    filename = output_file,
    obs = bulk_obs,
    fractions = prop_mat,
    fractions_to = "obs",
    bulk_orientation = "genes_x_samples",
    overwrite = overwrite
  )

  message("Exported: ", output_file)
  invisible(dim(bulk_mat))
}

message("\n=== pbmc_healthy_pb ===")

write_pb_rds <- !skip_existing(pb_out_rds, overwrite)
write_ref_rds <- !skip_existing(ref_out_rds, overwrite)
write_pb_h5ad <- !skip_existing(pb_out_h5ad, overwrite)

if (write_pb_rds || write_ref_rds) {
  if (!file.exists(ref_path)) {
    stop("Reference file does not exist:\n", ref_path)
  }

  message("Reading reference: ", ref_path)
  healthy_only <- readRDS(ref_path)
  healthy_only <- subset(healthy_only, subset = celltype != "Dendritics")
  healthy_only$celltype <- droplevels(healthy_only$celltype)
  Idents(healthy_only) <- healthy_only$celltype

  message("Reference: ", nrow(healthy_only), " genes x ", ncol(healthy_only), " cells")
  print(table(healthy_only$celltype))
  print(table(healthy_only$donor_id))

  if (write_ref_rds) {
    saveRDS(healthy_only, ref_out_rds)
    message("Saved reference: ", ref_out_rds)
  }

  if (write_pb_rds) {
    health_bulk <- quasar_sim_bulk(
      healthy_only,
      n_bulk_samples = NULL,
      cells_per_bulk = 500,
      cell_type_column = 'celltype',
      patient_id_column = 'donor_id',
      seet = 100,
      return_used_samples = TRUE,
      return_patient_metadata = TRUE,
      verbose = TRUE
    )

    saveRDS(health_bulk, pb_out_rds)
    message("Saved pseudo-bulk RDS: ", pb_out_rds)
  }

  rm(healthy_only)
  gc()
}

if (write_pb_h5ad) {
  if (!write_pb_rds) {
    message("Reading pseudo-bulk: ", pb_out_rds)
    health_bulk <- readRDS(pb_out_rds)
  }

  export_bulk_h5ad(
    bulk = health_bulk,
    output_file = pb_out_h5ad,
    label = "pbmc_healthy_pb",
    overwrite = overwrite
  )
}

if (write_pb_rds || write_pb_h5ad) {
  rm(health_bulk)
  gc()
}

bulk_files <- list.files(bulk_dir)

map_illumina_probes <- function(bulk) {
  symbols <- mapIds(illuminaHumanv4.db,
                    keys = rownames(bulk$bulk_expression_profiles),
                    column = "SYMBOL", keytype = "PROBEID",
                    multiVals = "first")

  X <- bulk$bulk_expression_profiles

  keep <- !is.na(symbols)
  X <- X[keep, , drop = FALSE]
  sym <- symbols[keep]

  v <- apply(X, 1, var)
  best <- tapply(seq_along(sym), sym, function(i) i[which.max(v[i])])

  X <- X[unlist(best), , drop = FALSE]
  rownames(X) <- names(best)

  message("Probe mapping: ", length(symbols), " probes -> ", nrow(X), " unique symbols")

  bulk$bulk_expression_profiles <- X
  bulk
}

for (f in bulk_files) {
  ds <- tools::file_path_sans_ext(f)
  output_file <- file.path(output_dir, paste0(ds, ".h5ad"))
  if (skip_existing(output_file, overwrite)) {
    next
  }

  input_file <- file.path(bulk_dir, f)
  if (!file.exists(input_file)) {
    stop("Bulk file does not exist:\n", input_file)
  }

  message("\n=== ", ds, " ===")
  message("Reading: ", input_file)

  bulk <- readRDS(input_file)

  message("First rownames: ", paste(head(rownames(bulk$bulk_expression_profiles), 5),
                                    collapse = ", "))

  if (identical(ds, "GSE65133")) {
    if (isTRUE(annotate_GSE65133)) {
      message("annotate_GSE65133 = TRUE -> mapping Illumina probe IDs to gene symbols")
      bulk <- map_illumina_probes(bulk)
      message("Rownames after mapping: ",
              paste(head(rownames(bulk$bulk_expression_profiles), 5), collapse = ", "))
    } else {
      message("annotate_GSE65133 = FALSE -> rownames used as stored, no probe mapping")
    }
  }

  export_bulk_h5ad(
    bulk = bulk,
    output_file = output_file,
    label = ds,
    overwrite = overwrite
  )

  rm(bulk)
  gc()
}

message("\nFinished. h5ad files in: ", output_dir)


