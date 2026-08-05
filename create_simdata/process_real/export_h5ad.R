rm(list = ls())

library(Seurat)
library(illuminaHumanv4.db)
library(AnnotationDbi)

quasar <- list.files(
  "/home/sergej/Schreibtisch/program/quasar/R/",
  full.names = TRUE)
invisible(lapply(quasar, source))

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

ensure_dir(output_dir)
ensure_dir(pb_out_dir)

if (!file.exists(ref_path)) {
  stop("Reference file does not exist:\n", ref_path)
}

# =====================================================================
# 1) Reference -> pseudo-bulk
# =====================================================================

message("Reading reference: ", ref_path)

healthy_only <- readRDS(ref_path)

healthy_only <- subset(healthy_only, subset = celltype != "Dendritics")
healthy_only$celltype <- droplevels(healthy_only$celltype)


message("Reference: ", nrow(healthy_only), " genes x ", ncol(healthy_only), " cells")
print(table(healthy_only$celltype))
print(table(healthy_only$donor_id))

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

saveRDS(health_bulk, file.path(pb_out_dir, "pbmc_healthy_pb.RDS"))
message("Saved pseudo-bulk RDS: ", file.path(pb_out_dir, "pbmc_healthy_pb.RDS"))

rm(healthy_only); gc()

# =====================================================================
# 2) Shared export helper
# =====================================================================

export_bulk_h5ad <- function(bulk, output_file, label) {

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
    overwrite = TRUE
  )

  message("Exported: ", output_file)
  invisible(dim(bulk_mat))
}

# =====================================================================
# 3) Export the pseudo-bulk
# =====================================================================

message("\n=== pbmc_healthy_pb ===")

export_bulk_h5ad(
  bulk = health_bulk,
  output_file = file.path(output_dir, "pbmc_healthy_pb.h5ad"),
  label = "pbmc_healthy_pb"
)

rm(health_bulk); gc()

# =====================================================================
# 4) Real bulk datasets
# =====================================================================

bulk_files <- c("GSE65133.rds", "GSE107011.rds", "GSE107572.rds", "GSE120502.rds")

missing_files <- bulk_files[!file.exists(file.path(bulk_dir, bulk_files))]

if (length(missing_files) > 0L) {
  stop("The following bulk files do not exist:\n",
       paste(file.path(bulk_dir, missing_files), collapse = "\n"))
}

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

  message("\n=== ", ds, " ===")
  message("Reading: ", file.path(bulk_dir, f))

  bulk <- readRDS(file.path(bulk_dir, f))

  if (identical(ds, "GSE65133")) {
    message("Mapping Illumina probe IDs to gene symbols")
    bulk <- map_illumina_probes(bulk)
  }

  message("First rownames: ", paste(head(rownames(bulk$bulk_expression_profiles), 5),
                                    collapse = ", "))

  export_bulk_h5ad(
    bulk = bulk,
    output_file = file.path(output_dir, paste0(ds, ".h5ad")),
    label = ds
  )

  rm(bulk); gc()
}

message("\nFinished. h5ad files in: ", output_dir)