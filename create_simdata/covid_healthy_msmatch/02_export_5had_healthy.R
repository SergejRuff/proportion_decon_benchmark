rm(list = ls())



# quasar <- list.files(
#   "/home/sergej/Schreibtisch/program/quasar/R/",
#   full.names = TRUE)
# invisible(lapply(quasar, source))


quasar <- list.files("/home/sergej/Schreibtisch/program/quasar/R/", full.names = TRUE)
lapply(quasar, source)

ensure_dir <- function(path) {
  if (!dir.exists(path)) {
    dir.create(path, recursive = TRUE)
    message("Folder created: ", path)
  } else {
    message("Folder already exists: ", path)
  }
}

# healthy_pb_path <- paste0(
#   "/home/sergej/Schreibtisch/program/10_compare_deconvolution_methods/analysis/data_derived/covid_immune_atlas/split/train_healthy_pb.RDS"
# )

# output_dir <- paste0(
#   "/home/sergej/Schreibtisch/program/10_compare_deconvolution_methods/analysis/data_derived/covid_immune_atlas/h5ad_files"
# )

healthy_pb_path <- "/home/sergej/Schreibtisch/program/10_compare_deconvolution_methods/analysis/data_derived/covid_immune_atlas/split/train_healthy_pb.RDS"


output_dir <- 
  "/home/sergej/Schreibtisch/program/10_compare_deconvolution_methods/analysis/data_derived/covid_immune_atlas/split/"

ensure_dir(output_dir)

if (!file.exists(healthy_pb_path)) {
  stop("Input file does not exist:\n", healthy_pb_path)
}

message("Reading: ", healthy_pb_path)

bulk <- readRDS(healthy_pb_path)

if (!"bulk_expression_profiles" %in% names(bulk)) {
  stop("Object in file does not contain 'bulk_expression_profiles': ", healthy_pb_path)
}

if (!"ground_truth_proportions" %in% names(bulk)) {
  stop("Object in file does not contain 'ground_truth_proportions': ", healthy_pb_path)
}

bulk_mat <- bulk$bulk_expression_profiles

if (is.null(colnames(bulk_mat))) {
  stop("Bulk matrix has no sample names: ", healthy_pb_path)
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
      healthy_pb_path,
      "\nExpected rows or columns = ", ncol(bulk_mat),
      ", but got ", nrow(prop_mat), " x ", ncol(prop_mat)
    )
  }
}

if (!is.null(rownames(prop_mat))) {
  if (!all(colnames(bulk_mat) %in% rownames(prop_mat))) {
    stop("Not all bulk sample names are present in ground_truth_proportions rownames: ",
         healthy_pb_path)
  }
  prop_mat <- prop_mat[colnames(bulk_mat), , drop = FALSE]
}

rownames(prop_mat) <- colnames(bulk_mat)

if (is.null(colnames(prop_mat))) {
  colnames(prop_mat) <- paste0("prop_", seq_len(ncol(prop_mat)))
}

output_file <- file.path(output_dir, "train_healthy_pb.h5ad")

message("Bulk matrix: ", nrow(bulk_mat), " genes x ", ncol(bulk_mat), " samples")
message("Proportions: ", nrow(prop_mat), " samples x ", ncol(prop_mat), " cell types")
message("Cell types: ", paste(colnames(prop_mat), collapse = ", "))
message("Adding ground-truth proportions to obs.")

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