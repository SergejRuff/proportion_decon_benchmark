rm(list=ls())

# if(.Platform$OS.type == "unix"){
#   os_prefix <- "/home/ag_bioinf/"
# }else{
#   os_prefix <- "G:/tiergenomik/AG_bioinf/"
# }


# # Source helper functions
# quasar <- list.files(paste0(os_prefix,"research/Ruff_Sergej/13_QUASAR/analysis/code/quasar/quasar_workflow/R"), full.names = TRUE)
# lapply(quasar, source)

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


# test_bulk_path <- paste0(os_prefix,"research/Ruff_Sergej/10_compare_deconvolution_methods/analysis/data_derived/covid_immune_atlas/pseudo_bulk_all")
# all_test_files <- list.files(test_bulk_path, full.names = TRUE)
# train_bulk_path <- paste0(os_prefix,"research/Ruff_Sergej/10_compare_deconvolution_methods/analysis/data_derived/covid_immune_atlas/pseudo_bulk_train/train_bulk.rds")

# output_dir <- paste0(
#   os_prefix,
#   "research/Ruff_Sergej/10_compare_deconvolution_methods/",
#   "analysis/data_derived/covid_immune_atlas/h5ad_files"
# )

test_bulk_path <- "/home/sergej/Schreibtisch/program/10_compare_deconvolution_methods/analysis/data_derived/covid_immune_atlas/pseudo_bulk_all"
all_test_files <- list.files(test_bulk_path, full.names = TRUE)
train_bulk_path <- "/home/sergej/Schreibtisch/program/10_compare_deconvolution_methods/analysis/data_derived/covid_immune_atlas/split/filtered/pseudo_bulk_train/train_bulk.rds"

output_dir <- "/home/sergej/Schreibtisch/program/10_compare_deconvolution_methods/analysis/data_derived/covid_immune_atlas/split/filtered/h5ad"


ensure_dir(output_dir)

all_files <- c(all_test_files,train_bulk_path)

missing_files <- all_files[!file.exists(all_files)]

if (length(missing_files) > 0L) {
  stop(
    "The following input files do not exist:\n",
    paste(missing_files, collapse = "\n")
  )
}

# Export each RDS file as an H5AD file
# for (input_file in all_files) {

#   message("Reading: ", input_file)

#   bulk <- readRDS(input_file)

#   if (!"bulk_expression_profiles" %in% names(bulk)) {
#     stop(
#       "Object in file does not contain 'bulk_expression_profiles': ",
#       input_file
#     )
#   }

#   bulk_mat <- bulk$bulk_expression_profiles

#   if (is.null(colnames(bulk_mat))) {
#     stop("Bulk matrix has no sample names: ", input_file)
#   }

#   bulk_obs <- data.frame(
#     sample = colnames(bulk_mat),
#     row.names = colnames(bulk_mat),
#     check.names = FALSE
#   )

#   # Keep the original filename, replacing only .rds with .h5ad
#   output_filename <- paste0(
#     tools::file_path_sans_ext(basename(input_file)),
#     ".h5ad"
#   )

#   output_file <- file.path(output_dir, output_filename)

#   quasar_h5adexporter(
#     object = bulk_mat,
#     filename = output_file,
#     obs = bulk_obs,
#     bulk_orientation = "genes_x_samples",
#     overwrite = TRUE
#   )

#   message("Exported: ", output_file)
# }


# Export each RDS file as an H5AD file
for (input_file in all_files) {

  message("Reading: ", input_file)

  bulk <- readRDS(input_file)

  if (!"bulk_expression_profiles" %in% names(bulk)) {
    stop(
      "Object in file does not contain 'bulk_expression_profiles': ",
      input_file
    )
  }

  bulk_mat <- bulk$bulk_expression_profiles

  if (is.null(colnames(bulk_mat))) {
    stop("Bulk matrix has no sample names: ", input_file)
  }

  bulk_obs <- data.frame(
    sample = colnames(bulk_mat),
    row.names = colnames(bulk_mat),
    check.names = FALSE
  )

  output_filename <- paste0(
    tools::file_path_sans_ext(basename(input_file)),
    ".h5ad"
  )

  output_file <- file.path(output_dir, output_filename)

  # Add proportions only to train_bulk.h5ad
  prop_mat <- NULL

  if (normalizePath(input_file) == normalizePath(train_bulk_path)) {

    if (!"ground_truth_proportions" %in% names(bulk)) {
      stop(
        "Training file does not contain 'ground_truth_proportions': ",
        input_file
      )
    }

    prop_mat <- as.matrix(bulk$ground_truth_proportions)

    if (nrow(prop_mat) != ncol(bulk_mat)) {
      if (ncol(prop_mat) == ncol(bulk_mat)) {
        prop_mat <- t(prop_mat)
      } else {
        stop(
          "ground_truth_proportions dimensions do not match bulk samples in: ",
          input_file,
          "\nExpected rows or columns = ",
          ncol(bulk_mat),
          ", but got ",
          nrow(prop_mat),
          " x ",
          ncol(prop_mat)
        )
      }
    }

    if (!is.null(rownames(prop_mat))) {
      if (!all(colnames(bulk_mat) %in% rownames(prop_mat))) {
        stop(
          "Not all bulk sample names are present in ground_truth_proportions rownames: ",
          input_file
        )
      }

      prop_mat <- prop_mat[colnames(bulk_mat), , drop = FALSE]
    }

    rownames(prop_mat) <- colnames(bulk_mat)

    if (is.null(colnames(prop_mat))) {
      colnames(prop_mat) <- paste0("prop_", seq_len(ncol(prop_mat)))
    }

    message("Adding ground-truth proportions to obs for training file.")
  }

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
}

message(
  "Finished exporting ",
  length(all_files),
  " files to: ",
  output_dir
)