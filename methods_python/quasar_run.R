rm(list = ls())

library(Seurat)
library(SingleCellExperiment)

quasar_files <- list.files(
  "/mnt/ceph-hdd/cold/nhr_ni_starter_26854/bulk_deconvolution/code/quasar_method/quasar_workflow/R",
  full.names = TRUE
)
lapply(quasar_files, source)

cov_gt <- paste0(
  "/mnt/ceph-hdd/cold/nhr_ni_starter_26854/",
  "bulk_deconvolution/data/data_derived/covid_immune_atlas/train_test_data/test"
)

cov_train <- paste0(
  "/mnt/ceph-hdd/cold/nhr_ni_starter_26854/",
  "bulk_deconvolution/data/data_derived/covid_immune_atlas/train_test_data/train_bulk.rds"
)

out_dir <- paste0(
  "/mnt/ceph-hdd/cold/nhr_ni_starter_26854/",
  "bulk_deconvolution/output/quasar_covid"
)

if (!dir.exists(out_dir)) {
  dir.create(out_dir, recursive = TRUE)
}

sc_d <- readRDS(cov_train)

test_files <- list.files(cov_gt, full.names = TRUE)
test_files <- sort(test_files)

for (i in seq_along(test_files)) {
  input_file <- test_files[[i]]

  message("Running Quasar on: ", input_file)

  bulk <- readRDS(input_file)

  test_d <- quasar(
    bulk = bulk$bulk_expression_profiles,
    ref = sc_d,
    top_perc = 0.9,
    dtd_iterations = 30
  )

  run_id <- tools::file_path_sans_ext(basename(input_file))

  save_file <- file.path(
    out_dir,
    paste0(run_id, "_quasar_prediction.rds")
  )

  saveRDS(test_d, save_file)

  message("Saved: ", save_file)
}