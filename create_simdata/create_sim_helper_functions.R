if(.Platform$OS.type == "unix"){
  os_prefix <- "/home/ag_bioinf/"
}else{
  os_prefix <- "G:/tiergenomik/AG_bioinf/"
}


# Source helper functions
quasar <- list.files(paste0(os_prefix,"research/Ruff_Sergej/13_QUASAR/analysis/code/quasar/quasar_workflow/R"), full.names = TRUE)
lapply(quasar, source)

ensure_dir <- function(path) {
  if (!dir.exists(path)) {
    dir.create(path, recursive = TRUE)
    message("Folder created: ", path)
  } else {
    message("Folder already exists: ", path)
  }
}



generate_multiple_pseudobulks <- function(
    output_dir,
    n_runs,
    n_bulk_samples,
    cells_per_bulk,
    expr_var = NULL,
    cell_type_column = "cell_type",
    patient_id_column = NULL,
    seet = 1,
    return_used_samples = FALSE,
    return_patient_metadata = FALSE,
    verbose = FALSE,
    ...
) {

  if (!dir.exists(output_dir)) {
    dir.create(output_dir, recursive = TRUE)
  }

  for (run_idx in seq_len(n_runs)) {
    cat(sprintf("Generating pseudobulk dataset %d of %d...\n", run_idx, n_runs))


    run_seed <- seet + (run_idx - 1) * 1000


    res <- quasar_sim_bulk(
      ...,
      n_bulk_samples = n_bulk_samples,
      cells_per_bulk = cells_per_bulk,
      expr_var = expr_var,
      cell_type_column = cell_type_column,
      patient_id_column = patient_id_column,
      seet = run_seed,
      return_used_samples = return_used_samples,
      return_patient_metadata = return_patient_metadata,
      verbose = verbose
    )


    output_file <- file.path(output_dir, paste0("pseudobulk_run_", run_idx, ".rds"))
    saveRDS(res, output_file)

    if (verbose) {
      cat(sprintf("\nSaved pseudobulk dataset %d to %s\n", run_idx, output_file))
    }
  }

  cat("\n✅ All pseudobulk datasets generated and saved.\n")
}
