hp_save_rds <- function(object, path, overwrite = FALSE) {
  if (file.exists(path) && !overwrite) {
    hp_log("Keeping existing ", path)
    return(invisible(FALSE))
  }
  dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
  temporary <- paste0(path, ".tmp")
  saveRDS(object, temporary)
  if (!file.rename(temporary, path)) stop("Could not move ", temporary, " to ", path)
  hp_log("Saved ", path)
  invisible(TRUE)
}

hp_output_files <- function(config, dataset, split_name) {
  dirs <- hp_dataset_dirs(config, dataset)
  list(
    bulk = file.path(dirs[[split_name]], paste0(split_name, "_bulk.rds")),
    proportions = file.path(dirs[[split_name]], paste0(split_name, "_proportions.rds")),
    sampled_cells = file.path(dirs$metadata, paste0(split_name, "_sampled_cells.rds")),
    simulation_summary = file.path(dirs$metadata, paste0(split_name, "_simulation_summary.rds")),
    augmented = file.path(dirs$augmented, paste0(split_name, "_bulk_augmented.rds")),
    perturbed_genes = file.path(dirs$augmented, paste0(split_name, "_perturbed_genes.rds")),
    augmentation_statistics = file.path(dirs$augmented, paste0(split_name, "_augmentation_statistics.rds"))
  )
}

hp_file_record <- function(path) {
  if (!file.exists(path)) return(list(path = path, exists = FALSE))
  object <- readRDS(path)
  dimensions <- if (is.list(object) && !is.data.frame(object) && "bulk_expression_profiles" %in% names(object)) {
    list(
      bulk_expression_profiles = dim(object$bulk_expression_profiles),
      ground_truth_proportions = dim(object$ground_truth_proportions)
    )
  } else if (is.list(object) && !is.data.frame(object) && "counts" %in% names(object)) {
    list(counts = dim(object$counts), cell_metadata = dim(object$cell_metadata))
  } else if (!is.null(dim(object))) {
    dim(object)
  } else {
    length(object)
  }
  list(path = path, exists = TRUE, bytes = file.size(path), dimensions = dimensions)
}

hp_write_manifest <- function(config, dataset_metadata) {
  manifest <- list(
    created = format(Sys.time(), "%Y-%m-%d %H:%M:%S %Z"),
    pipeline_dir = config$pipeline_dir,
    quasar_simulator = config$quasar_simulator_file,
    n_pseudobulks_per_split = config$n_pseudobulks,
    cells_per_pseudobulk = config$cells_per_pseudobulk,
    perturbation = list(
      fraction_of_genes = config$perturbation_fraction,
      factors = config$perturbation_factors,
      specific_pool_fraction_per_cell_type = config$specific_pool_fraction_per_cell_type,
      unspecific_pool_fraction = config$unspecific_pool_fraction,
      candidate_expression_quantile = config$candidate_expression_quantile
    ),
    sources = lapply(hp_download_sources(), function(s) s[c("source_id", "dataset", "role", "accession", "url", "file")]),
    datasets = dataset_metadata
  )
  path <- file.path(config$output_root, "manifest.json")
  jsonlite::write_json(manifest, path, auto_unbox = TRUE, pretty = TRUE, digits = NA, null = "null")
  hp_log("Wrote manifest ", path)
  invisible(path)
}
