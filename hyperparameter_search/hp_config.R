hp_env_value <- function(name, default) {
  value <- Sys.getenv(name, unset = "")
  if (identical(value, "")) default else value
}

hp_build_config <- function() {
  program_root <- "/home/sergej/Schreibtisch/program"
  data_root <- file.path(
    program_root,
    "10_compare_deconvolution_methods/analysis/data_derived/hyperparameter"
  )
  output_root <- hp_env_value("HP_OUTPUT_ROOT", data_root)

  list(
    pipeline_dir = file.path(program_root, "proportion_decon_benchmark/hyperparameter_search"),
    data_root = data_root,
    output_root = output_root,
    quasar_simulator_file = file.path(program_root, "quasar/R/quasar_sim_bulk.R"),
    datasets = "breast",
    n_pseudobulks = as.integer(hp_env_value("HP_N_PSEUDOBULKS", "5000")),
    cells_per_pseudobulk = as.integer(hp_env_value("HP_CELLS_PER_PSEUDOBULK", "100")),
    overwrite = identical(toupper(hp_env_value("HP_OVERWRITE", "FALSE")), "TRUE"),
    splits = c("train", "validation", "test"),
    n_workers = as.integer(hp_env_value("HP_WORKERS", "4")),
    reproducibility_check_size = 100L,
    perturbation_fraction = 0.05,
    perturbation_factors = c(-1, -0.5, 1, 2),
    specific_pool_fraction_per_cell_type = 20 / 1000,
    unspecific_pool_fraction = 120 / 1000,
    candidate_expression_quantile = 0.5,
    min_cells_per_gene = 10L,
    min_genes_per_cell = 200L,
    min_cells_per_donor_type = 10L,
    max_mito_percent = 20,
    singler_reference_cells_per_label = 1000L,
    quasar_simulator_settings = list(
      dirich_alpha = 1,
      sparse = TRUE,
      sparse_prob = 0.5,
      rare = FALSE
    ),
    seeds = list(
      singler_reference = 1101L,
      simulation = list(breast = c(train = 3101L, validation = 3102L, test = 3103L)),
      cell_count_completion_offset = 7919L,
      augmentation = list(breast = c(train = 5101L, validation = 5102L, test = 5103L))
    ),
    breast = list(
      main_cell_types = c("B_cells", "Endothelial", "Myeloid", "Epithelial", "PVL", "T_cells"),
      validation_donors = c("D1", "D3", "D5"),
      wu_label_map = c(
        "B-cells" = "B_cells",
        "Endothelial" = "Endothelial",
        "Myeloid" = "Myeloid",
        "Normal Epithelial" = "Epithelial",
        "PVL" = "PVL",
        "T-cells" = "T_cells"
      ),
      excluded_wu_labels = c("CAFs", "Plasmablasts", "Cancer Epithelial")
    )
  )
}

hp_dataset_dirs <- function(config, dataset) {
  output_base <- file.path(config$output_root, dataset)
  data_base <- file.path(config$data_root, dataset)
  list(
    raw = file.path(data_base, "raw"),
    processed = file.path(data_base, "processed"),
    train = file.path(output_base, "train"),
    validation = file.path(output_base, "validation"),
    test = file.path(output_base, "test"),
    augmented = file.path(output_base, "augmented"),
    signature = file.path(output_base, "signature"),
    metadata = file.path(output_base, "metadata")
  )
}

hp_create_dirs <- function(config) {
  for (dataset in config$datasets) {
    for (path in hp_dataset_dirs(config, dataset)) {
      dir.create(path, recursive = TRUE, showWarnings = FALSE)
    }
  }
  invisible(TRUE)
}

hp_log <- function(...) {
  message(format(Sys.time(), "%H:%M:%S"), " | ", paste0(...))
}
