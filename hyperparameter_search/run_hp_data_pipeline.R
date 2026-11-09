options(stringsAsFactors = FALSE, warn = 1)

suppressPackageStartupMessages({
  library(Matrix)
})

pipeline_dir <- "/home/sergej/Schreibtisch/program/proportion_decon_benchmark/hyperparameter_search"
for (module in c("hp_config.R", "hp_download.R", "hp_sc_preprocess.R", "hp_breast_prepare.R",
                 "hp_simulate.R", "hp_signature.R", "hp_augment.R", "hp_save.R", "hp_validate.R")) {
  source(file.path(pipeline_dir, module))
}

hp_breast_design <- function(config) {
  main <- config$breast$main_cell_types
  list(
    main_cell_types = main,
    split_cell_types = list(train = main, validation = main, test = main),
    hidden_cell_types = character(0),
    use_donors = TRUE,
    split_strategy = "donor-disjoint healthy train/validation (GSE164898), independent breast cancer test (GSE176078); six main cell types only, no hidden populations",
    split_origin = c(
      train = paste0("GSE164898 healthy breast, donors other than ",
                     paste(config$breast$validation_donors, collapse = ", "), "; six main cell types"),
      validation = paste0("GSE164898 healthy breast, donors ",
                          paste(config$breast$validation_donors, collapse = ", "), "; six main cell types"),
      test = "GSE176078 breast cancer (26 tumours); six main cell types (cancer epithelial, CAFs, plasmablasts excluded)"
    )
  )
}

hp_run_split <- function(config, dataset, split_name, reference, design, signature) {
  files <- hp_output_files(config, dataset, split_name)
  cell_types <- design$split_cell_types[[split_name]]
  simulation_outputs <- c(files$bulk, files$proportions, files$sampled_cells, files$simulation_summary)

  if (all(file.exists(simulation_outputs)) && !config$overwrite) {
    hp_log(dataset, " ", split_name, ": loading existing pseudobulks")
    pseudobulk <- readRDS(files$bulk)
  } else {
    hp_log(dataset, " ", split_name, ": simulating ", config$n_pseudobulks, " pseudobulks x ",
           config$cells_per_pseudobulk, " cells (", paste(cell_types, collapse = ", "), ")")
    simulated <- hp_simulate_pseudobulks(
      reference, cell_types, config$n_pseudobulks, config$cells_per_pseudobulk,
      config$seeds$simulation[[dataset]][[split_name]], split_name, design$use_donors, config
    )
    pseudobulk <- simulated$pseudobulk
    hp_save_rds(pseudobulk, files$bulk, TRUE)
    hp_save_rds(pseudobulk$ground_truth_proportions, files$proportions, TRUE)
    hp_save_rds(simulated$sampled_cells, files$sampled_cells, TRUE)
    hp_save_rds(simulated$simulation_summary, files$simulation_summary, TRUE)
    rm(simulated)
  }

  if (file.exists(files$perturbed_genes) && !config$overwrite) {
    selection <- readRDS(files$perturbed_genes)
  } else {
    selection <- hp_select_perturbed_genes(signature, config, config$seeds$augmentation[[dataset]][[split_name]])
    hp_save_rds(selection, files$perturbed_genes, TRUE)
  }

  if (!all(file.exists(c(files$augmented, files$augmentation_statistics))) || config$overwrite) {
    hp_log(dataset, " ", split_name, ": applying cell-type-specific perturbation to ", nrow(selection), " genes")
    augmentation <- hp_apply_perturbation(pseudobulk, selection, signature, config$cells_per_pseudobulk)
    hp_save_rds(augmentation$augmented, files$augmented, TRUE)
    hp_save_rds(augmentation$statistics, files$augmentation_statistics, TRUE)
    rm(augmentation)
  }
  rm(pseudobulk)
  gc(verbose = FALSE)
  invisible(files)
}

hp_run_breast <- function(config) {
  dataset <- "breast"
  hp_log("===== ", dataset, " =====")
  dirs <- hp_dataset_dirs(config, dataset)
  design <- hp_breast_design(config)
  references <- hp_prepare_breast_references(config)

  signature_file <- file.path(dirs$signature, "signature_matrix.rds")
  if (file.exists(signature_file) && !config$overwrite) {
    signature <- readRDS(signature_file)
  } else {
    signature <- hp_build_signature_matrix(references$train, design$main_cell_types)
    hp_save_rds(signature, signature_file, TRUE)
  }

  for (split_name in config$splits) {
    hp_run_split(config, dataset, split_name, references[[split_name]], design, signature)
  }

  hp_log(dataset, ": validating outputs")
  validation <- hp_validate_dataset(config, dataset, references, signature,
                                    design$main_cell_types, design$hidden_cell_types)
  hp_save_rds(validation, file.path(dirs$metadata, "validation_report.rds"), TRUE)
  failed <- validation$checks[!validation$checks$passed, ]
  hp_log(dataset, ": ", sum(validation$checks$passed), " of ", nrow(validation$checks), " checks passed")
  if (nrow(failed)) print(failed)

  split_files <- lapply(stats::setNames(config$splits, config$splits), function(s) hp_output_files(config, dataset, s))
  metadata <- list(
    dataset = dataset,
    created = format(Sys.time(), "%Y-%m-%d %H:%M:%S %Z"),
    sources = hp_download_sources(),
    split_strategy = design$split_strategy,
    split_origin = design$split_origin,
    main_cell_types = design$main_cell_types,
    split_cell_types = design$split_cell_types,
    hidden_cell_types = design$hidden_cell_types,
    n_pseudobulks_per_split = config$n_pseudobulks,
    cells_per_pseudobulk = config$cells_per_pseudobulk,
    n_genes = nrow(signature),
    expression_scale = "pseudobulk = sum of raw UMI counts of the sampled cells (quasar_sim_bulk); signature = mean raw UMI counts per cell",
    quasar_simulator_file = config$quasar_simulator_file,
    quasar_simulator_settings = config$quasar_simulator_settings,
    label_transfer = list(
      method = "SingleR (de.method = classic) with GSE176078 non-cancer cells as reference; pruned labels removed",
      reference_cells_per_label = config$singler_reference_cells_per_label,
      label_map = config$breast$wu_label_map
    ),
    seeds = list(
      simulation = config$seeds$simulation[[dataset]],
      cell_count_completion = config$seeds$simulation[[dataset]] + config$seeds$cell_count_completion_offset,
      augmentation = config$seeds$augmentation[[dataset]],
      singler_reference = config$seeds$singler_reference
    ),
    perturbation = list(
      formula = "Y'[g,i] = max(0, Y[g,i] + a_g * cells_per_pseudobulk * X[g,k_g] * C[k_g,i])",
      factors = config$perturbation_factors,
      sizes = hp_perturbation_sizes(nrow(signature), config),
      selected_genes = lapply(split_files, function(f) readRDS(f$perturbed_genes))
    ),
    reference_summary = lapply(references, function(r) list(
      n_cells = ncol(r$counts),
      n_genes = nrow(r$counts),
      cells_per_type = table(r$cell_metadata$cell_type),
      donors = table(r$cell_metadata$donor_id)
    )),
    simulation_summaries = lapply(split_files, function(f) readRDS(f$simulation_summary)),
    validation = validation,
    files = list(
      single_cell_references = as.list(hp_reference_files(config, dataset)),
      signature_matrix = signature_file,
      splits = split_files
    )
  )
  hp_save_rds(metadata, file.path(dirs$metadata, "metadata.rds"), TRUE)

  manifest_entry <- metadata[c("dataset", "split_strategy", "split_origin", "main_cell_types",
                               "split_cell_types", "n_genes", "expression_scale", "seeds", "label_transfer")]
  manifest_entry$perturbation <- list(formula = metadata$perturbation$formula, sizes = metadata$perturbation$sizes)
  manifest_entry$files <- c(
    lapply(as.list(hp_reference_files(config, dataset)), hp_file_record),
    list(signature_matrix = hp_file_record(signature_file)),
    unlist(lapply(split_files, function(f) lapply(f[c("bulk", "proportions", "augmented")], hp_file_record)), recursive = FALSE)
  )
  manifest_entry$validation_passed <- all(validation$checks$passed)
  manifest_entry
}

main <- function() {
  config <- hp_build_config()
  hp_log("Output root: ", config$output_root, " | pseudobulks per split: ", config$n_pseudobulks,
         " | cells per pseudobulk: ", config$cells_per_pseudobulk)
  hp_create_dirs(config)
  hp_download_all(config)
  hp_load_quasar_simulator(config)
  hp_write_manifest(config, list(breast = hp_run_breast(config)))
  hp_log("Pipeline finished")
}

main()
