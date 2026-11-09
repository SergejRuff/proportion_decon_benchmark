hp_check <- function(name, passed, detail = "") {
  data.frame(check = name, passed = isTRUE(passed), detail = as.character(detail), stringsAsFactors = FALSE)
}

hp_column_fingerprints <- function(bulk, seed = 1L) {
  set.seed(seed)
  projection <- stats::rnorm(nrow(bulk))
  round(as.vector(crossprod(bulk, projection)), 6)
}

hp_validate_dataset <- function(config, dataset, references, signature, main_cell_types, hidden_cell_types) {
  checks <- list()
  report <- list()
  n_expected <- config$n_pseudobulks
  cells_expected <- config$cells_per_pseudobulk
  fingerprints <- list()
  sampled_cell_sets <- list()
  genes <- rownames(references$train$counts)

  for (split_name in config$splits) {
    files <- hp_output_files(config, dataset, split_name)
    original <- readRDS(files$bulk)
    proportions_file <- readRDS(files$proportions)
    augmented <- readRDS(files$augmented)
    selection <- readRDS(files$perturbed_genes)
    sampled_cells <- readRDS(files$sampled_cells)
    statistics <- readRDS(files$augmentation_statistics)

    bulk <- original$bulk_expression_profiles
    proportions <- original$ground_truth_proportions
    augmented_bulk <- augmented$bulk_expression_profiles
    prefix <- paste0(dataset, " ", split_name, ": ")
    sizes <- hp_perturbation_sizes(nrow(bulk), config)
    cells_per_sample_table <- table(factor(sampled_cells$sample_id, levels = colnames(bulk)))
    unperturbed_rows <- setdiff(rownames(bulk), selection$gene)
    reference <- references[[split_name]]
    true_types <- reference$cell_metadata[sampled_cells$cell_id, "cell_type"]
    observed_type_counts <- as.matrix(table(
      factor(sampled_cells$sample_id, levels = colnames(bulk)),
      factor(true_types, levels = colnames(proportions))
    ))
    claimed_type_counts <- round(proportions * cells_expected)
    rebuild_selection <- Matrix::sparseMatrix(
      i = match(sampled_cells$cell_id, colnames(reference$counts)),
      j = match(sampled_cells$sample_id, colnames(bulk)),
      x = 1,
      dims = c(ncol(reference$counts), ncol(bulk))
    )
    rebuilt_bulk <- as.matrix(reference$counts[rownames(bulk), , drop = FALSE] %*% rebuild_selection)
    n_mislabelled_samples <- sum(rowSums(abs(observed_type_counts - claimed_type_counts)) > 0)
    max_rebuild_difference <- max(abs(rebuilt_bulk - bulk))
    rm(rebuild_selection, rebuilt_bulk)

    checks[[length(checks) + 1]] <- rbind(
      hp_check(paste0(prefix, "number of pseudobulks"), ncol(bulk) == n_expected && nrow(proportions) == n_expected,
               ncol(bulk)),
      hp_check(paste0(prefix, "cells per pseudobulk (stored counts)"),
               all(original$cells_per_sample == cells_expected), paste(range(original$cells_per_sample), collapse = "-")),
      hp_check(paste0(prefix, "cells per pseudobulk (sampled-cell log)"),
               all(cells_per_sample_table == cells_expected), paste(range(cells_per_sample_table), collapse = "-")),
      hp_check(paste0(prefix, "proportions equal sampled cell fractions"),
               max(abs(proportions * cells_expected - round(proportions * cells_expected))) < 1e-8, ""),
      hp_check(paste0(prefix, "true cell types of sampled cells match ground truth"),
               n_mislabelled_samples == 0, paste(n_mislabelled_samples, "samples differ")),
      hp_check(paste0(prefix, "bulk equals summed counts of the logged cells"),
               max_rebuild_difference == 0, max_rebuild_difference),
      hp_check(paste0(prefix, "sample identifiers match (bulk, proportions, augmented)"),
               identical(colnames(bulk), rownames(proportions)) &&
                 identical(colnames(augmented_bulk), colnames(bulk)) &&
                 identical(rownames(augmented$ground_truth_proportions), rownames(proportions)) &&
                 identical(proportions_file, proportions), ""),
      hp_check(paste0(prefix, "proportions nonnegative"), all(proportions >= 0), min(proportions)),
      hp_check(paste0(prefix, "proportions sum to one"), max(abs(rowSums(proportions) - 1)) < 1e-12,
               max(abs(rowSums(proportions) - 1))),
      hp_check(paste0(prefix, "proportion columns"),
               all(colnames(proportions) %in% c(main_cell_types, hidden_cell_types)) &&
                 all(main_cell_types %in% colnames(proportions)), paste(colnames(proportions), collapse = ",")),
      hp_check(paste0(prefix, "identical genes original vs augmented"),
               identical(rownames(bulk), rownames(augmented_bulk)) && identical(rownames(bulk), genes), nrow(bulk)),
      hp_check(paste0(prefix, "perturbed genes = round(5% of genes)"),
               nrow(selection) == sizes$n_perturbed && !anyDuplicated(selection$gene) &&
                 all(selection$gene %in% rownames(bulk)),
               sprintf("%d of %d (%.3f%%)", nrow(selection), nrow(bulk), 100 * nrow(selection) / nrow(bulk))),
      hp_check(paste0(prefix, "equal allocation specific / low-specificity"),
               sum(selection$category == "cell_type_specific") == sizes$n_specific &&
                 sum(selection$category == "low_specificity") == sizes$n_unspecific,
               paste(sizes$n_specific, sizes$n_unspecific, sep = "/")),
      hp_check(paste0(prefix, "ground truth unchanged by augmentation"),
               identical(augmented$ground_truth_proportions, proportions) &&
                 identical(augmented$cells_per_sample, original$cells_per_sample), ""),
      hp_check(paste0(prefix, "augmented values nonnegative"), min(augmented_bulk) >= 0, min(augmented_bulk)),
      hp_check(paste0(prefix, "non-selected genes unchanged"),
               identical(bulk[unperturbed_rows, ], augmented_bulk[unperturbed_rows, ]), length(unperturbed_rows)),
      hp_check(paste0(prefix, "no duplicated pseudobulks within split"),
               !anyDuplicated(hp_column_fingerprints(bulk)), "")
    )

    recomputed_selection <- hp_select_perturbed_genes(signature, config, attr(selection, "seed"))
    recomputed_augmentation <- hp_apply_perturbation(original, recomputed_selection, signature, cells_expected)
    checks[[length(checks) + 1]] <- rbind(
      hp_check(paste0(prefix, "gene selection reproducible"),
               identical(recomputed_selection$gene, selection$gene) &&
                 identical(recomputed_selection$perturbation_factor, selection$perturbation_factor), ""),
      hp_check(paste0(prefix, "augmentation reproducible"),
               identical(recomputed_augmentation$augmented$bulk_expression_profiles, augmented_bulk), "")
    )

    fingerprints[[split_name]] <- hp_column_fingerprints(bulk)
    sampled_cell_sets[[split_name]] <- unique(sampled_cells$cell_id)
    report[[split_name]] <- list(
      n_pseudobulks = ncol(bulk),
      n_genes = nrow(bulk),
      cells_per_pseudobulk = unique(as.integer(original$cells_per_sample)),
      n_cell_types = ncol(proportions),
      cell_types = colnames(proportions),
      mean_proportions = colMeans(proportions),
      n_donors_in_reference = length(unique(references[[split_name]]$cell_metadata$donor_id)),
      donors_in_reference = sort(unique(references[[split_name]]$cell_metadata$donor_id)),
      n_reference_cells = ncol(references[[split_name]]$counts),
      n_unique_cells_sampled = length(sampled_cell_sets[[split_name]]),
      n_perturbed_genes = nrow(selection),
      percent_genes_perturbed = 100 * nrow(selection) / nrow(bulk),
      n_genes_changed = statistics$n_genes_changed,
      n_entries_clipped_to_zero = statistics$n_entries_clipped_to_zero,
      absolute_change_quantiles = statistics$absolute_change_quantiles,
      relative_change_quantiles = statistics$relative_change_quantiles,
      log2_fold_change_of_mean_by_factor = statistics$log2_fold_change_of_mean_by_factor
    )
    rm(original, augmented, bulk, augmented_bulk, recomputed_augmentation)
    gc(verbose = FALSE)
  }

  split_pairs <- utils::combn(config$splits, 2, simplify = FALSE)
  for (pair in split_pairs) {
    shared_cells <- intersect(sampled_cell_sets[[pair[1]]], sampled_cell_sets[[pair[2]]])
    shared_donors <- intersect(
      unique(references[[pair[1]]]$cell_metadata$donor_id),
      unique(references[[pair[2]]]$cell_metadata$donor_id)
    )
    shared_reference_cells <- intersect(colnames(references[[pair[1]]]$counts), colnames(references[[pair[2]]]$counts))
    checks[[length(checks) + 1]] <- rbind(
      hp_check(paste0(dataset, " ", pair[1], " vs ", pair[2], ": cell-disjoint"),
               length(shared_cells) == 0 && length(shared_reference_cells) == 0, length(shared_cells)),
      hp_check(paste0(dataset, " ", pair[1], " vs ", pair[2], ": no shared pseudobulk profiles"),
               !length(intersect(fingerprints[[pair[1]]], fingerprints[[pair[2]]])), ""),
      hp_check(paste0(dataset, " ", pair[1], " vs ", pair[2], ": donor-disjoint (informational)"),
               TRUE, if (length(shared_donors)) paste("shared donors:", paste(shared_donors, collapse = ",")) else "disjoint")
    )
  }

  checks[[length(checks) + 1]] <- rbind(
    hp_check(paste0(dataset, ": signature genes match pseudobulk genes"), identical(rownames(signature), genes), nrow(signature)),
    hp_check(paste0(dataset, ": signature cell types are the main cell types"),
             identical(colnames(signature), main_cell_types), paste(colnames(signature), collapse = ",")),
    hp_check(paste0(dataset, ": signature built only from training cells"),
             identical(sum(attr(signature, "cells_per_type")),
                       sum(references$train$cell_metadata$cell_type %in% main_cell_types)), "")
  )

  reproducibility_n <- config$reproducibility_check_size
  seed <- config$seeds$simulation[[dataset]][["validation"]]
  hidden_validation <- intersect(hidden_cell_types, unique(references$validation$cell_metadata$cell_type))
  first <- hp_simulate_pseudobulks(references$validation, c(main_cell_types, hidden_validation),
                                   reproducibility_n, cells_expected, seed, "validation", TRUE, config)
  second <- hp_simulate_pseudobulks(references$validation, c(main_cell_types, hidden_validation),
                                    reproducibility_n, cells_expected, seed, "validation", TRUE, config)
  checks[[length(checks) + 1]] <- hp_check(
    paste0(dataset, ": simulation reproducible with identical seed (", reproducibility_n, " pseudobulks)"),
    identical(first$pseudobulk, second$pseudobulk) && identical(first$sampled_cells, second$sampled_cells), ""
  )

  list(checks = do.call(rbind, checks), report = report)
}
