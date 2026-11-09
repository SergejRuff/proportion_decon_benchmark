hp_perturbation_sizes <- function(n_genes, config) {
  n_perturbed <- as.integer(round(config$perturbation_fraction * n_genes))
  n_specific <- as.integer(ceiling(n_perturbed / 2))
  list(
    n_genes = n_genes,
    n_perturbed = n_perturbed,
    n_specific = n_specific,
    n_unspecific = n_perturbed - n_specific,
    specific_pool_per_cell_type = as.integer(max(1, round(config$specific_pool_fraction_per_cell_type * n_genes))),
    unspecific_pool = as.integer(max(1, round(config$unspecific_pool_fraction * n_genes)))
  )
}

hp_select_perturbed_genes <- function(signature, config, seed) {
  gene_names <- rownames(signature)
  cell_types <- colnames(signature)
  n_genes <- nrow(signature)
  n_types <- ncol(signature)
  sizes <- hp_perturbation_sizes(n_genes, config)

  mean_expression <- rowMeans(signature)
  expression_threshold <- stats::quantile(mean_expression, config$candidate_expression_quantile, names = FALSE)
  eligible <- mean_expression > 0 & mean_expression >= expression_threshold

  specificity <- signature / ifelse(mean_expression > 0, mean_expression, NA_real_)
  assigned_type <- max.col(replace(specificity, is.na(specificity), -Inf), ties.method = "first")
  max_specificity <- specificity[cbind(seq_len(n_genes), assigned_type)]
  variance <- rowSums((signature - mean_expression)^2) / (n_types - 1)
  dispersion <- variance / ifelse(mean_expression > 0, mean_expression, NA_real_)

  specific_pool <- unlist(lapply(seq_len(n_types), function(k) {
    candidates <- which(eligible & assigned_type == k)
    candidates <- candidates[order(-max_specificity[candidates], gene_names[candidates])]
    utils::head(candidates, sizes$specific_pool_per_cell_type)
  }), use.names = FALSE)
  unspecific_candidates <- setdiff(which(eligible), specific_pool)
  unspecific_candidates <- unspecific_candidates[
    order(dispersion[unspecific_candidates], gene_names[unspecific_candidates])
  ]
  unspecific_pool <- utils::head(unspecific_candidates, sizes$unspecific_pool)

  if (length(specific_pool) < sizes$n_specific) stop("Specific candidate pool smaller than required selection")
  if (length(unspecific_pool) < sizes$n_unspecific) stop("Unspecific candidate pool smaller than required selection")

  set.seed(seed)
  specific_selected <- specific_pool[sample.int(length(specific_pool), sizes$n_specific)]
  unspecific_selected <- unspecific_pool[sample.int(length(unspecific_pool), sizes$n_unspecific)]
  unspecific_targets <- sample.int(n_types, sizes$n_unspecific, replace = TRUE)
  selected <- c(specific_selected, unspecific_selected)
  factors <- sample(config$perturbation_factors, length(selected), replace = TRUE)

  selection <- data.frame(
    gene = gene_names[selected],
    category = rep(c("cell_type_specific", "low_specificity"), c(sizes$n_specific, sizes$n_unspecific)),
    target_cell_type = cell_types[c(assigned_type[specific_selected], unspecific_targets)],
    perturbation_factor = factors,
    signature_value = signature[cbind(selected, c(assigned_type[specific_selected], unspecific_targets))],
    mean_signature_expression = mean_expression[selected],
    max_specificity_ratio = max_specificity[selected],
    dispersion_index = dispersion[selected],
    stringsAsFactors = FALSE
  )
  attr(selection, "sizes") <- sizes
  attr(selection, "seed") <- seed
  attr(selection, "pool_sizes") <- c(
    specific_pool = length(specific_pool),
    unspecific_pool = length(unspecific_pool),
    eligible_genes = sum(eligible)
  )
  attr(selection, "expression_threshold") <- expression_threshold
  selection
}

hp_apply_perturbation <- function(pseudobulk, selection, signature, cells_per_pseudobulk) {
  bulk <- pseudobulk$bulk_expression_profiles
  proportions <- pseudobulk$ground_truth_proportions
  stopifnot(identical(colnames(bulk), rownames(proportions)))
  stopifnot(identical(rownames(bulk), rownames(signature)))
  gene_index <- match(selection$gene, rownames(bulk))
  if (anyNA(gene_index)) stop("Selected genes missing from bulk matrix")
  target_index <- match(selection$target_cell_type, colnames(proportions))
  if (anyNA(target_index)) stop("Target cell types missing from proportions")

  scale <- selection$perturbation_factor * cells_per_pseudobulk *
    signature[cbind(match(selection$gene, rownames(signature)), match(selection$target_cell_type, colnames(signature)))]
  added <- scale * t(proportions[, target_index, drop = FALSE])
  original_rows <- bulk[gene_index, , drop = FALSE]
  unclipped <- original_rows + added
  perturbed_rows <- pmax(unclipped, 0)

  augmented_bulk <- bulk
  augmented_bulk[gene_index, ] <- perturbed_rows
  realised_change <- perturbed_rows - original_rows

  augmented <- pseudobulk
  augmented$bulk_expression_profiles <- augmented_bulk

  changed_per_gene <- rowSums(realised_change != 0)
  relative_change <- realised_change / pmax(original_rows, 1)
  log2_fold_change_of_mean <- log2((rowMeans(perturbed_rows) + 1) / (rowMeans(original_rows) + 1))
  statistics <- list(
    n_genes_selected = length(gene_index),
    n_genes_changed = sum(changed_per_gene > 0),
    n_genes_unchanged_zero_contribution = sum(changed_per_gene == 0),
    n_entries_clipped_to_zero = sum(unclipped < 0),
    fraction_entries_changed = mean(realised_change != 0),
    absolute_change_quantiles = stats::quantile(abs(realised_change), c(0, 0.25, 0.5, 0.75, 0.95, 1)),
    relative_change_quantiles = stats::quantile(relative_change, c(0, 0.05, 0.25, 0.5, 0.75, 0.95, 1)),
    log2_fold_change_of_mean_by_factor = tapply(
      log2_fold_change_of_mean, selection$perturbation_factor,
      function(x) stats::quantile(x, c(0, 0.5, 1))
    ),
    per_gene = data.frame(
      gene = selection$gene,
      perturbation_factor = selection$perturbation_factor,
      target_cell_type = selection$target_cell_type,
      n_samples_changed = changed_per_gene,
      mean_original = rowMeans(original_rows),
      mean_augmented = rowMeans(perturbed_rows),
      log2_fold_change_of_mean = log2_fold_change_of_mean,
      stringsAsFactors = FALSE
    )
  )
  list(augmented = augmented, statistics = statistics)
}
