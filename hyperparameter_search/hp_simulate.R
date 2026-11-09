hp_load_quasar_simulator <- function(config) {
  if (!exists("quasar_sim_bulk", mode = "function", envir = globalenv())) {
    source(config$quasar_simulator_file, local = globalenv())
  }
  invisible(get("quasar_sim_bulk", envir = globalenv()))
}

hp_simulate_pseudobulks <- function(reference, cell_types, n_pseudobulks, cells_per_pseudobulk,
                                    seed, split_name, use_donors, config) {
  keep <- reference$cell_metadata$cell_type %in% cell_types
  counts <- reference$counts[, keep, drop = FALSE]
  cell_metadata <- reference$cell_metadata[keep, , drop = FALSE]
  stopifnot(identical(colnames(counts), rownames(cell_metadata)))
  donor_column <- if (use_donors && length(unique(cell_metadata$donor_id)) > 1) "donor_id" else NULL

  settings <- config$quasar_simulator_settings
  simulation <- quasar_sim_bulk(
    counts, cell_metadata,
    n_bulk_samples = n_pseudobulks,
    cells_per_bulk = cells_per_pseudobulk,
    mode = "bulk",
    cell_type_column = "cell_type",
    patient_id_column = donor_column,
    select_ct = cell_types,
    dirich_alpha = settings$dirich_alpha,
    seet = seed,
    sparse = settings$sparse,
    sparse_prob = settings$sparse_prob,
    rare = settings$rare,
    return_used_samples = TRUE,
    return_patient_metadata = !is.null(donor_column),
    return_signature_matrix = FALSE,
    verbose = FALSE
  )

  completed <- hp_complete_cell_counts(
    simulation, counts, cell_metadata, cell_types, cells_per_pseudobulk,
    seed + config$seeds$cell_count_completion_offset
  )

  sample_ids <- sprintf("%s_%05d", split_name, seq_len(n_pseudobulks))
  bulk <- completed$bulk_expression_profiles
  colnames(bulk) <- sample_ids
  proportions <- completed$cell_counts / rowSums(completed$cell_counts)
  rownames(proportions) <- sample_ids
  cells_per_sample <- stats::setNames(as.integer(rowSums(completed$cell_counts)), sample_ids)

  sampled_cells <- data.frame(
    sample_id = sample_ids[completed$sampled_sample_index],
    cell_id = colnames(counts)[completed$sampled_cell_index],
    cell_type = cell_metadata$cell_type[completed$sampled_cell_index],
    donor_id = cell_metadata$donor_id[completed$sampled_cell_index],
    added_by_completion = completed$sampled_added,
    stringsAsFactors = FALSE
  )

  pseudobulk <- list(
    bulk_expression_profiles = bulk,
    ground_truth_proportions = proportions,
    cells_per_sample = cells_per_sample
  )
  if (!is.null(simulation$bulk_patient_metadata)) {
    patient_metadata <- simulation$bulk_patient_metadata
    patient_metadata$sample_id <- sample_ids
    pseudobulk$bulk_patient_metadata <- patient_metadata
  }

  list(
    pseudobulk = pseudobulk,
    sampled_cells = sampled_cells,
    simulation_summary = list(
      split = split_name,
      seed = seed,
      completion_seed = seed + config$seeds$cell_count_completion_offset,
      donor_aware_sampling = !is.null(donor_column),
      quasar_cells_before_completion = summary(as.numeric(simulation$cells_per_sample)),
      n_samples_completed = sum(simulation$cells_per_sample < cells_per_pseudobulk),
      n_cells_added_by_completion = sum(completed$sampled_added),
      quasar_timing = simulation$timing
    )
  )
}

hp_complete_cell_counts <- function(simulation, counts, cell_metadata, cell_types,
                                    cells_per_pseudobulk, seed) {
  used <- simulation$used_samples_by_ct
  n_samples <- length(used)
  n_types <- length(cell_types)
  cell_counts <- matrix(
    vapply(used, function(x) as.numeric(lengths(x[cell_types])), numeric(n_types)),
    nrow = n_types
  )
  cell_counts <- t(cell_counts)
  colnames(cell_counts) <- cell_types

  deficit <- cells_per_pseudobulk - as.integer(rowSums(cell_counts))
  if (any(deficit < 0)) stop("QUASAR returned more cells than requested")

  type_pools <- lapply(cell_types, function(ct) which(cell_metadata$cell_type == ct))
  donors <- cell_metadata$donor_id
  sample_donors <- if (!is.null(simulation$bulk_patient_metadata)) {
    simulation$bulk_patient_metadata$patient_id
  } else {
    NULL
  }

  set.seed(seed)
  extra_sample <- integer(sum(deficit))
  extra_cell <- integer(sum(deficit))
  position <- 0L
  for (i in which(deficit > 0)) {
    weights <- cell_counts[i, ]
    if (sum(weights) == 0) weights <- rep(1, n_types)
    chosen_types <- sample.int(n_types, deficit[i], replace = TRUE, prob = weights)
    for (k in chosen_types) {
      pool <- type_pools[[k]]
      if (!is.null(sample_donors)) {
        donor_pool <- pool[donors[pool] == sample_donors[i]]
        if (length(donor_pool)) pool <- donor_pool
      }
      position <- position + 1L
      extra_sample[position] <- i
      extra_cell[position] <- pool[sample.int(length(pool), 1L)]
      cell_counts[i, k] <- cell_counts[i, k] + 1
    }
  }

  bulk <- simulation$bulk_expression_profiles
  if (position > 0) {
    affected <- sort(unique(extra_sample))
    selection <- Matrix::sparseMatrix(
      i = extra_cell,
      j = match(extra_sample, affected),
      x = 1,
      dims = c(ncol(counts), length(affected))
    )
    bulk[, affected] <- bulk[, affected] + as.matrix(counts %*% selection)
  }

  quasar_sample_index <- unlist(lapply(seq_len(n_types), function(k) {
    rep.int(seq_len(n_samples), vapply(used, function(x) length(x[[cell_types[k]]]), integer(1)))
  }), use.names = FALSE)
  quasar_cell_index <- unlist(lapply(seq_len(n_types), function(k) {
    unlist(lapply(used, function(x) x[[cell_types[k]]]), use.names = FALSE)
  }), use.names = FALSE)

  list(
    bulk_expression_profiles = bulk,
    cell_counts = cell_counts,
    sampled_sample_index = c(quasar_sample_index, extra_sample),
    sampled_cell_index = c(quasar_cell_index, extra_cell),
    sampled_added = c(rep(FALSE, length(quasar_cell_index)), rep(TRUE, position))
  )
}
