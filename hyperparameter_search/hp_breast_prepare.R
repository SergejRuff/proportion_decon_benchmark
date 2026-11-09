hp_prepare_breast_references <- function(config) {
  dirs <- hp_dataset_dirs(config, "breast")
  reference_files <- hp_reference_files(config, "breast")
  label_file <- file.path(dirs$processed, "healthy_label_transfer.rds")
  if (all(file.exists(reference_files)) && !config$overwrite) {
    hp_log("breast single-cell references already prepared")
    return(lapply(reference_files, readRDS))
  }

  healthy <- hp_read_healthy_breast(dirs$raw, config)
  tumour <- hp_read_wu_tumour(dirs$raw)

  if (file.exists(label_file) && !config$overwrite) {
    label_transfer <- readRDS(label_file)
  } else {
    label_transfer <- hp_transfer_wu_labels(healthy, tumour, config)
    saveRDS(label_transfer, label_file)
  }
  label_transfer <- label_transfer[colnames(healthy$counts), , drop = FALSE]

  label_map <- config$breast$wu_label_map
  healthy$cell_metadata$wu_transferred_label <- label_transfer$singler_pruned_label
  healthy$cell_metadata$cell_type <- unname(label_map[label_transfer$singler_pruned_label])
  healthy_keep <- !is.na(healthy$cell_metadata$cell_type)
  hp_log("GSE164898: ", sum(is.na(label_transfer$singler_pruned_label)),
         " cells removed with pruned (ambiguous) SingleR labels, ",
         sum(label_transfer$singler_pruned_label %in% config$breast$excluded_wu_labels, na.rm = TRUE),
         " cells removed outside the six main cell types")
  healthy$counts <- healthy$counts[, healthy_keep, drop = FALSE]
  healthy$cell_metadata <- healthy$cell_metadata[healthy_keep, , drop = FALSE]

  tumour_keep <- !tumour$cell_metadata$celltype_major %in% config$breast$excluded_wu_labels
  tumour$counts <- tumour$counts[, tumour_keep, drop = FALSE]
  tumour$cell_metadata <- tumour$cell_metadata[tumour_keep, , drop = FALSE]
  tumour$cell_metadata$cell_type <- unname(label_map[tumour$cell_metadata$celltype_major])

  main_types <- config$breast$main_cell_types
  healthy_donor <- healthy$cell_metadata$donor_id
  healthy_type <- healthy$cell_metadata$cell_type
  train_cells <- rownames(healthy$cell_metadata)[
    !healthy_donor %in% config$breast$validation_donors & healthy_type %in% main_types
  ]
  validation_cells <- rownames(healthy$cell_metadata)[
    healthy_donor %in% config$breast$validation_donors & healthy_type %in% main_types
  ]
  test_cells <- rownames(tumour$cell_metadata)[tumour$cell_metadata$cell_type %in% main_types]

  min_group <- config$min_cells_per_donor_type
  train_cells <- hp_drop_small_donor_groups(train_cells, healthy$cell_metadata, min_group, "train")
  validation_cells <- hp_drop_small_donor_groups(validation_cells, healthy$cell_metadata, min_group, "validation")
  test_cells <- hp_drop_small_donor_groups(test_cells, tumour$cell_metadata, min_group, "test")

  shared_genes <- intersect(rownames(healthy$counts), rownames(tumour$counts))
  hp_log("breast: ", length(shared_genes), " genes shared between GSE164898 (",
         nrow(healthy$counts), ") and GSE176078 (", nrow(tumour$counts), ")")
  genes <- hp_filter_genes_by_detection(
    healthy$counts[shared_genes, train_cells, drop = FALSE],
    config$min_cells_per_gene
  )
  hp_log("breast: ", length(genes), " genes detected in >= ", config$min_cells_per_gene,
         " training cells are retained")

  healthy_columns <- c("cell_id", "library_id", "gsm_id", "donor_id", "n_genes_detected",
                       "mito_percent", "wu_transferred_label", "cell_type")
  tumour_columns <- c("cell_id", "donor_id", "subtype", "celltype_major", "celltype_minor",
                      "nCount_RNA", "nFeature_RNA", "percent.mito", "cell_type")
  references <- list(
    train = hp_make_reference(healthy$counts, healthy$cell_metadata[, healthy_columns],
                              train_cells, genes, "train", "breast"),
    validation = hp_make_reference(healthy$counts, healthy$cell_metadata[, healthy_columns],
                                   validation_cells, genes, "validation", "breast"),
    test = hp_make_reference(tumour$counts, tumour$cell_metadata[, tumour_columns],
                             test_cells, genes, "test", "breast")
  )
  rm(healthy, tumour)
  gc(verbose = FALSE)
  for (split_name in names(references)) {
    hp_save_rds(references[[split_name]], reference_files[[split_name]], config$overwrite)
  }
  references
}
