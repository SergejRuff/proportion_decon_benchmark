suppressPackageStartupMessages(library(Seurat))
suppressPackageStartupMessages(library(Matrix))

args <- commandArgs(trailingOnly = TRUE)
output_dir <- if (length(args)) args[[1]] else "/home/sergej/Schreibtisch/cov_literature"
input_reference <- if (length(args) >= 2L) args[[2]] else "/home/sergej/Schreibtisch/program/10_compare_deconvolution_methods/analysis/data_derived/hiv_data/HIV_blood.rds"
test_path <- if (length(args) >= 3L) args[[3]] else file.path(output_dir, "GSE199911_annotated_bulk_expression.rds")
simulator_path <- "/home/sergej/Schreibtisch/program/quasar/R/quasar_sim_bulk.R"
raw_dir <- file.path(output_dir, "raw_hiv")
dir.create(raw_dir, recursive = TRUE, showWarnings = FALSE)
stopifnot(file.exists(input_reference), file.exists(test_path), file.exists(simulator_path))

save_atomic <- function(object, path) {
  partial <- paste0(path, ".partial")
  saveRDS(object, partial)
  if (!file.rename(partial, path)) stop("Cannot finalize ", path)
}

source_md5 <- unname(tools::md5sum(input_reference))
cached_reference <- file.path(raw_dir, "GSE202410_annotated_pbmc_input.rds")
if (!file.exists(cached_reference)) {
  partial <- paste0(cached_reference, ".partial")
  stopifnot(file.copy(input_reference, partial), identical(unname(tools::md5sum(partial)), source_md5), file.rename(partial, cached_reference))
}
stopifnot(identical(unname(tools::md5sum(cached_reference)), source_md5))
test_md5 <- unname(tools::md5sum(test_path))
test <- readRDS(test_path)
stopifnot(is.matrix(test$bulk_expression_profiles), !anyDuplicated(rownames(test$bulk_expression_profiles)))

reference_source <- list(
  title = "HIV viral transcription and immune perturbations in the CNS of people with HIV despite ART",
  authors = "Farhadian et al.",
  year = 2022L,
  doi = "10.1172/jci.insight.160267",
  url = "https://doi.org/10.1172/jci.insight.160267",
  dataset = "GSE202410",
  dataset_url = "https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE202410",
  public_count_archive = "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE202nnn/GSE202410/suppl/GSE202410_RAW.tar",
  material = "Peripheral blood mononuclear cells isolated by Ficoll; only blood samples, no CSF",
  reference_design = "Seven HIV-positive donors receiving ART and four uninfected controls in the locally annotated GEO PBMC subset; this includes the additional CITE-seq donor HIV-75.",
  annotation_source = "Existing local annotated Seurat object HIV_blood.rds; original labels preserved. The upstream annotation pipeline is not recorded in that object and is not asserted to be the paper's original annotation.",
  input_file = normalizePath(input_reference),
  cached_input = normalizePath(cached_reference),
  input_md5 = source_md5
)

test_context <- list(
  dataset = "GSE199911",
  input_file = normalizePath(test_path),
  input_md5 = test_md5,
  title = "Gene dysregulation in acute HIV-1 infection - early transcriptomic analysis reveals the crucial biological functions affected",
  doi = "10.3389/fcimb.2023.1074847",
  url = "https://doi.org/10.3389/fcimb.2023.1074847",
  expected_CD4_CD8_ratio = test$info$expected_CD4_CD8_ratio,
  evidence = "Table 1: median CD4:CD8 ratio 1.62 in HIV-negative controls and 0.50 in acute HIV cases; p < 0.001.",
  ratio_note = "Group-level medians, not per-sample ground truth or training constraints. The paper measured CD4/CD8 by flow cytometry on fresh whole blood; RNA-seq used PBMCs. Compare median per-sample estimated CD4/CD8 ratios, not the ratio of group-average proportions.",
  applicability = "The reference is a different study with ART-treated HIV, whereas the test cohort has acute HIV. It supplies CD4/CD8 and other PBMC expression profiles but is not disease-stage matched. Do not assume its observed donor ratios equal the test-study medians.",
  ratio_numerator = "CD4",
  ratio_denominator = "CD8",
  zero_denominator = "A zero estimated CD8 proportion produces an undefined/infinite ratio; report these samples separately rather than replacing them with zero."
)

message("Reading the annotated GSE202410 PBMC reference")
input <- readRDS(cached_reference)
stopifnot(inherits(input, "Seurat"))
metadata <- input[[]]
required_columns <- c("cell_type", "sample_id", "project_id", "tissue", "disease", "treatment", "subject_id")
stopifnot(all(required_columns %in% names(metadata)))
stopifnot(all(metadata$project_id == "GSE202410"), all(tolower(as.character(metadata$tissue)) == "blood"))
counts <- GetAssayData(input, assay = "RNA", layer = "counts")
stopifnot(inherits(counts, "sparseMatrix"), identical(colnames(counts), rownames(metadata)))
stopifnot(!anyDuplicated(rownames(counts)), !anyDuplicated(colnames(counts)))
stopifnot(all(is.finite(counts@x)), all(counts@x >= 0), all(counts@x == round(counts@x)))
stopifnot(isTRUE(all.equal(as.numeric(Matrix::colSums(counts)), as.numeric(metadata$nCount_RNA), tolerance = 0)))
original_dimensions <- dim(counts)

cell_type_mapping <- c(
  "Memory CD4 T cell" = "CD4", "Naive CD4 T cell" = "CD4", "Treg cell" = "CD4",
  "GZMB CD8 T cell" = "CD8", "GZMK CD8 T cell" = "CD8", "Naive CD8 T cell" = "CD8",
  "Memory B cell" = "B", "Naive B cell" = "B",
  "CD16 NK cell" = "NK", "CD56 NK cell" = "NK",
  "CD14 monocyte" = "Mono_Classical", "CD16 monocyte" = "Mono_Nonclassical",
  "cDC1" = "cDC", "cDC2" = "cDC", "pDC" = "pDC",
  "MAIT cell" = "MAIT", "Neutrophil" = "Neutrophil", "Plasma cell" = "Plasma"
)
metadata$cell_type_original <- as.character(metadata$cell_type)
metadata$cell_type <- unname(cell_type_mapping[metadata$cell_type_original])
metadata$donor_id <- as.character(metadata$subject_id)
metadata$group <- ifelse(metadata$disease == "control", "Healthy", ifelse(metadata$disease == "HIV infection", "hiv", NA_character_))
stopifnot(!anyNA(metadata[, c("cell_type", "donor_id", "group")]))
cell_types <- c("CD4", "CD8", "B", "NK", "Mono_Classical", "Mono_Nonclassical", "cDC", "pDC", "MAIT", "Neutrophil", "Plasma")
metadata$cell_type <- factor(metadata$cell_type, levels = cell_types)
donor_metadata <- unique(metadata[, c("donor_id", "sample_id", "group", "disease", "treatment")])
stopifnot(!anyDuplicated(donor_metadata$donor_id), all(table(metadata$cell_type) > 0L))
stopifnot(!any(metadata$sample_id %in% unlist(test$sample_annotation, use.names = FALSE)))
common_genes <- rownames(test$bulk_expression_profiles)[rownames(test$bulk_expression_profiles) %in% rownames(counts)]
common_genes <- common_genes[Matrix::rowSums(counts[common_genes, , drop = FALSE] > 0) >= 3L]
stopifnot(length(common_genes) > 1000L, all(c("CD4", "CD8A", "CD8B", "CD3D", "MS4A1", "LYZ", "NKG7") %in% common_genes))
counts <- counts[common_genes, , drop = FALSE]
rm(input)
gc()
reference <- CreateSeuratObject(counts = counts, meta.data = metadata, project = "HIV_GSE202410_PBMC", min.cells = 0, min.features = 0)
stopifnot(identical(rownames(reference), common_genes), isTRUE(validObject(reference)))
coverage <- table(reference$cell_type, reference$donor_id)
donor_metadata$n_cells <- as.integer(colSums(coverage)[donor_metadata$donor_id])
donor_metadata$observed_reference_CD4_CD8_ratio <- as.numeric(coverage["CD4", donor_metadata$donor_id] / coverage["CD8", donor_metadata$donor_id])
preparation <- list(
  seed = 100L, n_runs = 1L, n_bulk_samples = NULL, cells_per_bulk = 500L,
  simulator_path = simulator_path, simulator_md5 = unname(tools::md5sum(simulator_path)),
  cell_type_mapping = cell_type_mapping,
  gene_selection = "Exact shared gene symbols in the supplied test-bulk order, expressed in at least three reference cells. Test expression values and ratios are not used for training.",
  cell_selection = "Retain all cells in the existing annotated PBMC input, including rare MAIT, neutrophil, plasma and dendritic populations. No additional cell QC or label inference.",
  aggregation = "Sum raw single-cell RNA counts; no normalization, integration correction or log transformation.",
  original_dimensions = original_dimensions,
  donor_metadata = donor_metadata, reference_coverage = coverage,
  notes = c("CD4 includes naive, memory and regulatory T cells; CD8 includes naive, GZMK and GZMB CD8 subsets. MAIT is retained separately because its local annotation does not establish CD4/CD8 coreceptor identity.", "QUASAR uses synthetic Dirichlet compositions with its default sparse mixtures; expected test ratios are not imposed.", "Patient-specific sampling falls back to all reference donors when a selected donor lacks a cell type; patient_id is therefore the nominated donor, not proof of single-donor origin for every mixture.", "Cell allocations are floored, so actual sampled cell totals can be below 500; ground truth uses the actual allocations.", "used_samples_by_ct contains column indices into hiv_single_cell.rds, including repeated indices when cells are sampled with replacement.")
)
reference@misc$reference_source <- reference_source
reference@misc$test_context <- test_context
reference@misc$preparation <- preparation
save_atomic(reference, file.path(output_dir, "hiv_single_cell.rds"))
rm(counts, metadata, test)
gc()

source(simulator_path)
message("Generating ", length(cell_types) * 1000L, " training mixtures using the COVID simulation settings")
training <- quasar_sim_bulk(reference, n_bulk_samples = NULL, cells_per_bulk = 500, cell_type_column = "cell_type", patient_id_column = "donor_id", seet = 100, return_used_samples = TRUE, return_patient_metadata = TRUE, verbose = TRUE)
training$info <- list(reference = reference_source, test_context = test_context, preparation = preparation)
stopifnot(identical(rownames(training$bulk_expression_profiles), rownames(reference)), identical(colnames(training$bulk_expression_profiles), rownames(training$ground_truth_proportions)))
stopifnot(setequal(colnames(training$ground_truth_proportions), cell_types), all(abs(rowSums(training$ground_truth_proportions) - 1) < 1e-10))
validation_indices <- unique(c(1L, as.integer(ncol(training$bulk_expression_profiles) / 2), ncol(training$bulk_expression_profiles)))
for (i in validation_indices) {
  picks <- training$used_samples_by_ct[[i]]
  sampled <- unlist(picks, use.names = FALSE)
  reconstructed <- Matrix::rowSums(reference[["RNA"]]$counts[, sampled, drop = FALSE])
  stopifnot(isTRUE(all.equal(unname(reconstructed), unname(training$bulk_expression_profiles[, i]), tolerance = 0)), length(sampled) == training$cells_per_sample[i])
  for (ct in names(picks)) stopifnot(all(as.character(reference$cell_type[picks[[ct]]]) == ct), abs(length(picks[[ct]]) / length(sampled) - training$ground_truth_proportions[i, ct]) < 1e-10)
}
validation <- list(reconstructed_samples = validation_indices, sample_alignment = TRUE, gene_alignment = TRUE, proportions_sum_to_one = TRUE, cells_per_sample_range = range(training$cells_per_sample))
training$info$validation <- validation
save_atomic(training, file.path(output_dir, "hiv_training_bulk.rds"))
training_dimensions <- dim(training$bulk_expression_profiles)
rm(training)
gc()
reloaded <- readRDS(file.path(output_dir, "hiv_training_bulk.rds"))
stopifnot(identical(dim(reloaded$bulk_expression_profiles), training_dimensions), identical(rownames(reloaded$bulk_expression_profiles), rownames(reference)), identical(reloaded$info$reference, reference_source))
stopifnot(identical(colnames(reloaded$bulk_expression_profiles), rownames(reloaded$ground_truth_proportions)), all(abs(rowSums(reloaded$ground_truth_proportions) - 1) < 1e-10))
stopifnot(identical(unname(tools::md5sum(test_path)), test_md5))
output_files <- file.path(output_dir, c("hiv_single_cell.rds", "hiv_training_bulk.rds"))
manifest <- list(reference_source = reference_source, test_context = test_context, preparation = preparation, validation = validation, reference_dimensions = dim(reference), training_dimensions = training_dimensions, output_md5 = tools::md5sum(output_files), session_info = sessionInfo())
save_atomic(manifest, file.path(output_dir, "hiv_preparation_manifest.rds"))
print(rowSums(coverage))
print(donor_metadata)
print(training_dimensions)
message("Finished and reloaded successfully: ", output_dir)
