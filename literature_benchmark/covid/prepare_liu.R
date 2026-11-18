suppressPackageStartupMessages(library(Seurat))
suppressPackageStartupMessages(library(Matrix))

args <- commandArgs(trailingOnly = TRUE)
output_dir <- if (length(args)) args[[1]] else "/home/sergej/Schreibtisch/liu_literature"
raw_dir <- file.path(output_dir, "raw")
dir.create(raw_dir, recursive = TRUE, showWarnings = FALSE)

geo_base <- "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE161nnn/GSE161918/suppl/"
github_base <- "https://raw.githubusercontent.com/niaid/covid19-time-resolved/main/"
sources <- data.frame(
  file = c("GSE161918_AllBatches_SeuratObj.rds.gz", "GSE161918_B1bulkRNAseq_countmtx.csv.gz", "GSE161918_B2GSE161918_B3bulkRNAseq_countmtx.csv.gz", "Frequency_Manual.xlsx", "covid19.metadata.paper1.RData", "adjustedcelltype.barcodelabelled.20200716.csv", "allbatches.HTOandTimepointMetadata.csv"),
  url = c(paste0(geo_base, c("GSE161918_AllBatches_SeuratObj.rds.gz", "GSE161918_B1bulkRNAseq_countmtx.csv.gz", "GSE161918_B2GSE161918_B3bulkRNAseq_countmtx.csv.gz")), paste0(github_base, c("A1/input/Frequency_Manual.xlsx", "A1/input/covid19.metadata.paper1.RData", "A2/Metadata/adjustedcelltype.barcodelabelled.20200716.csv", "A2/Metadata/allbatches.HTOandTimepointMetadata.csv")))
)

for (i in seq_len(nrow(sources))) {
  target <- file.path(raw_dir, sources$file[i])
  if (!file.exists(target)) {
    partial <- paste0(target, ".partial")
    status <- system2("curl", c("-fL", "--retry", "3", "-C", "-", shQuote(sources$url[i]), "-o", shQuote(partial)))
    if (status != 0L || !file.rename(partial, target)) stop("Download failed: ", sources$file[i])
  }
}

save_atomic <- function(object, path) {
  partial <- paste0(path, ".partial")
  saveRDS(object, partial)
  if (!file.rename(partial, path)) stop("Cannot finalize ", path)
}

enrich_sample_metadata <- function(sample_metadata, metadata) {
  clinical_cells <- unique(metadata[metadata$Sorted == "N" & metadata$Subject %in% sample_metadata$donor_id, c("Subject", "Timepoint", "PC1", "PC1_cat", "Batch", "Age", "Gender")])
  clinical_cells$sample_id <- ifelse(clinical_cells$Timepoint == "HC", as.character(clinical_cells$Subject), paste(clinical_cells$Subject, clinical_cells$Timepoint, sep = "_"))
  stopifnot(!anyDuplicated(clinical_cells$sample_id))
  index <- match(sample_metadata$sample_id, clinical_cells$sample_id)
  stopifnot(!anyNA(index))
  sample_metadata$DSM <- clinical_cells$PC1[index]
  sample_metadata$DSM_group <- clinical_cells$PC1_cat[index]
  sample_metadata$batch <- clinical_cells$Batch[index]
  missing_age <- is.na(sample_metadata$age)
  sample_metadata$age[missing_age] <- as.numeric(as.character(clinical_cells$Age[index[missing_age]]))
  gender <- as.character(clinical_cells$Gender[index])
  gender[gender == "Male"] <- "M"
  gender[gender == "Female"] <- "F"
  missing_sex <- is.na(sample_metadata$sex)
  sample_metadata$sex[missing_sex] <- gender[missing_sex]
  sample_metadata
}

read_bulk <- function(path) {
  result <- as.matrix(read.csv(gzfile(path), row.names = 1, check.names = FALSE))
  storage.mode(result) <- "double"
  stopifnot(!anyDuplicated(rownames(result)), !anyDuplicated(colnames(result)), all(is.finite(result)), all(result >= 0))
  result
}

bulk1 <- read_bulk(file.path(raw_dir, sources$file[2]))
bulk23 <- read_bulk(file.path(raw_dir, sources$file[3]))
stopifnot(setequal(rownames(bulk1), rownames(bulk23)))
bulk_all <- cbind(bulk1, bulk23[rownames(bulk1), , drop = FALSE])
rm(bulk1, bulk23)
flow <- openxlsx::read.xlsx(file.path(raw_dir, "Frequency_Manual.xlsx"), sheet = "Freq_of_total")
stopifnot(all(flow$Assay == "Flow"))
flow$bulk_sample_id <- ifelse(flow$Timepoint == "HC", flow$Subject, paste(flow$Subject, flow$Timepoint, sep = "_"))
flow <- flow[flow$Subject != "CHI014", , drop = FALSE]
stopifnot(!anyDuplicated(flow$bulk_sample_id), all(flow$bulk_sample_id %in% colnames(bulk_all)))
test_donors <- unique(flow$Subject)
measured_types <- c("B", "CD4", "CD8", "NK", "Mono_Classical", "Mono_Nonclassical", "mDC", "pDC", "Gr", "Baso")
gt_props <- as.matrix(flow[, measured_types]) / 100
rownames(gt_props) <- flow$bulk_sample_id
bulk_expression <- bulk_all[, rownames(gt_props), drop = FALSE]
stopifnot(all(is.finite(gt_props)), all(gt_props >= 0 & gt_props <= 1), all(rowSums(gt_props) <= 1 + 1e-6))

clinical <- new.env(parent = emptyenv())
load(file.path(raw_dir, "covid19.metadata.paper1.RData"), envir = clinical)
demo <- clinical$covid19.patient.demo
clinical_samples <- clinical$covid19.samples
clinical_samples <- clinical_samples[clinical_samples$material_type == "PBMC", , drop = FALSE]
clinical_samples$sample_id <- paste(clinical_samples$subject_id, clinical_samples$visit, sep = "_")
clinical_timing <- unique(clinical_samples[, c("sample_id", "days_from_symptom_onset_to_sample_drawn", "days_from_admission_to_sample_drawn")])
stopifnot(!anyDuplicated(clinical_timing$sample_id))
sample_metadata <- data.frame(sample_id = flow$bulk_sample_id, donor_id = flow$Subject, timepoint = flow$Timepoint, group = flow$Class, stringsAsFactors = FALSE)
sample_metadata <- cbind(sample_metadata, demo[match(sample_metadata$donor_id, demo$subject_id), c("age", "sex", "severity", "outcome"), drop = FALSE])
rownames(sample_metadata) <- sample_metadata$sample_id
sample_metadata$days_since_symptom_onset <- clinical_timing$days_from_symptom_onset_to_sample_drawn[match(sample_metadata$sample_id, clinical_timing$sample_id)]
sample_metadata$days_since_admission <- clinical_timing$days_from_admission_to_sample_drawn[match(sample_metadata$sample_id, clinical_timing$sample_id)]
sample_metadata$measured_fraction <- rowSums(gt_props)

checkpoint <- file.path(raw_dir, "liu_counts_metadata.rds")
if (!file.exists(checkpoint)) {
  message("Reading the double-gzipped original single-cell object")
  connection <- gzcon(gzfile(file.path(raw_dir, sources$file[1]), "rb"))
  original <- readRDS(connection)
  close(connection)
  single_cell <- list(counts = original@assays$RNA@counts, metadata = original@meta.data)
  rm(original)
  gc()
  save_atomic(single_cell, checkpoint)
} else {
  single_cell <- readRDS(checkpoint)
}

paper <- list(
  title = "Time-resolved systems immunology reveals a late juncture linked to fatal COVID-19",
  doi = "10.1016/j.cell.2021.02.018",
  url = "https://doi.org/10.1016/j.cell.2021.02.018",
  full_text_url = "https://pmc.ncbi.nlm.nih.gov/articles/PMC7874909/"
)

expected_changes <- data.frame(
  cell_type = c("Mono_Nonclassical", "Mono_Nonclassical", "pDC", "pDC", "Mono_Classical", "CD8_Mem_CM.TM", "B", "CD4", "CD8", "NK", "mDC", "Gr", "Baso"),
  comparison = c("COVID versus healthy", "Higher disease severity near admission", "COVID versus healthy", "Higher disease severity near admission", "Increasing time since symptom onset", "Higher disease severity near admission", rep("Broad-population frequency", 7)),
  expected_direction = c(rep("decrease", 4), "increase toward approximately day 20", "decrease", rep("not prespecified", 7)),
  evidence = c(rep("Figure S2B", 4), "Figure 5A", "Figure S2B-C", rep(NA_character_, 7)),
  p_value = c(9.22e-7, 0.004, 0.002, 0.02, NA_real_, 0.03, rep(NA_real_, 7)),
  p_value_adjustment = c(rep("Unadjusted", 4), NA_character_, "Unadjusted", rep(NA_character_, 7)),
  denominator = c(rep("Total PBMCs", 5), "Total CD8 T cells", rep(NA_character_, 7)),
  sampling_context = c(rep("T0, near hospital admission", 4), "Longitudinal samples, days since symptom onset", "T0, near hospital admission", rep(NA_character_, 7)),
  model_covariates = c("Age and experimental batch", "Age, experimental batch and time since symptom onset", "Age and experimental batch", "Age, experimental batch and time since symptom onset", "Age and experimental batch; mixed-effects timing analysis", "Age, experimental batch and time since symptom onset", rep(NA_character_, 7)),
  directly_testable_with_exported_gate = c(rep(TRUE, 5), FALSE, rep(FALSE, 7)),
  interpretation = c("Non-classical monocyte proportions are lower in COVID-19 than healthy controls near admission.", "Non-classical monocyte proportions decrease as continuous DSM increases; this is not a DSM-high versus DSM-low pairwise test.", "Plasmacytoid dendritic cell proportions are lower in COVID-19 than healthy controls near admission; this finding is specific to pDC, not all dendritic cells.", "Plasmacytoid dendritic cell proportions decrease as continuous DSM increases; this is not a DSM-high versus DSM-low pairwise test.", "Longitudinal pattern in both DSM groups; not a blanket severe-versus-healthy prediction.", "Central/transitional-memory subset result must not be assigned to total CD8 cells.", rep("No directional hypothesis assigned here; this does not assert absence of a biological change.", 7)),
  source = "https://doi.org/10.1016/j.cell.2021.02.018",
  stringsAsFactors = FALSE
)

metadata <- single_cell$metadata
stopifnot(identical(colnames(single_cell$counts), rownames(metadata)))
stopifnot(all(c("Subject", "Sorted", "adjustedcelltype", "gate_group_course", "gate_group_merged") %in% colnames(metadata)))
metadata$liu_cell_type_original <- as.character(metadata$adjustedcelltype)
stopifnot(!anyNA(metadata$liu_cell_type_original))
original_labels <- metadata$liu_cell_type_original
metadata$cell_type <- as.character(metadata$gate_group_course)
monocytes <- metadata$cell_type == "Mono"
metadata$cell_type[monocytes] <- as.character(metadata$gate_group_merged[monocytes])
metadata$cell_type[metadata$cell_type == "Mono_Intermidiate"] <- "Mono_Intermediate"
metadata$cell_type[metadata$cell_type %in% c("CD8_Va7.2", "T_gd", "T_Vd2")] <- "Other_T"
metadata$cell_type[metadata$cell_type == "ungated" & original_labels == "Platelets"] <- "Platelets"
metadata$cell_type[metadata$cell_type == "ungated" & original_labels == "RBC"] <- "RBC"
metadata$cell_type[metadata$cell_type == "ungated"] <- "Ungated"
metadata$donor_id <- as.character(metadata$Subject)
excluded_donors <- c(test_donors, "CHI014", "SHD8", "HDML", "HDVO", "HDML_bc", "HDVO_bc")
keep <- !is.na(metadata$cell_type) & metadata$cell_type != "dblt" & metadata$Sorted == "N" & !metadata$donor_id %in% excluded_donors & !grepl("_bc$", metadata$donor_id)
keep[is.na(keep)] <- FALSE
selection_counts <- c(original_cells = nrow(metadata), unsorted_cells = sum(metadata$Sorted == "N", na.rm = TRUE), retained_training_cells = sum(keep))
annotation_map <- unique(metadata[, c("gate_group_course", "gate_group_merged", "liu_cell_type_original", "cell_type")])
sample_metadata <- enrich_sample_metadata(sample_metadata, metadata)
metadata <- droplevels(metadata[keep, , drop = FALSE])
stopifnot(nrow(metadata) > 0L, !any(metadata$donor_id %in% test_donors), all(measured_types %in% metadata$cell_type))
common_genes <- intersect(rownames(single_cell$counts), rownames(bulk_expression))
stopifnot(length(common_genes) > 1000L)
counts <- single_cell$counts[common_genes, rownames(metadata), drop = FALSE]
rm(single_cell)
gc()
cell_types <- c(measured_types, sort(setdiff(unique(metadata$cell_type), measured_types)))
metadata$cell_type <- factor(metadata$cell_type, levels = cell_types)
reference <- CreateSeuratObject(counts = counts, meta.data = metadata, project = "Liu_GSE161918_training", min.cells = 0, min.features = 0)
bulk_expression <- bulk_expression[rownames(reference), , drop = FALSE]
coverage <- as.data.frame.matrix(table(reference$cell_type, reference$donor_id))
coverage$cell_type <- rownames(coverage)
coverage$n_cells <- rowSums(coverage[, setdiff(names(coverage), "cell_type"), drop = FALSE])
coverage$n_donors <- rowSums(coverage[, setdiff(names(coverage), c("cell_type", "n_cells")), drop = FALSE] > 0)
reference@misc$preparation <- list(test_donors_excluded = test_donors, selection_counts = selection_counts, cell_type_mapping = annotation_map, gene_selection = "Exact shared gene symbols; no expression normalization or additional RNA QC thresholds; original author labels retained in metadata.")
save_atomic(reference, file.path(output_dir, "liu_single_cell.rds"))

literature_expectations <- list(
  expected_changes = expected_changes,
  paper = paper,
  sample_metadata = sample_metadata,
  source = "https://doi.org/10.1016/j.cell.2021.02.018",
  proportion_source = "https://github.com/niaid/covid19-time-resolved/blob/main/A1/input/Frequency_Manual.xlsx",
  proportion_sheet = "Freq_of_total",
  proportion_units = "Fraction of total flow-gated single cells, converted from percent by division by 100; not renormalized.",
  measured_cell_types = measured_types,
  reference_cell_types_without_flow_truth = setdiff(cell_types, measured_types),
  cell_type_mapping = annotation_map,
  full_flow_table_percent = flow,
  training_donors = sort(unique(metadata$donor_id)),
  test_donors = sort(test_donors),
  reference_coverage = coverage,
  selection_counts = selection_counts,
  notes = c("Expression matrices contain unnormalized counts, genes by samples; proportions are samples by cell types.", "The ten flow categories are not exhaustive. Do not force their fractions to sum to one or interpret the residual as an experimentally identified cell type.", "Training contains additional populations; compare only measured columns without renormalizing predictions when evaluating total-cell fractions.", "Reference labels use the authors' manual CITE-seq gates. Plasmablasts are separate from B; Gr is not renamed neutrophil. Ungated cells are retained as a heterogeneous additional class, with annotated platelets and RBC separated.", "Protein-gated classes can overlap transcriptionally. Rare basophils/HSC and the heterogeneous Ungated class require cautious interpretation.", "Only biological samples with both bulk and actual flow measurements are test samples. CITE-derived frequencies are not used as ground truth.", "All timepoints from test donors are excluded from training. This is within-study donor-held-out validation, not independent-cohort validation.", "The flow-matched COVID subset does not contain the paper's full range of disease severity. DSM and DSM_group are copied from the authors' PC1 and PC1_cat metadata, not recomputed.", "Repeated samples from one donor are not independent replicates. Severity findings apply near admission; time trends use days since symptom onset.", "Whole-blood absolute neutrophil/monocyte counts and inflammatory expression signatures are not PBMC proportion ground truth."),
  source_files = sources
)

test_data <- list(bulk_expression_profiles = bulk_expression, ground_truth_proportions = gt_props, literature_expectations = literature_expectations)
stopifnot(identical(colnames(test_data$bulk_expression_profiles), rownames(test_data$ground_truth_proportions)), identical(rownames(reference), rownames(test_data$bulk_expression_profiles)))
save_atomic(test_data, file.path(output_dir, "liu_test_data.rds"))
rm(bulk_all, counts, clinical, clinical_samples)
gc()

simulator_path <- "/home/sergej/Schreibtisch/program/quasar/R/quasar_sim_bulk.R"
source(simulator_path)
message("Generating training mixtures using the settings from create_simdata/covid/03_simtraindata.R")
training <- quasar_sim_bulk(reference, n_bulk_samples = NULL, cells_per_bulk = 500, cell_type_column = "cell_type", patient_id_column = "donor_id", seet = 100, return_used_samples = TRUE, return_patient_metadata = TRUE, verbose = TRUE)
training$preparation <- list(seed = 100, n_runs = 1, n_bulk_samples = NULL, cells_per_bulk = 500, simulator_path = simulator_path, simulator_md5 = unname(tools::md5sum(simulator_path)), training_donors = sort(unique(reference$donor_id)), excluded_test_donors = test_donors, reference_file = "liu_single_cell.rds", note = "QUASAR floors cell allocations, so actual cells_per_sample can be below 500. Donor-specific sampling falls back to all training donors when a selected donor lacks a cell type. used_samples_by_ct indexes columns of liu_single_cell.rds.")
stopifnot(identical(rownames(training$bulk_expression_profiles), rownames(test_data$bulk_expression_profiles)), identical(colnames(training$bulk_expression_profiles), rownames(training$ground_truth_proportions)), setequal(colnames(training$ground_truth_proportions), cell_types), all(abs(rowSums(training$ground_truth_proportions) - 1) < 1e-10), !any(training$bulk_patient_metadata$patient_id %in% test_donors))
for (i in unique(c(1L, as.integer(ncol(training$bulk_expression_profiles) / 2), ncol(training$bulk_expression_profiles)))) {
  picks <- training$used_samples_by_ct[[i]]
  sampled <- unlist(picks, use.names = FALSE)
  reconstructed <- Matrix::rowSums(reference[["RNA"]]$counts[, sampled, drop = FALSE])
  stopifnot(isTRUE(all.equal(unname(reconstructed), unname(training$bulk_expression_profiles[, i]), tolerance = 0)), length(sampled) == training$cells_per_sample[i])
  for (ct in names(picks)) stopifnot(all(as.character(reference$cell_type[picks[[ct]]]) == ct), abs(length(picks[[ct]]) / length(sampled) - training$ground_truth_proportions[i, ct]) < 1e-10)
}
save_atomic(training, file.path(output_dir, "liu_training_bulk.rds"))
sources$bytes <- file.info(file.path(raw_dir, sources$file))$size
sources$md5 <- unname(tools::md5sum(file.path(raw_dir, sources$file)))
save_atomic(list(sources = sources, session_info = sessionInfo(), reference_dimensions = dim(reference), training_dimensions = dim(training$bulk_expression_profiles), test_dimensions = dim(test_data$bulk_expression_profiles), reference_coverage = coverage, sample_metadata = sample_metadata), file.path(output_dir, "liu_preparation_manifest.rds"))
print(coverage[, c("cell_type", "n_cells", "n_donors")])
print(sample_metadata)
message("Finished: ", output_dir)
