rm(list = ls())
gc(full = TRUE)

library(Seurat)
library(SeuratObject)
library(tidyverse)
library(MCMCpack)
library(Matrix)
library(BayesPrism)

quasar_files <- list.files("/home/sergej/Schreibtisch/program/quasar/R/", full.names = TRUE)
invisible(lapply(quasar_files, source))

set.seed(123)

output_dengue <- "/home/sergej/Schreibtisch/program/proportion_decon_benchmark/hyperparameter_search/data"
output_sc     <- "/home/sergej/Schreibtisch/program/dengue_sc"
output_tt     <- "/home/sergej/Schreibtisch/program/dengue_sc/train_test"

N_TEST_SETS       <- 10L
N_TEST_SAMPLES    <- 1000L
N_TRAIN_SAMPLES   <- NULL
CELLS_PER_BULK_TR <- 500L
CELLS_PER_BULK_TE <- 100L
DIRICH_ALPHA      <- 1
SEED_TRAIN        <- 123L
SEED_TEST_BASE    <- 1000L

KEEP_FRACTION      <- 0.25
MIN_CELLS_TRAIN    <- 250L
MIN_CELLS_TEST     <- 250L

MIN_GENES_PER_CELL <- 200
MAX_PERCENT_MT     <- 5
MIN_CELLS_PER_GENE <- 3
MIN_CELLS_PER_CT   <- 1000

GENE_GROUP  <- c("Rb", "Mrp", "MALAT1", "other_Rb", "chrM", "chrX", "chrY")
EXP_CELLS   <- 0
GENE_TYPE   <- "protein_coding"
EXTRA_REGEX <- "^MT-|^mt-|^MTRNR|^RPL[0-9]|^RPS[0-9]|^MRPL[0-9]|^MRPS[0-9]"
PROBE_CELLS <- 500L

DROP_CELLTYPES <- c("Cycling T/NK cell", "Hematopoietic stem cell")


ensure_dir <- function(path) {
  if (!dir.exists(path)) dir.create(path, recursive = TRUE)
  invisible(path)
}

get_counts <- function(obj, assay = "RNA") {
  tryCatch(
    SeuratObject::LayerData(obj, assay = assay, layer = "counts"),
    error = function(e) GetAssayData(obj, assay = assay, slot = "counts")
  )
}

mem_report <- function(label) {
  g <- gc(full = TRUE)
  cat(sprintf("[mem] %-30s Ncells %7.0f Mb   Vcells %8.0f Mb\n",
              label, g[1, 2], g[2, 2]))
  invisible(NULL)
}

subsample_cells <- function(obj, frac, min_cells, seed, by_patient = FALSE) {
  set.seed(seed)
  cn  <- colnames(obj)
  ct  <- as.character(obj$cell_type)
  key <- if (by_patient) paste(ct, as.character(obj$sample_id), sep = "|") else ct
  idx <- unlist(lapply(split(seq_along(key), key), function(ii) {
    n <- length(ii)
    k <- min(n, max(min_cells, ceiling(frac * n)))
    if (k >= n) ii else sample(ii, k)
  }), use.names = FALSE)
  cn[sort(idx)]
}

subsample_report <- function(obj, cells, by_patient = FALSE) {
  ct  <- as.character(obj$cell_type)
  sid <- as.character(obj$sample_id)
  sel <- colnames(obj) %in% cells
  if (by_patient) {
    data.frame(cell_type = ct, sample_id = sid, kept = sel) %>%
      dplyr::group_by(cell_type, sample_id) %>%
      dplyr::summarise(before = dplyr::n(), after = sum(kept), .groups = "drop") %>%
      dplyr::group_by(cell_type) %>%
      dplyr::summarise(before = sum(before), after = sum(after),
                       min_per_patient = min(after), n_patients = dplyr::n(),
                       .groups = "drop") %>%
      dplyr::mutate(pct = round(100 * after / before, 1))
  } else {
    data.frame(cell_type = ct, kept = sel) %>%
      dplyr::group_by(cell_type) %>%
      dplyr::summarise(before = dplyr::n(), after = sum(kept), .groups = "drop") %>%
      dplyr::mutate(pct = round(100 * after / before, 1))
  }
}

load_test_panel <- function(dir = file.path(output_tt, "pseudobulk", "test")) {
  fs <- sort(list.files(dir, pattern = "^test_pseudobulk_\\d+\\.RDS$", full.names = TRUE))
  panel <- lapply(fs, function(f) {
    x <- readRDS(f)
    out <- list(bulk = x$bulk_expression_profiles, gt = x$ground_truth_proportions)
    rm(x); gc(full = TRUE)
    out
  })
  names(panel) <- sub("\\.RDS$", "", basename(fs))
  panel
}


pb_dir   <- file.path(output_tt, "pseudobulk")
pb_train <- file.path(pb_dir, "train")
pb_test  <- file.path(pb_dir, "test")
sc_dir   <- file.path(output_tt, "singlecell")
for (d in c(output_dengue, output_sc, output_tt, pb_dir, pb_train, pb_test, sc_dir))
  ensure_dir(d)

mem_report("start")

deng_b <- readRDS(file.path(output_sc, "dengue_blood.rds"))
deng_b <- subset(deng_b, subset = !(cell_type %in% DROP_CELLTYPES))
deng_b$cell_type <- droplevels(factor(deng_b$cell_type))

cat("\nCell types retained:\n"); print(table(deng_b$cell_type))
mem_report("loaded")

patient_meta <- deng_b@meta.data[, c("sample_id", "disease_subtype")]
patient_meta <- patient_meta[!duplicated(patient_meta$sample_id), ]

train_patients <- patient_meta %>%
  dplyr::group_by(disease_subtype) %>%
  dplyr::sample_frac(0.7) %>%
  dplyr::pull(sample_id)
test_patients <- setdiff(patient_meta$sample_id, train_patients)

cat("\nPatient split (70/30):\n")
cat("Train patients:", length(train_patients), "\n")
cat("Test patients: ", length(test_patients), "\n")
print(patient_meta %>%
        dplyr::mutate(split = ifelse(sample_id %in% train_patients, "train", "test")) %>%
        dplyr::count(disease_subtype, split) %>%
        tidyr::pivot_wider(names_from = split, values_from = n, values_fill = 0))

write.csv(data.frame(sample_id = c(train_patients, test_patients),
                     split = rep(c("train", "test"),
                                 c(length(train_patients), length(test_patients)))),
          file.path(output_tt, "patient_split.csv"), row.names = FALSE)

sid <- as.character(deng_b$sample_id)
train_cells <- colnames(deng_b)[sid %in% train_patients]
test_cells  <- colnames(deng_b)[sid %in% test_patients]
rm(sid, patient_meta); gc(full = TRUE)

deng_b_train <- subset(deng_b, cells = train_cells)
rm(train_cells); gc(full = TRUE)
deng_b_test <- subset(deng_b, cells = test_cells)
rm(test_cells, deng_b); gc(full = TRUE)
mem_report("after split")


qc_split <- function(obj, label) {
  DefaultAssay(obj) <- "RNA"
  obj[["percent.mt"]] <- PercentageFeatureSet(obj, pattern = "^MT-|^mt-")
  cts <- get_counts(obj)
  obj$n_genes_detected <- Matrix::colSums(cts > 0)
  rm(cts); gc(full = TRUE)
  obj <- subset(obj, subset = n_genes_detected >= MIN_GENES_PER_CELL &
                              percent.mt <= MAX_PERCENT_MT)
  gc(full = TRUE)
  cat(sprintf("%s cells after QC: %d\n", label, ncol(obj)))
  obj
}

deng_b_train <- qc_split(deng_b_train, "Train")
deng_b_test  <- qc_split(deng_b_test,  "Test ")
mem_report("after QC")


train_counts <- get_counts(deng_b_train)
gpt <- Matrix::rowSums(train_counts > 0)
genes_expressed <- names(gpt)[gpt >= MIN_CELLS_PER_GENE]
rm(gpt); gc(full = TRUE)
cat("\nAfter expression filtering:", length(genes_expressed), "genes\n")

probe <- sample(colnames(train_counts), min(PROBE_CELLS, ncol(train_counts)))
scrna <- as.matrix(Matrix::t(train_counts[genes_expressed, probe, drop = FALSE]))
rm(train_counts, probe); gc(full = TRUE)
cat("BayesPrism input:", nrow(scrna), "cells x", ncol(scrna), "genes\n")

f1 <- cleanup.genes(input = scrna, input.type = "count.matrix", species = "hs",
                    gene.group = GENE_GROUP, exp.cells = EXP_CELLS)
rm(scrna); gc(full = TRUE)

f2 <- select.gene.type(f1, gene.type = GENE_TYPE)
rm(f1); gc(full = TRUE)
genes_bp <- colnames(f2)
rm(f2); gc(full = TRUE)

leftovers <- grep(EXTRA_REGEX, genes_bp, value = TRUE)
if (length(leftovers)) {
  cat("Additionally removing", length(leftovers), "MT/ribosomal gene(s)\n")
  genes_bp <- setdiff(genes_bp, leftovers)
}
rm(leftovers)

genes_keep    <- intersect(genes_expressed, genes_bp)
genes_removed <- setdiff(rownames(deng_b_train), genes_keep)
stopifnot(length(genes_keep) > 0)
rm(genes_expressed, genes_bp); gc(full = TRUE)

deng_b_train <- subset(deng_b_train, features = genes_keep); gc(full = TRUE)
deng_b_test  <- subset(deng_b_test, features = intersect(genes_keep, rownames(deng_b_test)))
gc(full = TRUE)
deng_b_test <- subset(deng_b_test, features = rownames(deng_b_train)); gc(full = TRUE)

if (length(VariableFeatures(deng_b_train)))
  VariableFeatures(deng_b_train) <- intersect(VariableFeatures(deng_b_train), genes_keep)

stopifnot(identical(rownames(deng_b_train), rownames(deng_b_test)))

chk <- rownames(deng_b_train)
cat("\nFinal gene set:", length(chk), "genes\n")
cat("  MT- remaining:       ", sum(grepl("^MT-|^mt-", chk)), "\n")
cat("  RPL/RPS remaining:   ", sum(grepl("^RPL[0-9]|^RPS[0-9]", chk)), "\n")
cat("  MRPL/MRPS remaining: ", sum(grepl("^MRPL[0-9]|^MRPS[0-9]", chk)), "\n")
cat("  MALAT1 present:      ", "MALAT1" %in% chk, "\n")
cat("  XIST present:        ", "XIST" %in% chk, "\n")
rm(chk); gc(full = TRUE)

write.csv(data.frame(gene = genes_keep),
          file.path(output_tt, "genes_kept_bayesprism.csv"), row.names = FALSE)
write.csv(data.frame(gene = genes_removed),
          file.path(output_tt, "genes_removed_bayesprism.csv"), row.names = FALSE)
rm(genes_keep, genes_removed); gc(full = TRUE)
mem_report("after gene filter")


ctc <- table(deng_b_train$cell_type)
keep_ct <- names(ctc[ctc >= MIN_CELLS_PER_CT])
rm(ctc)

deng_b_train <- subset(deng_b_train, subset = cell_type %in% keep_ct); gc(full = TRUE)
deng_b_test  <- subset(deng_b_test,  subset = cell_type %in% keep_ct); gc(full = TRUE)
deng_b_train$cell_type <- droplevels(factor(deng_b_train$cell_type))
deng_b_test$cell_type  <- droplevels(factor(deng_b_test$cell_type))
rm(keep_ct)

celltype_order <- sort(unique(as.character(deng_b_train$cell_type)))
writeLines(celltype_order, file.path(output_tt, "celltype_order.txt"))

summary_df <- data.frame(
  cell_type   = celltype_order,
  train_cells = sapply(celltype_order, function(ct) sum(deng_b_train$cell_type == ct)),
  test_cells  = sapply(celltype_order, function(ct) sum(deng_b_test$cell_type  == ct))
) %>% dplyr::mutate(percentage = round(100 * train_cells / sum(train_cells), 1))

contrib <- function(md) {
  md %>%
    dplyr::count(cell_type, sample_id, name = "n_cells") %>%
    dplyr::group_by(cell_type) %>%
    dplyr::mutate(pct_within_celltype = round(100 * n_cells / sum(n_cells), 1)) %>%
    dplyr::arrange(cell_type, desc(n_cells), sample_id) %>%
    dplyr::ungroup()
}

summarise_contrib <- function(d, pre) {
  d %>% dplyr::group_by(cell_type) %>%
    dplyr::summarise(
      n_patients        = dplyr::n(),
      top_patient       = sample_id[which.max(n_cells)][1],
      top_patient_cells = max(n_cells),
      top_patient_pct   = max(pct_within_celltype),
      contributions     = paste0(sample_id, ": ", n_cells,
                                 " (", pct_within_celltype, "%)", collapse = "; "),
      .groups = "drop") %>%
    dplyr::rename_with(~ paste0(pre, "_", .x), -cell_type)
}

train_contrib <- contrib(deng_b_train@meta.data[, c("cell_type", "sample_id")])
test_contrib  <- contrib(deng_b_test@meta.data[,  c("cell_type", "sample_id")])

summary_df <- summary_df %>%
  dplyr::left_join(summarise_contrib(train_contrib, "train"), by = "cell_type") %>%
  dplyr::left_join(summarise_contrib(test_contrib,  "test"),  by = "cell_type")

cat("\nCell-type summary:\n")
print(summary_df[, c("cell_type", "train_cells", "test_cells", "percentage",
                     "train_top_patient_pct", "test_top_patient_pct")])

cat("\nCell types where one TEST patient contributes >50%:\n")
print(summary_df %>% dplyr::filter(test_top_patient_pct > 50) %>%
        dplyr::select(cell_type, test_top_patient, test_top_patient_cells,
                      test_top_patient_pct))

patient_contrib_long <- dplyr::bind_rows(
  train_contrib %>% dplyr::mutate(split = "train"),
  test_contrib  %>% dplyr::mutate(split = "test")) %>%
  dplyr::select(split, cell_type, sample_id, n_cells, pct_within_celltype)

write.csv(summary_df,
          file.path(output_tt, "balanced_celltype_summary_dengue_filtered.csv"),
          row.names = FALSE)
write.csv(patient_contrib_long,
          file.path(output_tt, "patient_contribution_per_celltype_long.csv"),
          row.names = FALSE)
write.csv(summary_df,
          file.path(output_dengue, "balanced_celltype_summary_dengue_filtered.csv"),
          row.names = FALSE)
write.csv(patient_contrib_long,
          file.path(output_dengue, "patient_contribution_per_celltype_long.csv"),
          row.names = FALSE)

rm(summary_df, patient_contrib_long, train_contrib, test_contrib); gc(full = TRUE)

saveRDS(deng_b_train, file.path(sc_dir, "train_dengue.RDS"))
saveRDS(deng_b_test,  file.path(sc_dir, "test_dengue.RDS"))
mem_report("after celltype filter")


train_sub <- subsample_cells(deng_b_train, KEEP_FRACTION, MIN_CELLS_TRAIN,
                             SEED_TRAIN, by_patient = FALSE)
cat(sprintf("\nTrain subsampling: %.0f%% per cell type, floor %d\n",
            100 * KEEP_FRACTION, MIN_CELLS_TRAIN))
train_sub_rep <- as.data.frame(subsample_report(deng_b_train, train_sub, by_patient = FALSE))
print(train_sub_rep)
cat(sprintf("Train pool: %d of %d cells\n", length(train_sub), ncol(deng_b_train)))
write.csv(train_sub_rep, file.path(output_tt, "subsample_report_train.csv"),
          row.names = FALSE)
rm(train_sub_rep)

if (length(train_sub) < ncol(deng_b_train)) {
  deng_b_train <- subset(deng_b_train, cells = train_sub); gc(full = TRUE)
}
rm(train_sub); gc(full = TRUE)
saveRDS(deng_b_train, file.path(sc_dir, "train_dengue_subsampled.RDS"))
mem_report("train subsampled")

cat("\nSimulating TRAIN pseudobulks...\n")
train_bulk <- quasar_sim_bulk(
  deng_b_train,
  n_bulk_samples          = N_TRAIN_SAMPLES,
  cells_per_bulk          = CELLS_PER_BULK_TR,
  mode                    = "bulk",
  cell_type_column        = "cell_type",
  patient_id_column       = NULL,
  select_ct               = celltype_order,
  dirich_alpha            = DIRICH_ALPHA,
  seet                    = SEED_TRAIN,
  return_patient_metadata = TRUE,
  return_signature_matrix = FALSE,
  verbose                 = TRUE)

rm(deng_b_train); gc(full = TRUE)

cat("Train bulk:", dim(train_bulk$bulk_expression_profiles), "\n")
saveRDS(train_bulk, file.path(pb_train, "train_pseudobulk_dengue.RDS"))

train_genes <- rownames(train_bulk$bulk_expression_profiles)
train_cts   <- colnames(train_bulk$ground_truth_proportions)
rm(train_bulk); gc(full = TRUE)
mem_report("after train sim")


test_sub <- subsample_cells(deng_b_test, KEEP_FRACTION, MIN_CELLS_TEST,
                            SEED_TEST_BASE, by_patient = TRUE)
cat(sprintf("\nTest subsampling: %.0f%% per cell type per patient, floor %d\n",
            100 * KEEP_FRACTION, MIN_CELLS_TEST))
test_sub_rep <- as.data.frame(subsample_report(deng_b_test, test_sub, by_patient = TRUE))
print(test_sub_rep)
cat(sprintf("Test pool: %d of %d cells\n", length(test_sub), ncol(deng_b_test)))
write.csv(test_sub_rep, file.path(output_tt, "subsample_report_test.csv"),
          row.names = FALSE)
rm(test_sub_rep)

if (length(test_sub) < ncol(deng_b_test)) {
  deng_b_test <- subset(deng_b_test, cells = test_sub); gc(full = TRUE)
}
rm(test_sub); gc(full = TRUE)
saveRDS(deng_b_test, file.path(sc_dir, "test_dengue_subsampled.RDS"))
mem_report("test subsampled")

cat(sprintf("\nSimulating %d TEST pseudobulk sets...\n", N_TEST_SETS))

manifest <- vector("list", N_TEST_SETS)

for (i in seq_len(N_TEST_SETS)) {
  tag  <- sprintf("%02d", i)
  seed <- SEED_TEST_BASE + i

  bulk_i <- quasar_sim_bulk(
    deng_b_test,
    n_bulk_samples          = N_TEST_SAMPLES,
    cells_per_bulk          = CELLS_PER_BULK_TE,
    mode                    = "bulk",
    cell_type_column        = "cell_type",
    patient_id_column       = "sample_id",
    select_ct               = celltype_order,
    dirich_alpha            = DIRICH_ALPHA,
    seet                    = seed,
    return_patient_metadata = TRUE,
    return_signature_matrix = FALSE,
    verbose                 = FALSE)

  gi <- intersect(train_genes, rownames(bulk_i$bulk_expression_profiles))
  bulk_i$bulk_expression_profiles <- bulk_i$bulk_expression_profiles[gi, , drop = FALSE]
  bulk_i$test_set_id <- tag
  bulk_i$seed        <- seed

  f <- file.path(pb_test, sprintf("test_pseudobulk_%s.RDS", tag))
  saveRDS(bulk_i, f)

  manifest[[i]] <- data.frame(
    test_set    = tag,
    file        = basename(f),
    n_samples   = ncol(bulk_i$bulk_expression_profiles),
    n_genes     = nrow(bulk_i$bulk_expression_profiles),
    n_celltypes = ncol(bulk_i$ground_truth_proportions),
    seed        = seed,
    stringsAsFactors = FALSE)

  cat(sprintf("  set %s done (seed %d)\n", tag, seed))
  rm(bulk_i, gi, f); gc(full = TRUE)
}

rm(deng_b_test); gc(full = TRUE)

manifest <- do.call(rbind, manifest)
write.csv(manifest, file.path(pb_dir, "test_panel_manifest.csv"), row.names = FALSE)

cat("\nTest panel:\n"); print(manifest)

if (any(manifest$n_celltypes != length(train_cts)))
  warning("Not every test set covers all ", length(train_cts), " training cell types.")

mem_report("done")
cat("\nSingle-cell objects ->", sc_dir, "\n")
cat("Train pseudobulk    ->", pb_train, "\n")
cat("Test panel          ->", pb_test, "\n")
cat("Tables              ->", output_tt, "\n")