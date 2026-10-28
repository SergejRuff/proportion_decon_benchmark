rm(list = ls())

# Default: preserve existing results. Set OVERWRITE=TRUE to replace them.
OVERWRITE <- identical(toupper(trimws(Sys.getenv("OVERWRITE", "FALSE"))), "TRUE")

write_output <- function(writer, object, file, ...) {
  if (is.character(file) && length(file) == 1L &&
      file.exists(file) && !OVERWRITE) return(invisible(NULL))
  writer(object, file, ...)
}

if (.Platform$OS.type == "unix") {
  os_prefix <- "/home/ag_bioinf/"
} else {
  os_prefix <- "G:/tiergenomik/AG_bioinf/"
}

library(MuSiC)
library(SingleCellExperiment)
library(Seurat)
library(SeuratObject)
source(paste0(os_prefix, 'research/Ruff_Sergej/10_compare_deconvolution_methods/analysis/code/methods_python/helper_functions.R'))

date <- format(Sys.time(), "%d%b%Y")

DROP_CELLTYPES <- c("Dendritics")
N_MIN_PER_DONOR <- 3L

bulk_dir <- paste0(
  os_prefix,
  'research/Ruff_Sergej/10_compare_deconvolution_methods/analysis/data_derived/real_bulk_pbmc_8k/bulk/rds_files'
)

sc_ref <- paste0(
  os_prefix,
  'research/Ruff_Sergej/10_compare_deconvolution_methods/analysis/data_derived/real_bulk_pbmc_8k/ref/processed_seurat/pbmc6k_8k_10k_combined_processed.rds'
)

output_music <- paste0(
  os_prefix,
  'research/Ruff_Sergej/10_compare_deconvolution_methods/analysis/output_results_exports/covid_mismatch/music_realbulk_',
  date
)

tsv_out <- paste0(
  os_prefix,
  'research/Ruff_Sergej/10_compare_deconvolution_methods/analysis/code/methods_python/run_meth_realbulk/output/music'
)

clean_bulk_dir <- tempfile("music_bulk_")

dir.create(output_music, recursive = TRUE, showWarnings = FALSE)
dir.create(tsv_out, recursive = TRUE, showWarnings = FALSE)
dir.create(clean_bulk_dir, recursive = TRUE, showWarnings = FALSE)

stopifnot(file.exists(sc_ref), dir.exists(bulk_dir))

collapse_dupe_genes <- function(m) {
  m <- as.matrix(m)
  base <- sub("\\.[0-9]+$", "", rownames(m))
  n_dup <- sum(duplicated(base))
  if (n_dup == 0L) {
    rownames(m) <- base
    return(m)
  }
  cat("    collapsing", n_dup, "duplicate symbol rows ->",
      length(unique(base)), "unique\n")
  v <- apply(m, 1, function(x) var(x, na.rm = TRUE))
  v[!is.finite(v)] <- -Inf
  ord <- order(base, -v)
  m <- m[ord, , drop = FALSE]
  base <- base[ord]
  m <- m[!duplicated(base), , drop = FALSE]
  rownames(m) <- base[!duplicated(base)]
  m
}

sanitise_bulk <- function(X, ds) {
  X <- as.matrix(X)
  storage.mode(X) <- "double"

  cat("  ", ds, ": ", nrow(X), " genes x ", ncol(X), " samples\n", sep = "")

  n_bad <- sum(!is.finite(X))
  if (n_bad) {
    cat("    zeroing", n_bad, "non-finite value(s)\n")
    X[!is.finite(X)] <- 0
  }

  n_neg <- sum(X < 0)
  if (n_neg) {
    cat("    clipping", n_neg, "negative value(s) to zero\n")
    X[X < 0] <- 0
  }

  X <- collapse_dupe_genes(X)

  keep_g <- rowSums(X) > 0
  if (!all(keep_g)) {
    cat("    dropping", sum(!keep_g), "all-zero gene(s)\n")
    X <- X[keep_g, , drop = FALSE]
  }

  keep_s <- colSums(X) > 0
  if (!all(keep_s)) {
    cat("    dropping", sum(!keep_s), "zero-sum sample(s):",
        paste(colnames(X)[!keep_s], collapse = ", "), "\n")
    X <- X[, keep_s, drop = FALSE]
  }

  cat("    after cleaning: ", nrow(X), " genes x ", ncol(X), " samples",
      "  range ", sprintf("%.2f", min(X)), " to ", sprintf("%.2f", max(X)),
      "\n", sep = "")

  X
}

as_v3_assay <- function(obj) {
  layers <- SeuratObject::Layers(obj[["RNA"]])

  if (inherits(obj[["RNA"]], "Assay") && identical(layers, "counts")) {
    return(obj)
  }

  cat("  assay class:", class(obj[["RNA"]])[1],
      "| layers:", paste(layers, collapse = ", "), "\n")

  if (length(grep("^counts", layers)) > 1L) {
    cat("  joining split layers\n")
    obj <- SeuratObject::JoinLayers(obj)
  }

  cnt <- SeuratObject::LayerData(obj, assay = "RNA", layer = "counts")
  meta <- obj[[]]

  old <- getOption("Seurat.object.assay.version")
  options(Seurat.object.assay.version = "v3")
  on.exit(options(Seurat.object.assay.version = old), add = TRUE)

  out <- SeuratObject::CreateSeuratObject(
    counts = cnt, meta.data = meta, assay = "RNA",
    min.cells = 0, min.features = 0
  )

  for (cn in colnames(meta)) out[[cn]] <- meta[[cn]]

  cat("  converted to:", class(out[["RNA"]])[1],
      "| layers:", paste(SeuratObject::Layers(out[["RNA"]]), collapse = ", "),
      "\n")

  rm(cnt); gc(verbose = FALSE)
  out
}

fill_missing_donor_cells <- function(obj, ct_col, donor_col, n_min = 3L,
                                     seed = 0) {
  ct  <- as.character(obj[[ct_col]][, 1])
  don <- as.character(obj[[donor_col]][, 1])
  tab <- table(ct, don)

  need <- which(tab < n_min, arr.ind = TRUE)

  if (!nrow(need)) {
    cat("all cell type x donor combinations already have at least",
        n_min, "cells\n")
    return(obj)
  }

  set.seed(seed)
  add_idx <- integer(0)
  add_don <- character(0)

  for (r in seq_len(nrow(need))) {
    k <- rownames(tab)[need[r, 1]]
    d <- colnames(tab)[need[r, 2]]
    have <- tab[k, d]

    pool <- which(ct == k & don != d)

    if (!length(pool)) {
      warning("cannot fill ", k, " x ", d,
              ": no cells of this type in any other donor")
      next
    }

    pick <- sample(pool, n_min - have, replace = TRUE)
    add_idx <- c(add_idx, pick)
    add_don <- c(add_don, rep(d, length(pick)))

    cat("  +", n_min - have, "cell(s) of", k, "-> donor", d,
        "(had", have, ", sampled from", length(pool), "cells)\n")
  }

  if (!length(add_idx)) return(obj)

  cnt <- SeuratObject::LayerData(obj, assay = "RNA", layer = "counts")
  meta <- obj[[]]

  extra_cnt <- cnt[, add_idx, drop = FALSE]
  extra_meta <- meta[add_idx, , drop = FALSE]
  extra_meta[[donor_col]] <- add_don

  new_names <- paste0("pseudo_", seq_along(add_idx), "_", colnames(extra_cnt))
  colnames(extra_cnt) <- new_names
  rownames(extra_meta) <- new_names

  cnt <- cbind(cnt, extra_cnt)
  meta <- rbind(meta, extra_meta)

  old <- getOption("Seurat.object.assay.version")
  options(Seurat.object.assay.version = "v3")
  on.exit(options(Seurat.object.assay.version = old), add = TRUE)

  out <- SeuratObject::CreateSeuratObject(
    counts = cnt, meta.data = meta, assay = "RNA",
    min.cells = 0, min.features = 0
  )

  for (cn in colnames(meta)) out[[cn]] <- meta[[cn]]

  rm(cnt, extra_cnt, meta, extra_meta); gc(verbose = FALSE)
  out
}

bulk_files <- list.files(bulk_dir, pattern = "\\.rds$", full.names = TRUE,
                         ignore.case = TRUE)
if (length(bulk_files) != 8L) {
  stop("Expected 8 real-bulk RDS files in ", bulk_dir,
       "; found ", length(bulk_files))
}

bulk_files <- sort(bulk_files)
bulk_indices <- seq_along(bulk_files)
dataset_names <- tools::file_path_sans_ext(basename(bulk_files))
names(dataset_names) <- as.character(bulk_indices)
message("Overwrite existing results: ", OVERWRITE)
print(data.frame(index = bulk_indices - 1L, dataset = dataset_names, row.names = NULL))
completed <- file.exists(file.path(tsv_out, paste0(dataset_names, "_music.tsv")))
if (!OVERWRITE && any(completed)) {
  message("Skipping existing predictions: ", paste(dataset_names[completed], collapse = ", "))
  bulk_files <- bulk_files[!completed]
  bulk_indices <- bulk_indices[!completed]
  dataset_names <- dataset_names[!completed]
}
if (!length(bulk_files)) quit(save = "no", status = 0)

cat("\ncleaning bulk matrices\n")

for (k in seq_along(bulk_files)) {
  b <- readRDS(bulk_files[k])
  b$bulk_expression_profiles <- sanitise_bulk(b$bulk_expression_profiles,
                                              dataset_names[k])
  write_output(saveRDS, b, file.path(clean_bulk_dir,
                       sprintf("bulk_%d.rds", bulk_indices[k])))
  rm(b)
}

sc_d <- readRDS(sc_ref)

cat("\nreference before filtering:", nrow(sc_d), "genes x", ncol(sc_d), "cells\n")
print(table(sc_d$celltype, sc_d$donor_id))

cat("\nchecking assay format\n")
sc_d <- as_v3_assay(sc_d)

if (length(DROP_CELLTYPES)) {
  present <- intersect(DROP_CELLTYPES, unique(as.character(sc_d$celltype)))

  if (length(present)) {
    n_before <- ncol(sc_d)
    sc_d <- sc_d[, !(as.character(sc_d$celltype) %in% present)]
    sc_d$celltype <- droplevels(factor(as.character(sc_d$celltype)))
    cat("\nremoved", paste(present, collapse = ", "), ":",
        n_before - ncol(sc_d), "cells dropped\n")
  }
}

cat("\nreference after removing dropped cell types:",
    nrow(sc_d), "genes x", ncol(sc_d), "cells\n")
print(table(sc_d$celltype, sc_d$donor_id))

cat("\nfilling sparse cell type x donor combinations\n")
sc_d <- fill_missing_donor_cells(sc_d, "celltype", "donor_id",
                                 n_min = N_MIN_PER_DONOR)

sc_d$celltype <- droplevels(factor(as.character(sc_d$celltype)))

cat("\nreference after filling:", nrow(sc_d), "genes x", ncol(sc_d), "cells\n")
ct_tab <- table(sc_d$celltype, sc_d$donor_id)
print(ct_tab)

if (any(ct_tab < N_MIN_PER_DONOR)) {
  zp <- which(ct_tab < N_MIN_PER_DONOR, arr.ind = TRUE)
  cat("\nWARNING: combinations still below", N_MIN_PER_DONOR, "cells:\n")
  print(data.frame(celltype = rownames(ct_tab)[zp[, 1]],
                   donor_id = colnames(ct_tab)[zp[, 2]],
                   n = ct_tab[zp],
                   row.names = NULL))
}

cat("\nfinal assay class:", class(sc_d[["RNA"]])[1], "\n")
cat("final layers:", paste(SeuratObject::Layers(sc_d[["RNA"]]), collapse = ", "),
    "\n")

sce_test <- tryCatch(Seurat::as.SingleCellExperiment(sc_d),
                     error = function(e) {
                       stop("as.SingleCellExperiment still fails: ",
                            conditionMessage(e))
                     })
cat("as.SingleCellExperiment check passed:", ncol(sce_test), "cells\n")
rm(sce_test); gc(verbose = FALSE)

chk <- readRDS(list.files(clean_bulk_dir, full.names = TRUE)[1])
cat("\nshared genes with", dataset_names[1], ":",
    length(intersect(rownames(sc_d),
                     rownames(chk$bulk_expression_profiles))), "\n")
cat("ref genes e.g.:", paste(head(rownames(sc_d), 3), collapse = ", "), "\n")
cat("bulk genes e.g.:",
    paste(head(rownames(chk$bulk_expression_profiles), 3), collapse = ", "), "\n")
rm(chk)

sc_ref_filtered <- file.path(output_music, "pbmc_ref_prepared.rds")
write_output(saveRDS, sc_d, sc_ref_filtered)
cat("\nprepared reference written to:", sc_ref_filtered, "\n\n")

rm(sc_d); gc()

res_files <- setNames(character(length(bulk_files)), dataset_names)
for (k in seq_along(bulk_files)) {
  selected_dir <- tempfile("music_selected_")
  dir.create(selected_dir)
  staged <- file.path(clean_bulk_dir, sprintf("bulk_%d.rds", bulk_indices[k]))
  if (!file.copy(staged, file.path(selected_dir, "bulk_1.rds"))) {
    stop("Cannot stage MuSiC bulk: ", staged)
  }
  dataset_output <- file.path(output_music, "datasets", dataset_names[k])
  run_music_bulk(
    single_cell_path = sc_ref_filtered,
    bulk_dir = selected_dir, output_dir = dataset_output,
    celltype_column = "celltype", patient_column = "donor_id",
    base_name = "realbulk", overwrite = OVERWRITE
  )
  res_files[k] <- file.path(dataset_output, "realbulk_1_music_result.rds")
}

get_idx <- function(f) as.integer(sub(".*_(\\d+)_music_result\\.rds$", "\\1", basename(f)))

write_props <- function(mat, file) {
  mat <- as.matrix(mat)
  df <- data.frame(sample = rownames(mat), mat, check.names = FALSE,
                   stringsAsFactors = FALSE)
  write_output(write.table, df, file = file, sep = "\t", quote = FALSE,
              row.names = FALSE, col.names = TRUE)
  dim(mat)
}

for (k in seq_along(res_files)) {
  f <- res_files[k]
  ds <- names(res_files)[k]
  i <- bulk_indices[k]
  m <- as.matrix(readRDS(f))

  write_output(saveRDS, m, file.path(tsv_out, sprintf("%s_music.rds", ds)))
  d <- write_props(m, file.path(tsv_out, sprintf("%s_music.tsv", ds)))

  cat(sprintf("%-12s (index %d): %d x %d  [%s]\n", ds, i, d[1], d[2],
              paste(colnames(m), collapse = ", ")))
  gc()
}

cat("\nresults:", output_music, "\ntsv:", tsv_out, "\n")