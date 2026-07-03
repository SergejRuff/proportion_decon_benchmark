#!/usr/bin/env Rscript
# Re-run BayesPrism ONLY for the corrupt covid run (e.g. run 10) and overwrite the .rds safely.

suppressPackageStartupMessages({
  library(BayesPrism)
  library(Seurat)
  library(SingleCellExperiment)
  library(Matrix)
  library(tools)
})

# ----------------------------
# Settings (edit if needed)
# ----------------------------
run_num  <- 10
date_tag <- "24Feb2026"          # folder suffix you want to write into
celltype_col <- "cell_type"
n_cores <- 20

os_prefix <- if (.Platform$OS.type == "unix") "/home/ag_bioinf/" else "G:/tiergenomik/AG_bioinf/"

# ----------------------------
# Paths
# ----------------------------
cov_bulk_dir <- file.path(
  os_prefix, "research", "Ruff_Sergej", "10_compare_deconvolution_methods", "analysis",
  "data_derived", "covid_immune_atlas", "pseudo_bulk_all"
)

cov_train <- file.path(
  os_prefix, "research", "Ruff_Sergej", "10_compare_deconvolution_methods", "analysis",
  "data_derived", "covid_immune_atlas", "split", "train_cov_imm.RDS"
)

output_dir <- file.path(
  os_prefix, "research", "Ruff_Sergej", "10_compare_deconvolution_methods", "analysis",
  "output_results_exports", "covid", paste0("bayes_output_", date_tag)
)

dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

out_file <- file.path(output_dir, sprintf("covid_%d_bayesprism_result.rds", run_num))

message("[INFO] Bulk dir : ", cov_bulk_dir)
message("[INFO] Train ref: ", cov_train)
message("[INFO] Output   : ", out_file)

# ----------------------------
# Find the bulk file for run_num
# ----------------------------
bulk_files <- list.files(cov_bulk_dir, pattern = "\\.rds$", full.names = TRUE)
if (length(bulk_files) == 0) stop("No bulk .rds files found in: ", cov_bulk_dir)

bn <- basename(bulk_files)

# Prefer explicit run_10 matching if present, else numeric extraction
hit <- grep(paste0("run[_-]?", run_num, "\\b"), bn, ignore.case = TRUE)
if (length(hit) == 1) {
  bulk_file <- bulk_files[hit]
} else {
  bulk_numbers <- suppressWarnings(as.integer(gsub("\\D", "", bn)))
  idx <- which(bulk_numbers == run_num)
  if (length(idx) != 1) {
    stop("Could not uniquely identify bulk file for run_num=", run_num,
         ". Matches found: ", length(idx),
         "\nCandidates:\n", paste(bulk_files[idx], collapse = "\n"))
  }
  bulk_file <- bulk_files[idx]
}

message("[INFO] Using bulk file: ", bulk_file)

# ----------------------------
# Load reference + extract counts + metadata
# ----------------------------
ref <- readRDS(cov_train)

get_counts_and_meta <- function(ref_obj) {
  if (inherits(ref_obj, "SingleCellExperiment")) {
    expr <- SingleCellExperiment::counts(ref_obj)
    meta <- SummarizedExperiment::colData(ref_obj)
    return(list(expr = expr, meta = meta))
  }
  if (inherits(ref_obj, "Seurat")) {
    expr <- Seurat::GetAssayData(ref_obj, slot = "counts")
    meta <- ref_obj@meta.data
    return(list(expr = expr, meta = meta))
  }
  stop("Reference must be Seurat or SingleCellExperiment. Got: ", paste(class(ref_obj), collapse = ", "))
}

sc <- get_counts_and_meta(ref)
sc_expr <- sc$expr
sc_meta <- sc$meta

if (!celltype_col %in% colnames(sc_meta)) {
  stop("celltype_col '", celltype_col, "' not found in reference metadata. Available: ",
       paste(colnames(sc_meta), collapse = ", "))
}

# Make sure we have matrices (BayesPrism can handle large data, but it must be numeric)
# Keep sparse where possible; convert to matrix only when needed.
if (!inherits(sc_expr, "dgCMatrix") && !is.matrix(sc_expr)) sc_expr <- as.matrix(sc_expr)

# ----------------------------
# Load bulk + extract expression profiles
# ----------------------------
bulk_obj <- readRDS(bulk_file)

if (!is.list(bulk_obj) || !"bulk_expression_profiles" %in% names(bulk_obj)) {
  stop("Bulk file does not contain $bulk_expression_profiles: ", bulk_file)
}
bulk_e <- bulk_obj$bulk_expression_profiles

if (!inherits(bulk_e, "dgCMatrix") && !is.matrix(bulk_e)) bulk_e <- as.matrix(bulk_e)

# ----------------------------
# Align genes (important!)
# ----------------------------
common_genes <- intersect(rownames(sc_expr), rownames(bulk_e))
if (length(common_genes) == 0) stop("No overlapping genes between ref and bulk for run ", run_num)

sc_expr2   <- sc_expr[common_genes, , drop = FALSE]
bulk_e2    <- bulk_e[common_genes, , drop = FALSE]

# ----------------------------
# Build and run BayesPrism
# BayesPrism expects:
#   reference: cells x genes
#   mixture  : samples x genes
# ----------------------------
ct <- sc_meta[[celltype_col]]
names(ct) <- colnames(sc_expr2)

message("[INFO] Running BayesPrism (this is the expensive step) ...")
myPrism <- new.prism(
  reference         = t(as.matrix(sc_expr2)),   # cells x genes
  mixture           = t(as.matrix(bulk_e2)),    # samples x genes
  input.type        = "count.matrix",
  cell.type.labels  = ct,
  cell.state.labels = ct,
  key               = NULL,
  outlier.cut       = 0.01,
  outlier.fraction  = 0.1
)

bp_res <- run.prism(prism = myPrism, n.cores = n_cores)

# ----------------------------
# Safe overwrite (atomic save)
# ----------------------------
# Backup existing corrupt file (if present)
if (file.exists(out_file)) {
  bak <- paste0(out_file, ".bak_", format(Sys.time(), "%Y%m%d_%H%M%S"))
  file.rename(out_file, bak)
  message("[INFO] Existing file backed up to: ", bak)
}

tmp <- paste0(out_file, ".tmp")
saveRDS(bp_res, tmp, compress = "gzip")

# Verify we can read what we just wrote
ok <- tryCatch({
  invisible(readRDS(tmp))
  TRUE
}, error = function(e) {
  message("[ERROR] Newly written tmp file is not readable: ", conditionMessage(e))
  FALSE
})

if (!ok) stop("Aborting because the tmp output is not readable: ", tmp)

file.rename(tmp, out_file)
message("[DONE] Replaced file successfully: ", out_file)
