rm(list = ls())

library(Seurat)
library(Matrix)
library(BayesPrism)

quasar <- list.files("/home/sergej/Schreibtisch/program/quasar/R/", full.names = TRUE)
lapply(quasar, source)
source('create_simdata/create_sim_helper_functions.R')
# =====================================================================
# 0) User configuration
# =====================================================================

in_path  <- "/home/sergej/Schreibtisch/program/10_compare_deconvolution_methods/analysis/data_derived/covid_immune_atlas/split/train_healthy_refold.RDS"
out_dir  <- "/home/sergej/Schreibtisch/program/10_compare_deconvolution_methods/analysis/data_derived/covid_immune_atlas/split/filtered"
out_path <- file.path(out_dir, "train_healthy_ref.RDS")

celltype_col <- "cell_type"

# Cell types to remove before filtering. The PBMC script dropped "Dendritics";
# there is no equivalent here, so nothing is dropped by default. Populate this
# only after deciding deliberately - see the notes at the end of the script.
drop_celltypes <- character(0)

# gene_group  <- c("Rb", "Mrp", "MALAT1", "other_Rb", "chrM", "chrX", "chrY")

# # 0 = no expression-based filtering inside cleanup.genes()
# exp_cells   <- 0

# # symbol-based safety net for MT/ribosomal genes BayesPrism's lists may miss
# extra_regex_cleanup <- TRUE
# extra_regex <- "^MT-|^mt-|^MTRNR|^RPL[0-9]|^RPS[0-9]|^MRPL[0-9]|^MRPS[0-9]"

# # max dense matrix size (GB) we are willing to build for cleanup.genes()
# max_dense_gb <- 8

# =====================================================================
# 1) Helpers (identical logic to the PBMC script)
# =====================================================================

ensure_dir <- function(path) {
  if (!dir.exists(path)) {
    dir.create(path, recursive = TRUE)
    message("Folder created: ", path)
  } else {
    message("Folder already exists: ", path)
  }
}

get_counts <- function(obj, assay = "RNA") {
  tryCatch(
    SeuratObject::LayerData(obj, assay = assay, layer = "counts"),
    error = function(e) GetAssayData(obj, assay = assay, slot = "counts")
  )
}

# BayesPrism's assign.category() uppercases gene symbols and then sets them as
# data.frame rownames, so symbols differing only in case abort cleanup.genes().
collapse_case_dups <- function(obj,
                               assay  = DefaultAssay(obj),
                               method = c("sum", "mean"),
                               renormalize = TRUE) {
  method <- match.arg(method)

  cts <- get_counts(obj, assay)
  g   <- rownames(cts)
  up  <- toupper(g)
  dup_up <- unique(up[duplicated(up)])

  if (length(dup_up) == 0L) {
    message("No case-insensitive duplicate symbols; object unchanged.")
    return(obj)
  }

  for (u in dup_up) {
    idx <- which(up == u)
    message(sprintf("%s: [%s] -> %s | cells with >1 variant: %d",
                    u, paste(g[idx], collapse = ", "), method,
                    sum(Matrix::colSums(cts[idx, , drop = FALSE] > 0) > 1)))
  }

  agg <- lapply(dup_up, function(u) {
    idx <- which(up == u)
    sub <- cts[idx, , drop = FALSE]
    v   <- Matrix::colSums(sub)
    if (method == "mean") v <- v / length(idx)
    # canonical name = variant with the higher total count
    list(name = g[idx][which.max(Matrix::rowSums(sub))], values = v)
  })

  agg_mat <- Matrix::Matrix(do.call(rbind, lapply(agg, `[[`, "values")),
                            sparse = TRUE)
  rownames(agg_mat) <- vapply(agg, `[[`, character(1), "name")
  colnames(agg_mat) <- colnames(cts)

  new_cts <- rbind(cts[!(up %in% dup_up), , drop = FALSE], agg_mat)
  new_cts <- new_cts[order(match(toupper(rownames(new_cts)), up)), , drop = FALSE]

  new_assay <- if (utils::packageVersion("SeuratObject") >= "5.0.0") {
    SeuratObject::CreateAssay5Object(counts = new_cts)
  } else {
    SeuratObject::CreateAssayObject(counts = new_cts)
  }

  obj[[assay]] <- new_assay
  DefaultAssay(obj) <- assay
  if (renormalize) obj <- NormalizeData(obj, assay = assay, verbose = FALSE)
  obj
}

ensure_dir(out_dir)

if (!file.exists(in_path)) {
  stop("Input file does not exist:\n", in_path)
}

# =====================================================================
# 2) Read and inspect
# =====================================================================

message("Reading reference: ", in_path)
ref <- readRDS(in_path)

stopifnot(inherits(ref, "Seurat"))

assay_use <- DefaultAssay(ref)
message("Default assay: ", assay_use)
message("Metadata columns: ", paste(colnames(ref@meta.data), collapse = ", "))

if (!celltype_col %in% colnames(ref@meta.data)) {
  stop("Column '", celltype_col, "' not found in meta.data.")
}

# A merged atlas may carry split counts layers (counts.1, counts.2, ...).
# cleanup.genes() and subset(features=) both need a single joined layer.
if (utils::packageVersion("SeuratObject") >= "5.0.0") {
  lyrs <- SeuratObject::Layers(ref[[assay_use]], search = "counts")
  message("Counts layers present: ", paste(lyrs, collapse = ", "))
  if (length(lyrs) > 1L) {
    message("Joining ", length(lyrs), " counts layers ...")
    ref[[assay_use]] <- SeuratObject::JoinLayers(ref[[assay_use]])
  }
}

message("Reference: ", nrow(ref), " genes x ", ncol(ref), " cells")
print(table(ref[[celltype_col]][, 1], useNA = "ifany"))

if (length(drop_celltypes) > 0L) {
  missing_ct <- setdiff(drop_celltypes, as.character(unique(ref[[celltype_col]][, 1])))
  if (length(missing_ct) > 0L) {
    stop("drop_celltypes contains labels not present: ",
         paste(missing_ct, collapse = ", "))
  }
  keep_cells <- !(as.character(ref[[celltype_col]][, 1]) %in% drop_celltypes)
  message("Dropping ", sum(!keep_cells), " cells from: ",
          paste(drop_celltypes, collapse = ", "))
  ref <- subset(ref, cells = colnames(ref)[keep_cells])
}

if (is.factor(ref[[celltype_col]][, 1])) {
  ref[[celltype_col]] <- droplevels(ref[[celltype_col]][, 1])
} else {
  ref[[celltype_col]] <- factor(ref[[celltype_col]][, 1])
}
Idents(ref) <- ref[[celltype_col]][, 1]

print(table(ref[[celltype_col]][, 1]))

# =====================================================================
# 3) Case-collision collapse
# =====================================================================

ref <- collapse_case_dups(ref, assay = assay_use, method = "sum")
stopifnot(!any(duplicated(toupper(rownames(ref)))))

counts_ref <- get_counts(ref, assay_use)   # genes x cells (sparse)
stopifnot(!is.null(rownames(counts_ref)))

if (mean(grepl("^ENSG[0-9]+", rownames(counts_ref))) > 0.5) {
  warning("Reference rownames look like ENSEMBL IDs. cleanup.genes()/select.gene.type() ",
          "handle these, but check the retained gene count before trusting the result.")
}

# =====================================================================
# 4) BayesPrism gene cleanup
# =====================================================================

# n_genes <- nrow(counts_ref)
# n_cells <- ncol(counts_ref)
# est_gb  <- n_genes * n_cells * 8 / 1e9
# message(sprintf("Dense matrix would be %.1f GB (%d genes x %d cells)",
#                 est_gb, n_genes, n_cells))

# if (est_gb <= max_dense_gb) {
#   scrna <- as.matrix(Matrix::t(counts_ref))                 # cells x genes
# } else {
#   if (exp_cells != 0) {
#     stop("Matrix too large for a dense conversion but exp_cells != 0. ",
#          "Set exp_cells <- 0 or raise max_dense_gb.")
#   }
#   rng_state <- if (exists(".Random.seed", envir = .GlobalEnv)) {
#     get(".Random.seed", envir = .GlobalEnv)
#   } else NULL
#   probe_cells <- sample(colnames(counts_ref), min(500L, n_cells))
#   if (!is.null(rng_state)) assign(".Random.seed", rng_state, envir = .GlobalEnv)
#   message("Too large -> using a probe matrix of ", length(probe_cells),
#           " cells (all genes) for gene selection.")
#   scrna <- as.matrix(Matrix::t(counts_ref[, probe_cells, drop = FALSE]))
# }

# message("Matrix handed to BayesPrism: ", nrow(scrna), " cells x ", ncol(scrna), " genes")

# message("Running cleanup.genes() ...")
# scrna.filtered <- cleanup.genes(input      = scrna,
#                                 input.type = "count.matrix",
#                                 species    = "hs",
#                                 gene.group = gene_group,
#                                 exp.cells  = exp_cells)
# message("After cleanup.genes(): ", ncol(scrna.filtered), " genes")

# message("Running select.gene.type(gene.type = 'protein_coding') ...")
# scrna.filtered.pc <- select.gene.type(scrna.filtered, gene.type = "protein_coding")

# genes_keep <- colnames(scrna.filtered.pc)
# message("After protein-coding selection: ", length(genes_keep), " genes")

# rm(scrna, scrna.filtered, scrna.filtered.pc, counts_ref); gc()

# if (extra_regex_cleanup) {
#   leftovers <- grep(extra_regex, genes_keep, value = TRUE)
#   if (length(leftovers) > 0) {
#     message("Additionally removing ", length(leftovers),
#             " MT/ribosomal genes missed by BayesPrism:")
#     print(leftovers)
#     genes_keep <- setdiff(genes_keep, leftovers)
#   } else {
#     message("No leftover MT/ribosomal genes after BayesPrism cleanup.")
#   }
# }

# genes_keep    <- intersect(rownames(ref), genes_keep)   # keep order
# genes_removed <- setdiff(rownames(ref), genes_keep)
# stopifnot(length(genes_keep) > 0)

# =====================================================================
# 5) Subset and verify
# =====================================================================

celltype_levels_before <- levels(ref[[celltype_col]][, 1])
n_cells_before         <- ncol(ref)
cell_names_before      <- colnames(ref)

ref <- subset(ref, features = genes_keep)

if (length(VariableFeatures(ref)) > 0) {
  VariableFeatures(ref) <- intersect(VariableFeatures(ref), genes_keep)
}
ref[[celltype_col]] <- factor(ref[[celltype_col]][, 1], levels = celltype_levels_before)
Idents(ref) <- ref[[celltype_col]][, 1]

stopifnot(inherits(ref, "Seurat"))
stopifnot(nrow(ref) == length(genes_keep))
stopifnot(ncol(ref) == n_cells_before)
stopifnot(identical(colnames(ref), cell_names_before))
stopifnot(identical(levels(ref[[celltype_col]][, 1]), celltype_levels_before))

message("Filtered reference: ", nrow(ref), " genes x ", ncol(ref), " cells")
message("Genes removed: ", length(genes_removed))

# chk <- rownames(ref)
# message("Remaining MT- genes: ",       sum(grepl("^MT-|^mt-", chk)))
# message("Remaining RPL/RPS genes: ",   sum(grepl("^RPL[0-9]|^RPS[0-9]", chk)))
# message("Remaining MRPL/MRPS genes: ", sum(grepl("^MRPL[0-9]|^MRPS[0-9]", chk)))
# message("MALAT1 present: ",            "MALAT1" %in% chk)
# message("XIST present: ",              "XIST" %in% chk)

print(table(ref[[celltype_col]][, 1]))

# =====================================================================
# 6) Save the filtered reference
# =====================================================================

write.csv(data.frame(gene = genes_removed),
          file = file.path(out_dir, "covid_ref_genes_removed_bayesprism.csv"),
          row.names = FALSE)
write.csv(data.frame(gene = genes_keep),
          file = file.path(out_dir, "covid_ref_genes_kept_bayesprism.csv"),
          row.names = FALSE)

# saved before the simulation so a failure downstream does not cost the
# whole cleanup run
saveRDS(ref, out_path)
message("Saved filtered reference: ", out_path)

# =====================================================================
# 7) Pseudo-bulk simulation
# =====================================================================

ct_counts <- table(ref[[celltype_col]][, 1])
message("n_bulk_samples = NULL -> ", length(ct_counts) * 1000,
        " samples will be generated (", length(ct_counts), " cell types x 1000)")

small_ct <- ct_counts[ct_counts < 100]
if (length(small_ct) > 0L) {
  message("Cell types with < 100 cells (thin support for 500-cell bulks):")
  print(small_ct)
}

health_bulk <- quasar_sim_bulk(
  ref,
  n_bulk_samples = NULL,
  cells_per_bulk = 500,
  cell_type_column = celltype_col,
  patient_id_column = 'donor_id',
  seet = 100,   # <- kept verbatim; see note, this is probably meant to be seed
  return_used_samples = TRUE,
  return_patient_metadata = TRUE,
  verbose = TRUE
)

pb_path <- file.path(out_dir, "train_healthy_pb.RDS")
saveRDS(health_bulk, pb_path)
message("Saved pseudo-bulk: ", pb_path)

message("Bulk matrix: ", nrow(health_bulk$bulk_expression_profiles),
        " genes x ", ncol(health_bulk$bulk_expression_profiles), " samples")
message("Proportions: ",
        paste(dim(health_bulk$ground_truth_proportions), collapse = " x "))