rm(list = ls())

library(Seurat)
library(Matrix)
library(BayesPrism)

quasar <- list.files(
  "/home/sergej/Schreibtisch/program/quasar/R/",
  full.names = TRUE)
invisible(lapply(quasar, source))

ensure_dir <- function(path) {
  if (!dir.exists(path)) {
    dir.create(path, recursive = TRUE)
    message("Folder created: ", path)
  } else {
    message("Folder already exists: ", path)
  }
}

base_dir <- "/home/sergej/Schreibtisch/program/10_compare_deconvolution_methods/analysis/data_derived/real_bulk_pbmc_8k"

ref_path <- file.path(base_dir, "ref/processed_seurat/pbmc6k_8k_10k_combined_processed.rds")
out_dir  <- file.path(base_dir, "ref/processed_seurat/filtered")

ensure_dir(out_dir)

if (!file.exists(ref_path)) {
  stop("Reference file does not exist:\n", ref_path)
}

# =====================================================================
# 1) Reference
# =====================================================================

message("Reading reference: ", ref_path)

healthy_only <- readRDS(ref_path)

healthy_only <- subset(healthy_only, subset = celltype != "Dendritics")
healthy_only$celltype <- droplevels(healthy_only$celltype)


message("Reference: ", nrow(healthy_only), " genes x ", ncol(healthy_only), " cells")
print(table(healthy_only$celltype))
print(table(healthy_only$donor_id))

# =====================================================================
# 1b) BayesPrism gene cleanup on the reference
#     - Rb / Mrp / other_Rb / MALAT1 / chrM / chrX / chrY
#     - protein-coding genes only
#     Runs BEFORE quasar_sim_bulk(), so the simulated bulk is built
#     from the filtered gene set as well.
# =====================================================================

assay_use   <- DefaultAssay(healthy_only)
# gene_group  <- c("Rb", "Mrp", "MALAT1", "other_Rb", "chrM", "chrX", "chrY")

# # 0 = no expression-based filtering inside cleanup.genes()
# exp_cells   <- 0


# extra_regex_cleanup <- TRUE
# extra_regex <- "^MT-|^mt-|^MTRNR|^RPL[0-9]|^RPS[0-9]|^MRPL[0-9]|^MRPS[0-9]"

# # max dense matrix size (GB) we are willing to build for cleanup.genes()
# max_dense_gb <- 8

get_counts <- function(obj, assay = "RNA") {
  tryCatch(
    SeuratObject::LayerData(obj, assay = assay, layer = "counts"),
    error = function(e) GetAssayData(obj, assay = assay, slot = "counts")
  )
}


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

healthy_only <- collapse_case_dups(healthy_only, method = "sum")
stopifnot(!any(duplicated(toupper(rownames(healthy_only)))))

counts_ref <- get_counts(healthy_only, assay_use)   # genes x cells (sparse)
stopifnot(!is.null(rownames(counts_ref)))

# BayesPrism matches on gene symbols / ENSEMBL IDs - warn if these look wrong
if (mean(grepl("^ENSG[0-9]+", rownames(counts_ref))) > 0.5) {
  warning("Reference rownames look like ENSEMBL IDs. cleanup.genes()/select.gene.type() ",
          "handle these, but check the retained gene count before trusting the result.")
}

n_genes <- nrow(counts_ref)
n_cells <- ncol(counts_ref)
est_gb  <- n_genes * n_cells * 8 / 1e9
message(sprintf("Dense matrix would be %.1f GB (%d genes x %d cells)",
                est_gb, n_genes, n_cells))

if (est_gb <= max_dense_gb) {
  scrna <- as.matrix(Matrix::t(counts_ref))                 # cells x genes
} else {
  if (exp_cells != 0) {
    stop("Matrix too large for a dense conversion but exp_cells != 0. ",
         "Set exp_cells <- 0 or raise max_dense_gb.")
  }
  # draw the probe cells without disturbing the RNG stream used downstream
  rng_state <- if (exists(".Random.seed", envir = .GlobalEnv)) {
    get(".Random.seed", envir = .GlobalEnv)
  } else NULL
  probe_cells <- sample(colnames(counts_ref), min(500L, n_cells))
  if (!is.null(rng_state)) assign(".Random.seed", rng_state, envir = .GlobalEnv)
  message("Too large -> using a probe matrix of ", length(probe_cells),
          " cells (all genes) for gene selection.")
  scrna <- as.matrix(Matrix::t(counts_ref[, probe_cells, drop = FALSE]))
}

message("Matrix handed to BayesPrism: ", nrow(scrna), " cells x ", ncol(scrna), " genes")

message("Running cleanup.genes() ...")
scrna.filtered <- cleanup.genes(input      = scrna,
                                input.type = "count.matrix",
                                species    = "hs",
                                gene.group = gene_group,
                                exp.cells  = exp_cells)
message("After cleanup.genes(): ", ncol(scrna.filtered), " genes")

message("Running select.gene.type(gene.type = 'protein_coding') ...")
scrna.filtered.pc <- select.gene.type(scrna.filtered, gene.type = "protein_coding")

genes_keep <- colnames(scrna.filtered.pc)
message("After protein-coding selection: ", length(genes_keep), " genes")

rm(scrna, scrna.filtered, scrna.filtered.pc, counts_ref); gc()

if (extra_regex_cleanup) {
  leftovers <- grep(extra_regex, genes_keep, value = TRUE)
  if (length(leftovers) > 0) {
    message("Additionally removing ", length(leftovers),
            " MT/ribosomal genes missed by BayesPrism:")
    print(leftovers)
    genes_keep <- setdiff(genes_keep, leftovers)
  } else {
    message("No leftover MT/ribosomal genes after BayesPrism cleanup.")
  }
}

genes_keep    <- intersect(rownames(healthy_only), genes_keep)  # keep order
genes_removed <- setdiff(rownames(healthy_only), genes_keep)
stopifnot(length(genes_keep) > 0)

celltype_levels_before <- levels(healthy_only$celltype)
n_cells_before         <- ncol(healthy_only)
cell_names_before      <- colnames(healthy_only)

healthy_only <- subset(healthy_only, features = genes_keep)

if (length(VariableFeatures(healthy_only)) > 0) {
  VariableFeatures(healthy_only) <- intersect(VariableFeatures(healthy_only), genes_keep)
}
healthy_only$celltype <- factor(healthy_only$celltype, levels = celltype_levels_before)
Idents(healthy_only) <- healthy_only$celltype

stopifnot(inherits(healthy_only, "Seurat"))
stopifnot(nrow(healthy_only) == length(genes_keep))
stopifnot(ncol(healthy_only) == n_cells_before)
stopifnot(identical(colnames(healthy_only), cell_names_before))
stopifnot(identical(levels(healthy_only$celltype), celltype_levels_before))

message("Filtered reference: ", nrow(healthy_only), " genes x ", ncol(healthy_only), " cells")
message("Genes removed: ", length(genes_removed))

# chk <- rownames(healthy_only)
# message("Remaining MT- genes: ",       sum(grepl("^MT-|^mt-", chk)))
# message("Remaining RPL/RPS genes: ",   sum(grepl("^RPL[0-9]|^RPS[0-9]", chk)))
# message("Remaining MRPL/MRPS genes: ", sum(grepl("^MRPL[0-9]|^MRPS[0-9]", chk)))
# message("MALAT1 present: ",            "MALAT1" %in% chk)
# message("XIST present: ",              "XIST" %in% chk)

print(table(healthy_only$celltype))

write.csv(data.frame(gene = genes_removed),
          file = file.path(out_dir, "pbmc_ref_genes_removed_bayesprism.csv"),
          row.names = FALSE)
write.csv(data.frame(gene = genes_keep),
          file = file.path(out_dir, "pbmc_ref_genes_kept_bayesprism.csv"),
          row.names = FALSE)

# saved before the simulation so a failure downstream does not cost the
# whole cleanup run
ref_out_rds <- file.path(out_dir, "pbmc_ref_filtered.RDS")
saveRDS(healthy_only, ref_out_rds)
message("Saved filtered reference: ", ref_out_rds)

# =====================================================================
# 2) Pseudo-bulk simulation
# =====================================================================

ct_counts <- table(healthy_only$celltype)
message("n_bulk_samples = NULL -> ", length(ct_counts) * 1000,
        " samples will be generated (", length(ct_counts), " cell types x 1000)")

small_ct <- ct_counts[ct_counts < 100]
if (length(small_ct) > 0L) {
  message("Cell types with < 100 cells (thin support for 500-cell bulks):")
  print(small_ct)
}

health_bulk <- quasar_sim_bulk(
  healthy_only,
  n_bulk_samples = NULL,
  cells_per_bulk = 500,
  cell_type_column = 'celltype',
  patient_id_column = 'donor_id',
  seet = 100,  
  return_used_samples = TRUE,
  return_patient_metadata = TRUE,
  verbose = TRUE
)

pb_out_rds <- file.path(out_dir, "pbmc_healthy_pb.RDS")
saveRDS(health_bulk, pb_out_rds)
message("Saved pseudo-bulk RDS: ", pb_out_rds)

rm(healthy_only); gc()

# =====================================================================
# 3) Export helper
# =====================================================================

export_bulk_h5ad <- function(bulk, output_file, label) {

  if (!"bulk_expression_profiles" %in% names(bulk)) {
    stop("Object does not contain 'bulk_expression_profiles': ", label)
  }

  if (!"ground_truth_proportions" %in% names(bulk)) {
    stop("Object does not contain 'ground_truth_proportions': ", label)
  }

  bulk_mat <- bulk$bulk_expression_profiles

  if (is.null(colnames(bulk_mat))) {
    stop("Bulk matrix has no sample names: ", label)
  }

  bulk_obs <- data.frame(
    sample = colnames(bulk_mat),
    row.names = colnames(bulk_mat),
    check.names = FALSE
  )

  prop_mat <- as.matrix(bulk$ground_truth_proportions)

  if (nrow(prop_mat) != ncol(bulk_mat)) {
    if (ncol(prop_mat) == ncol(bulk_mat)) {
      prop_mat <- t(prop_mat)
    } else {
      stop(
        "ground_truth_proportions dimensions do not match bulk samples in: ",
        label,
        "\nExpected rows or columns = ", ncol(bulk_mat),
        ", but got ", nrow(prop_mat), " x ", ncol(prop_mat)
      )
    }
  }

  if (!is.null(rownames(prop_mat))) {
    if (!all(colnames(bulk_mat) %in% rownames(prop_mat))) {
      stop("Not all bulk sample names are present in ground_truth_proportions rownames: ",
           label)
    }
    prop_mat <- prop_mat[colnames(bulk_mat), , drop = FALSE]
  }

  rownames(prop_mat) <- colnames(bulk_mat)

  if (is.null(colnames(prop_mat))) {
    colnames(prop_mat) <- paste0("prop_", seq_len(ncol(prop_mat)))
  }

  message("Bulk matrix: ", nrow(bulk_mat), " genes x ", ncol(bulk_mat), " samples")
  message("Proportions: ", nrow(prop_mat), " samples x ", ncol(prop_mat), " cell types")
  message("Cell types: ", paste(colnames(prop_mat), collapse = ", "))

  quasar_h5adexporter(
    object = bulk_mat,
    filename = output_file,
    obs = bulk_obs,
    fractions = prop_mat,
    fractions_to = "obs",
    bulk_orientation = "genes_x_samples",
    overwrite = TRUE
  )

  message("Exported: ", output_file)
  invisible(dim(bulk_mat))
}

# =====================================================================
# 4) Export the pseudo-bulk
# =====================================================================

message("\n=== pbmc_healthy_pb ===")

export_bulk_h5ad(
  bulk = health_bulk,
  output_file = file.path(out_dir, "pbmc_healthy_pb.h5ad"),
  label = "pbmc_healthy_pb"
)

rm(health_bulk); gc()

message("\nFinished. Output in: ", out_dir)