## =====================================================================
## PBMC 6k / 8k / 10k single-cell reference
## Faithful R/Seurat reimplementation of the scanpy processing pipeline
## (filtering thresholds, HVG cutoffs, regress-out, scale, PCA/UMAP,
##  clustering resolution & algorithm are matched per dataset).
##
## ONE deliberate divergence: the scanpy script labels clusters by their
## INDEX (new_celltypes[0] -> cluster 0, ...). That mapping is tied to
## scanpy's exact clustering and does NOT transfer to Seurat (different
## PCA / graph / community detection -> different cluster count & order).
## Copying those index vectors into Seurat scrambles the labels. Instead
## we annotate by MARKER IDENTITY using the same genes the violin plots
## use, which is order-independent and reproduces the same cell types.
## =====================================================================

rm(list = ls())
suppressPackageStartupMessages({
  library(Seurat)
  library(tidyverse)
  library(Matrix)
  library(patchwork)
})
set.seed(666)

## ---------------------------------------------------------------------
## Paths
## ---------------------------------------------------------------------
ref_dir      <- "/home/sergej/Schreibtisch/program/10_compare_deconvolution_methods/analysis/data_derived/real_bulk_pbmc_8k/ref/"
out_obj_dir  <- file.path(ref_dir, "processed_seurat")
out_plot_dir <- file.path(ref_dir, "plots")
dir.create(out_obj_dir,  showWarnings = FALSE, recursive = TRUE)
dir.create(out_plot_dir, showWarnings = FALSE, recursive = TRUE)

## NOTE on the "Dendritics" string: the scanpy script writes "Dendritics"
## (capital D). Your bulk ground-truth labels must use the SAME spelling/
## casing, otherwise the name-based alignment in the metrics step will
## silently mismatch. Change this vector if your ground truth differs.
celltype_levels <- c("Bcells", "CD4Tcells", "CD8Tcells",
                     "Monocytes", "NK", "Dendritics", "Unknown")

## Markers used for annotation (same genes as the scanpy violin plots).
## CD3D/CD3E added to separate T cells from NK robustly.
marker_sets <- list(
  Bcells     = c("MS4A1", "CD79A", "CD79B"),
  CD4Tcells  = c("CD3D", "CD3E", "CD4", "IL7R"),
  CD8Tcells  = c("CD3D", "CD3E", "CD8A", "CD8B"),
  NK         = c("GNLY", "NKG7", "KLRD1"),
  Monocytes  = c("CD14", "LYZ", "FCGR3A"),
  Dendritics = c("FCER1A", "CST3", "CLEC4C")
)

## Genes for the stacked violin plot (mirrors the scanpy 10k violin call).
violin_genes <- c("MS4A1", "CD8A", "CD8B", "CD4", "IL7R", "CLEC4C",
                  "GNLY", "NKG7", "FCER1A", "CST3", "CD14", "LYZ", "FCGR3A")

## ---------------------------------------------------------------------
## Per-dataset config (matches the scanpy thresholds / clustering)
##   6k : leiden  res 1.5 ; nGenes < 2000 ; nCounts < 6000
##   8k : louvain res 0.5 ; nGenes < 3000 ; nCounts < 13000
##   10k: louvain res 1.0 ; nGenes < 3000 ; nCounts < 13000
## Seurat algorithm: 1 = Louvain, 4 = Leiden (needs leidenalg via reticulate)
## ---------------------------------------------------------------------
configs <- list(
  pbmc6k  = list(dir = file.path(ref_dir, "pbmc6k"),
                 max_nFeature = 2000, max_nCount = 6000,
                 algo = 4,  resolution = 1.5),
  pbmc8k  = list(dir = file.path(ref_dir, "pbmc8k"),
                 max_nFeature = 3000, max_nCount = 13000,
                 algo = 1,  resolution = 0.5),
  pbmc10k = list(dir = file.path(ref_dir, "pbmc10k"),
                 max_nFeature = 3000, max_nCount = 13000,
                 algo = 1,  resolution = 1.0)
)

## ---------------------------------------------------------------------
## MEX reader (handles genes.tsv [6k/8k, v2 hg19] OR features.tsv [10k, v3])
## 10x matrix.mtx is genes x cells -> no transpose needed for Seurat.
## Gene symbols = column 2, made unique (matches var_names_make_unique()).
## ---------------------------------------------------------------------
read_mex_any <- function(data_dir) {
  mtx  <- list.files(data_dir, pattern = "^matrix\\.mtx(\\.gz)?$",          full.names = TRUE)[1]
  feat <- list.files(data_dir, pattern = "^(genes|features)\\.tsv(\\.gz)?$", full.names = TRUE)[1]
  bc   <- list.files(data_dir, pattern = "^barcodes\\.tsv(\\.gz)?$",         full.names = TRUE)[1]
  stopifnot(!is.na(mtx), !is.na(feat), !is.na(bc))

  m        <- Matrix::readMM(mtx)
  genes    <- read.delim(feat, header = FALSE, stringsAsFactors = FALSE)
  barcodes <- read.delim(bc,   header = FALSE, stringsAsFactors = FALSE)

  gsym <- if (ncol(genes) >= 2) genes[[2]] else genes[[1]]
  rownames(m) <- make.unique(as.character(gsym))
  colnames(m) <- barcodes[[1]]
  as(m, "CsparseMatrix")
}

## ---------------------------------------------------------------------
## Marker-based, cluster-order-INDEPENDENT annotation.
## For each cluster: z-score mean expression of each marker across
## clusters, average within each cell-type's marker set, take argmax.
## A cluster that is not above-average for ANY type -> "Unknown"
## (reproduces the Unknown bucket present in 6k/10k).
## ---------------------------------------------------------------------
annotate_clusters <- function(obj, marker_sets, score_min = 0) {
  clust_levels <- levels(obj$seurat_clusters)
  avg <- AverageExpression(obj, assays = "RNA", layer = "data",
                           group.by = "seurat_clusters", verbose = FALSE)$RNA
  avg <- as.matrix(avg)                          # genes x clusters, columns in level order
  ## AverageExpression prefixes numeric ids with 'g'; columns are returned in
  ## factor-level order, so realign names to the true cluster ids by position.
  stopifnot(ncol(avg) == length(clust_levels))
  colnames(avg) <- clust_levels
  z   <- t(scale(t(avg)))                         # z-score each gene across clusters
  z[is.na(z)] <- 0

  type_scores <- sapply(names(marker_sets), function(ct) {
    g <- intersect(marker_sets[[ct]], rownames(z))
    if (length(g) == 0) return(rep(NA_real_, ncol(z)))
    colMeans(z[g, , drop = FALSE])
  })
  rownames(type_scores) <- colnames(z)           # cluster ids

  labels <- apply(type_scores, 1, function(s) {
    if (all(is.na(s)) || max(s, na.rm = TRUE) <= score_min) return("Unknown")
    names(s)[which.max(s)]
  })
  list(labels = labels, scores = round(type_scores, 3))
}

## ---------------------------------------------------------------------
## Process one dataset end to end
## ---------------------------------------------------------------------
process_one <- function(name, cfg) {
  message("\n==================  ", name, "  ==================")
  counts <- read_mex_any(cfg$dir)

  ## --- filter cells (min 500 genes), then genes (>=5 cells): scanpy order
  obj <- CreateSeuratObject(counts = counts, project = name, min.features = 500)
  keep_genes <- Matrix::rowSums(LayerData(obj[["RNA"]], layer = "counts") > 0) >= 5
  obj <- subset(obj, features = rownames(obj)[keep_genes])

  ## --- upper-bound QC (scanpy: n_genes < X, n_counts < Y) -> remove doublets
  obj <- subset(obj, subset = nFeature_RNA < cfg$max_nFeature &
                              nCount_RNA  < cfg$max_nCount)
  message("cells after QC: ", ncol(obj), " | genes: ", nrow(obj))

  ## --- normalize -> HVG (Seurat mean.var.plot == scanpy filter_genes_dispersion
  ##     'seurat' flavor with these exact cutoffs) -> regress nCount -> scale
  obj <- NormalizeData(obj, normalization.method = "LogNormalize",
                       scale.factor = 1e4, verbose = FALSE)
  obj <- FindVariableFeatures(obj, selection.method = "mean.var.plot",
                              mean.cutoff = c(0.0125, 3),
                              dispersion.cutoff = c(0.5, Inf), verbose = FALSE)
  message("variable features: ", length(VariableFeatures(obj)))
  obj <- ScaleData(obj, vars.to.regress = "nCount_RNA",
                   features = VariableFeatures(obj), verbose = FALSE)

  ## --- PCA (scanpy fell back to 50 comps) -> neighbors -> UMAP -> cluster
  npcs <- min(50, length(VariableFeatures(obj)) - 1)
  obj  <- RunPCA(obj, features = VariableFeatures(obj), npcs = npcs, verbose = FALSE)
  obj  <- FindNeighbors(obj, dims = 1:npcs, verbose = FALSE)
  obj  <- RunUMAP(obj, dims = 1:npcs, verbose = FALSE)

  obj <- tryCatch(
    FindClusters(obj, resolution = cfg$resolution, algorithm = cfg$algo,
                 random.seed = 1, verbose = FALSE),
    error = function(e) {
      if (cfg$algo == 4) {
        message("Leiden (algorithm=4) failed (", conditionMessage(e),
                "); falling back to Louvain (algorithm=1).")
        FindClusters(obj, resolution = cfg$resolution, algorithm = 1,
                     random.seed = 1, verbose = FALSE)
      } else stop(e)
    }
  )
  message("clusters found: ", nlevels(obj$seurat_clusters))

  ## --- marker-based annotation (NOT by cluster index) ---
  ann <- annotate_clusters(obj, marker_sets)
  message("cluster -> type scores (rows = clusters):")
  print(ann$scores)
  message("assigned labels per cluster:")
  print(ann$labels)

  obj$celltype <- factor(unname(ann$labels[as.character(obj$seurat_clusters)]),
                         levels = celltype_levels)
  obj$donor_id <- name
  stopifnot(sum(is.na(obj$celltype)) == 0)

  ## --- plots (saved as .rds per dataset) ---
  pdir <- file.path(out_plot_dir, name)
  dir.create(pdir, showWarnings = FALSE, recursive = TRUE)

  p_umap <- (DimPlot(obj, group.by = "seurat_clusters", label = TRUE, repel = TRUE) +
               ggtitle(paste0(name, " — clusters"))) |
            (DimPlot(obj, group.by = "celltype", label = TRUE, repel = TRUE) +
               ggtitle(paste0(name, " — celltype")))

  vg     <- intersect(violin_genes, rownames(obj))
  p_vln  <- VlnPlot(obj, features = vg, stack = TRUE, flip = TRUE,
                    group.by = "seurat_clusters") +
            ggtitle(paste0(name, " — markers by cluster"))

  saveRDS(p_umap, file.path(pdir, paste0(name, "_umap.rds")))
  saveRDS(p_vln,  file.path(pdir, paste0(name, "_stacked_violin.rds")))
  ## also drop PNGs for quick eyeballing (comment out if undesired)
  ggsave(file.path(pdir, paste0(name, "_umap.png")),            p_umap, width = 12, height = 5)
  ggsave(file.path(pdir, paste0(name, "_stacked_violin.png")),  p_vln,  width = 8,  height = 9)

  ## --- save processed object ---
  saveRDS(obj, file.path(out_obj_dir, paste0(name, "_processed.rds")))
  obj
}

## ---------------------------------------------------------------------
## Run all three
## ---------------------------------------------------------------------
objs <- lapply(names(configs), function(n) process_one(n, configs[[n]]))
names(objs) <- names(configs)

## ---------------------------------------------------------------------
## Combine: merge -> donor_id -> JoinLayers -> single "celltype" column
## (raw counts are preserved in the counts layer for MuSiC/Scaden)
## ---------------------------------------------------------------------
combined <- merge(objs[[1]], y = objs[-1],
                  add.cell.ids = names(objs),
                  project = "pbmc_6k_8k_10k")

combined$donor_id <- combined$orig.ident                 # = pbmc6k / pbmc8k / pbmc10k
combined <- JoinLayers(combined, assay = "RNA")          # single counts/data layer
combined$celltype <- factor(as.character(combined$celltype), levels = celltype_levels)

message("\nLayers after join: ", paste(Layers(combined[["RNA"]]), collapse = ", "))
print(table(combined$donor_id, combined$celltype, useNA = "ifany"))
stopifnot(sum(is.na(combined$celltype)) == 0)

saveRDS(combined, file.path(out_obj_dir, "pbmc6k_8k_10k_combined_processed.rds"))

message("\nDONE. Objects -> ", out_obj_dir, "\nPlots -> ", out_plot_dir)