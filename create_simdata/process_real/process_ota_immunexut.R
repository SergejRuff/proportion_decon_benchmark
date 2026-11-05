## =====================================================================
## Ota et al. 2021 (Cell 184:3006) ImmuNexUT sorted-cell bulk RNA-seq
## (DDBJ GEA E-GEAD-397) as a deconvolution reference with the 18 Monaco
## cell types used for the GSE107011 (Monaco I) real-bulk task.
##
## Input : cov_data/ota_immunexut_E-GEAD-397/
##           counts/<subset>_count.txt  HTSeq counts, GRCh38/Gencode,
##                                      autosomal genes only (no X/Y/MT)
##           clinical_diagnosis_age_sex_v2.txt
## Output: cov_data/real_ref_ota.RDS  Seurat object, ONE COLUMN PER SORTED
##         SAMPLE (not single cells):
##   counts layer        raw counts, rows = gene symbols ("_" -> "-",
##                       duplicated symbols summed)
##   celltype            the 18 cell type names (factor, fixed order)
##   celltype_original   ImmuNexUT subset name
##   donor_id, disease, phase, age, sex
## Only healthy controls are kept (Monaco I donors are healthy).
## =====================================================================
rm(list = ls())

suppressPackageStartupMessages({
  library(Seurat)
  library(Matrix)
  library(data.table)
})

ota_dir      <- "/home/sergej/Schreibtisch/cov_data/ota_immunexut_E-GEAD-397"
out_rds      <- "/home/sergej/Schreibtisch/cov_data/real_ref_ota.RDS"
overwrite    <- FALSE
keep_disease <- "HC"

if (file.exists(out_rds) && !overwrite) stop("Output exists, set overwrite = TRUE: ", out_rds)

## ---------------------------------------------------------------------
## ImmuNexUT subset -> cell type of the deconvolution task
## ---------------------------------------------------------------------
## Names and order as in the DISSECT Monaco I table (and GSE107011 $fine_res_gt)
celltype_levels <- c("B Ex", "B NSM", "B Naive", "B SM",
                     "Monocytes C", "Monocytes I", "Monocytes NC",
                     "NK", "Neutrophils LD", "Plasmablasts",
                     "CD4 T Naive", "CD4 T Memory",
                     "CD8 T Naive", "CD8 T CM", "CD8 T EM", "CD8 T TE",
                     "mDC", "pDC")

ota_to_celltype <- c(
  Naive_B     = "B Naive",
  USM_B       = "B NSM",          # unswitched memory
  SM_B        = "B SM",
  DN_B        = "B Ex",           # IgD-CD27- double negative = Monaco "exhausted"
  Plasmablast = "Plasmablasts",
  Naive_CD4   = "CD4 T Naive",
  Naive_CD8   = "CD8 T Naive",
  CM_CD8      = "CD8 T CM",
  EM_CD8      = "CD8 T EM",
  TEMRA_CD8   = "CD8 T TE",
  NK          = "NK",
  pDC         = "pDC",
  mDC         = "mDC",
  CL_Mono     = "Monocytes C",
  Int_Mono    = "Monocytes I",
  NC_Mono     = "Monocytes NC",
  LDG         = "Neutrophils LD", # low-density granulocytes (PBMC fraction)
  ## CD4 T Memory = memory CD4 subsets + Tregs, as in the Monaco aggregate
  Mem_CD4     = "CD4 T Memory",
  Th1         = "CD4 T Memory",
  Th2         = "CD4 T Memory",
  Th17        = "CD4 T Memory",
  Tfh         = "CD4 T Memory",
  Fr_I_nTreg  = "CD4 T Memory",
  Fr_II_eTreg = "CD4 T Memory",
  Fr_III_T    = "CD4 T Memory"
)

excluded <- c(
  Mem_CD8    = "mixture of CM and EM CD8, overlaps two target types",
  CD16p_Mono = "mixture of intermediate and non-classical monocytes",
  Neu        = "normal-density neutrophils, not part of the PBMC fraction (LDG used instead)"
)

subsets_on_disk <- sub("_count\\.txt$", "", list.files(file.path(ota_dir, "counts"), pattern = "_count\\.txt$"))
stopifnot(setequal(unique(unname(ota_to_celltype)), celltype_levels),
          setequal(subsets_on_disk, c(names(ota_to_celltype), names(excluded))))

## ---------------------------------------------------------------------
## Read counts (healthy controls only)
## ---------------------------------------------------------------------
clin <- fread(file.path(ota_dir, "clinical_diagnosis_age_sex_v2.txt"))
stopifnot(!anyDuplicated(clin$id))

genes <- NULL
mats  <- list()
metas <- list()

for (st in names(ota_to_celltype)) {
  f  <- file.path(ota_dir, "counts", paste0(st, "_count.txt"))
  dt <- fread(f, sep = "\t", header = TRUE, check.names = FALSE)

  if (is.null(genes)) {
    genes <- dt[, .(Gene_id, Gene_name)]
  } else {
    stopifnot(identical(dt$Gene_id, genes$Gene_id))
  }

  donors <- setdiff(names(dt), c("Gene_id", "Gene_name"))
  dz     <- clin$disease[match(donors, clin$id)]
  stopifnot(!anyNA(dz))
  keep   <- donors[dz %in% keep_disease]

  m <- as.matrix(dt[, ..keep])
  stopifnot(is.numeric(m), !anyNA(m), all(m >= 0), all(m == round(m)))
  colnames(m) <- paste0(keep, "_", st)

  mats[[st]]  <- Matrix(m, sparse = TRUE)
  metas[[st]] <- data.frame(donor_id = keep, celltype_original = st,
                            celltype = unname(ota_to_celltype[st]),
                            row.names = colnames(m))
  message(st, ": ", length(donors), " samples, ", length(keep), " kept (", keep_disease, ")")
}

cnt_gene <- do.call(cbind, unname(mats))
md       <- do.call(rbind, unname(metas))
stopifnot(identical(colnames(cnt_gene), rownames(md)), !anyDuplicated(colnames(cnt_gene)))

## ---------------------------------------------------------------------
## Ensembl rows -> gene symbols (sum duplicated symbols)
## ---------------------------------------------------------------------
sym <- gsub("_", "-", genes$Gene_name, fixed = TRUE)   # Seurat disallows "_"
stopifnot(!anyNA(sym), all(nzchar(sym)))
agg <- fac2sparse(factor(sym, levels = unique(sym)))   # symbols x Ensembl genes
cnt <- agg %*% cnt_gene
cnt <- as(cnt, "CsparseMatrix")
stopifnot(isTRUE(all.equal(unname(Matrix::colSums(cnt)), unname(Matrix::colSums(cnt_gene)))))
message("Genes: ", nrow(cnt_gene), " Ensembl -> ", nrow(cnt), " symbols")

## ---------------------------------------------------------------------
## Metadata and object
## ---------------------------------------------------------------------
cl <- clin[match(md$donor_id, clin$id)]
md$disease  <- cl$disease
md$phase    <- cl$Phase
md$age      <- cl$age
md$sex      <- cl$sex
md$celltype <- factor(md$celltype, levels = celltype_levels)

obj <- CreateSeuratObject(counts = cnt, meta.data = md, assay = "RNA",
                          project = "ImmuNexUT_Ota2021", min.cells = 0, min.features = 0)
Idents(obj) <- obj$celltype

ensembl_map <- data.frame(gene_id = genes$Gene_id, gene_name = genes$Gene_name, symbol = sym)

obj@misc$ota_info <- list(
  source          = "Ota et al. 2021 Cell 184:3006 (ImmuNexUT); DDBJ GEA E-GEAD-397 (unrestricted access)",
  url             = "https://ddbj.nig.ac.jp/public/ddbj_database/gea/experiment/E-GEAD-000/E-GEAD-397/",
  md5             = c(processed_zip = "8255d3aa3c0ccb6f703bd98d8593ffe7",
                      count_tar     = "d8f1d3af683d4d362671be16ca3ceab9"),
  data_type       = "bulk RNA-seq of FACS-sorted subsets (neutrophils/LDG by MACS), SMART-seq v4, HTSeq counts; one column = one sorted sample",
  genes_note      = "autosomal genes only (no chrX/chrY/chrM genes, e.g. FOXP3, XIST, CD40LG absent)",
  donors_kept     = keep_disease,
  ota_to_celltype = ota_to_celltype,
  excluded        = excluded,
  ensembl_map     = ensembl_map,
  date            = as.character(Sys.Date())
)

## ---------------------------------------------------------------------
## Report
## ---------------------------------------------------------------------
options(width = 200)
cat("\n=== samples per cell type ===\n");       print(table(obj$celltype))
cat("\n=== cell type x ImmuNexUT subset ===\n"); print(table(obj$celltype_original, obj$celltype)[names(ota_to_celltype), ])
cat("\n=== cell type x phase ===\n");           print(table(obj$celltype, obj$phase))
donor_sex <- table(clin$sex[clin$id %in% unique(obj$donor_id)])
cat("\nDonors:", length(unique(obj$donor_id)), "| sex:", paste(names(donor_sex), donor_sex, collapse = " "), "\n")
cat("Library size (M) median by type:\n")
print(round(tapply(Matrix::colSums(cnt), obj$celltype, median) / 1e6, 1))

## ---------------------------------------------------------------------
## Save and verify
## ---------------------------------------------------------------------
saveRDS(obj, out_rds)

out <- readRDS(out_rds)
stopifnot(
  identical(LayerData(out, assay = "RNA", layer = "counts"), cnt),
  identical(levels(out$celltype), celltype_levels),
  all(table(out$celltype) > 0),
  identical(as.character(out$celltype), as.character(md$celltype)),
  identical(unname(out$donor_id), md$donor_id),
  identical(colnames(out), rownames(md))
)
message("Saved and verified: ", out_rds, " (", nrow(out), " genes x ", ncol(out), " samples, ",
        nlevels(out$celltype), " cell types)")
