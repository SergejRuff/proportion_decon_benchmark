## =====================================================================
## Add the 18-cell-type flow cytometry ground truth (Monaco et al. 2019,
## mmc7 sheet 1 = GSE107011 "S13 cohort") to GSE107011.rds as $fine_res_gt.
##
## fine_res_gt: data.frame, samples x 18 cell types, fraction of total PBMCs
## (= mmc7 percentage / 100, same scale as $ground_truth_proportions).
## Rows are in the order of colnames($bulk_expression_profiles). No residual
## column: rows sum to < 1 because MAIT, gd T, basophils, progenitors and
## ungated events are not among the 18 types.
## All other list elements are left untouched.
## =====================================================================
rm(list = ls())

suppressPackageStartupMessages(library(readxl))

data_dir  <- "/home/sergej/Schreibtisch/program/10_compare_deconvolution_methods/analysis/data_derived/real_bulk_pbmc_8k/bulk/rds_files"
rds_path  <- file.path(data_dir, "GSE107011.rds")
xlsx_path <- file.path(data_dir, "mmc7(1).xlsx")
overwrite <- FALSE

## target name -> mmc7 column (CD4 T Memory = mmc7 aggregate "T CD4 Memory"
## = Tfh + Th1 + Th1/Th17 + Th17 + Th2 + Tregs + T CD4 TE)
fine_map <- c(
  "B Ex"           = "B Ex",
  "B NSM"          = "B NSM",
  "B Naive"        = "B Naive",
  "B SM"           = "B SM",
  "Monocytes C"    = "Monocytes C",
  "Monocytes I"    = "Monocytes I",
  "Monocytes NC"   = "Monocytes NC",
  "NK"             = "NK",
  "Neutrophils LD" = "Neutrophils LD",
  "Plasmablasts"   = "Plasmablasts",
  "CD4 T Naive"    = "T CD4 Naive",
  "CD4 T Memory"   = "T CD4 Memory",
  "CD8 T Naive"    = "T CD8 Naive",
  "CD8 T CM"       = "T CD8 CM",
  "CD8 T EM"       = "T CD8 EM",
  "CD8 T TE"       = "T CD8 TE",
  "mDC"            = "mDCs",
  "pDC"            = "pDCs"
)

bulk <- readRDS(rds_path)
stopifnot(is.list(bulk), "bulk_expression_profiles" %in% names(bulk))
if ("fine_res_gt" %in% names(bulk) && !overwrite) stop("$fine_res_gt already exists, set overwrite = TRUE")

stopifnot(excel_sheets(xlsx_path)[1] == "GSE107019 (Our S13 cohort)")
x <- as.data.frame(read_excel(xlsx_path, sheet = 1, skip = 1, .name_repair = "minimal"))
stopifnot(colnames(x)[1] == "Sample Name",
          all(sapply(fine_map, function(cn) sum(colnames(x) == cn) == 1)))

## sanity: the mmc7 "T CD4 Memory" aggregate is the sum of its 7 subsets
cd4_parts <- c("Tfh", "Th1", "Th1/Th17", "Th17", "Th2", "Tregs", "T CD4 TE")
stopifnot(max(abs(rowSums(x[, cd4_parts]) - x[["T CD4 Memory"]])) < 0.01)

samples <- colnames(bulk$bulk_expression_profiles)
stopifnot(setequal(samples, x[["Sample Name"]]), !anyDuplicated(x[["Sample Name"]]))
x <- x[match(samples, x[["Sample Name"]]), ]

fine_res_gt <- as.data.frame(lapply(fine_map, function(cn) as.numeric(x[[cn]]) / 100),
                             check.names = FALSE, row.names = samples)
stopifnot(identical(colnames(fine_res_gt), names(fine_map)),
          !anyNA(fine_res_gt), all(fine_res_gt >= 0), all(rowSums(fine_res_gt) <= 1))

## keep rows aligned with the existing ground truth as well
if (!is.null(rownames(bulk$ground_truth_proportions))) {
  stopifnot(identical(rownames(bulk$ground_truth_proportions), samples))
}

bulk$fine_res_gt <- fine_res_gt

## ---------------------------------------------------------------------
## Save (with backup) and verify
## ---------------------------------------------------------------------
backup <- file.path(tempdir(), "GSE107011_before_fine_res_gt.rds")
file.copy(rds_path, backup, overwrite = TRUE)
orig <- readRDS(backup)

saveRDS(bulk, rds_path)

out <- readRDS(rds_path)
x_chk <- as.data.frame(read_excel(xlsx_path, sheet = 1, skip = 1, .name_repair = "minimal"))
x_chk <- x_chk[match(rownames(out$fine_res_gt), x_chk[["Sample Name"]]), ]
stopifnot(
  identical(names(out), c(names(orig), "fine_res_gt")),
  all(sapply(names(orig), function(n) identical(out[[n]], orig[[n]]))),
  identical(rownames(out$fine_res_gt), colnames(out$bulk_expression_profiles)),
  all(sapply(names(fine_map), function(ct)
    isTRUE(all.equal(out$fine_res_gt[[ct]], as.numeric(x_chk[[fine_map[[ct]]]]) / 100))))
)

options(width = 200)
print(round(out$fine_res_gt, 4))
cat("\nRow sums (fraction of PBMCs covered by the 18 types):",
    paste(round(range(rowSums(out$fine_res_gt)), 3), collapse = " - "), "\n")
message("Saved and verified: ", rds_path, " (other elements unchanged)")
