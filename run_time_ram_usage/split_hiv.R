#!/usr/bin/env Rscript
# =============================================================================
# split_hiv.R
#
# Splits HIV_blood_processed.rds by donor into a training reference and a test
# object. Donors are split 50/50 within each disease group, so no donor is in
# both halves. Only cell types present in both halves are kept, so training and
# test pseudobulks share one cell-type space.
#
#   Rscript split_hiv.R
# =============================================================================

rm(list = ls())

suppressPackageStartupMessages({
  library(Seurat)
  library(Matrix)
})

source("time_ram_config.R")

SPLIT_SEED <- 666L

dir.create(TR_DATA, recursive = TRUE, showWarnings = FALSE)

cat("reading", HIV_FILE, "\n")
hiv <- readRDS(HIV_FILE)

meta <- hiv[[]]
for (col in c(CELLTYPE_COLUMN, PATIENT_COLUMN)) {
  if (!col %in% colnames(meta)) stop("metadata has no column '", col, "'")
}

cat(sprintf("%d genes x %d cells\n", nrow(hiv), ncol(hiv)))
cat("\ncells per cell type:\n")
print(sort(table(meta[[CELLTYPE_COLUMN]]), decreasing = TRUE))

# ---- donor split ------------------------------------------------------------
donors <- unique(data.frame(
  donor   = as.character(meta[[PATIENT_COLUMN]]),
  stratum = if ("disease" %in% colnames(meta)) as.character(meta$disease) else "all",
  stringsAsFactors = FALSE
))
if (anyDuplicated(donors$donor)) stop("a donor appears in more than one disease group")

set.seed(SPLIT_SEED)
train_donors <- unlist(lapply(split(donors$donor, donors$stratum), function(d) {
  d[sample.int(length(d), round(length(d) / 2))]
}), use.names = FALSE)
test_donors <- setdiff(donors$donor, train_donors)

if (length(train_donors) < 2L || length(test_donors) < 1L)
  stop("need at least 2 training donors and 1 test donor")

cat("\ndonors per split:\n")
print(table(split   = ifelse(donors$donor %in% train_donors, "train", "test"),
            stratum = donors$stratum))

donor_of_cell <- as.character(meta[[PATIENT_COLUMN]])
train <- hiv[, donor_of_cell %in% train_donors]
test  <- hiv[, donor_of_cell %in% test_donors]
rm(hiv); invisible(gc())

# ---- shared cell types ------------------------------------------------------
ct_train <- as.character(train[[CELLTYPE_COLUMN]][, 1])
ct_test  <- as.character(test[[CELLTYPE_COLUMN]][, 1])
shared   <- sort(intersect(unique(ct_train), unique(ct_test)))
dropped  <- setdiff(union(ct_train, ct_test), shared)

if (length(dropped)) {
  cat("\ndropping cell types missing from one split:", paste(dropped, collapse = ", "), "\n")
  train <- train[, ct_train %in% shared]
  test  <- test[,  ct_test  %in% shared]
}

for (obj_name in c("train", "test")) {
  obj <- get(obj_name)
  obj[[CELLTYPE_COLUMN]] <- factor(as.character(obj[[CELLTYPE_COLUMN]][, 1]), levels = shared)
  assign(obj_name, obj)
}

cat("\ncells per cell type and split:\n")
print(cbind(train = table(train[[CELLTYPE_COLUMN]][, 1]),
            test  = table(test[[CELLTYPE_COLUMN]][, 1])))

cat(sprintf("\ntrain: %d cells from %d donors | test: %d cells from %d donors\n",
            ncol(train), length(train_donors), ncol(test), length(test_donors)))

# ---- export -----------------------------------------------------------------
saveRDS(train, SC_TRAIN_FILE)
saveRDS(test,  SC_TEST_FILE)

write.table(
  data.frame(donor = donors$donor, stratum = donors$stratum,
             split = ifelse(donors$donor %in% train_donors, "train", "test")),
  file.path(TR_DATA, "donor_split.tsv"), sep = "\t", quote = FALSE, row.names = FALSE
)

cat("wrote", SC_TRAIN_FILE, "\n")
cat("wrote", SC_TEST_FILE, "\n")
cat("done\n")
