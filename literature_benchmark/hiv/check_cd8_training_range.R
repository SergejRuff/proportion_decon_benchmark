#!/usr/bin/env Rscript
## Check: are the HIV test samples with the widest CD8 confidence intervals outside the CD8 range of the
## training pseudobulks? Compares the CD8 estimates of GSE199911 with the CD8 proportions of
## hiv_training_bulk.rds and relates CI width to the position relative to the training range.
## Usage: Rscript check_cd8_training_range.R   (console output only)

PROJ     <- Sys.getenv("LIT_PROJ", "/mnt/ceph-hdd/cold/nhr_ni_starter_26854/bulk_deconvolution")
DATA_DIR <- Sys.getenv("LIT_DATA_DIR", file.path(PROJ, "data/data_derived/data_literature_cov_hiv"))
OUT_DIR  <- Sys.getenv("LIT_OUT_DIR", file.path(PROJ, "output/quasar_literature"))

tr  <- readRDS(file.path(DATA_DIR, "hiv", "hiv_training_bulk.rds"))
res <- readRDS(file.path(OUT_DIR, "hiv", "quasar_result.rds"))

gt <- as.matrix(tr$ground_truth_proportions)
cd8_train <- grep("^CD8", colnames(gt), value = TRUE)
cd8_test  <- grep("^CD8", colnames(res$cell_proportions), value = TRUE)
cat("Training CD8 column(s):", cd8_train, "| result CD8 column(s):", cd8_test, "\n")
stopifnot(length(cd8_train) == 1L, length(cd8_test) == 1L)

train <- gt[, cd8_train]
q <- quantile(train, c(0, 0.01, 0.05, 0.5, 0.95, 0.99, 1))
cat("\nCD8 proportion in the training pseudobulks (n =", length(train), "):\n"); print(round(100 * q, 2))

est <- res$cell_proportions[, cd8_test]
width <- res$ci_upper[, cd8_test] - res$ci_lower[, cd8_test]
md <- res$sample_metadata
grp_col <- intersect(c("group", "condition", "status", "disease_state", "hiv_status"), colnames(md))
group <- if (length(grp_col)) as.character(md[[grp_col[1]]]) else rep(NA_character_, length(est))

d <- data.frame(sample = names(est), group = group, estimate_pct = 100 * est, ci_width_pp = 100 * width,
                above_train_max = est > max(train), above_train_q99 = est > q[["99%"]],
                above_train_q95 = est > q[["95%"]])
d <- d[order(-d$ci_width_pp), ]
cat("\nTest samples sorted by CD8 CI width (top 15):\n"); print(head(d, 15), digits = 3, row.names = FALSE)

cat("\nCI width (pp) by position relative to the training range:\n")
for (k in c("above_train_max", "above_train_q99", "above_train_q95")) {
  cat(sprintf("  %-16s inside: n=%3d median width %.1f | outside: n=%3d median width %.1f\n", k,
              sum(!d[[k]]), median(d$ci_width_pp[!d[[k]]]), sum(d[[k]]),
              if (any(d[[k]])) median(d$ci_width_pp[d[[k]]]) else NA))
}
top <- head(d, 5)
cat("\nOf the 5 widest CIs:", sum(top$above_train_max), "above training max,", sum(top$above_train_q99),
    "above training 99th percentile,", sum(top$above_train_q95), "above training 95th percentile\n")
cat("Spearman correlation CD8 estimate vs CI width:",
    round(cor(d$estimate_pct, d$ci_width_pp, method = "spearman"), 2), "\n")
