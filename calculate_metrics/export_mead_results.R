rm(list = ls())

mead_dir <- "G:/tiergenomik/AG_bioinf/research/Ruff_Sergej/10_compare_deconvolution_methods/analysis/output_results_exports/covid/mead_predictions"
out_root <- "G:/tiergenomik/AG_bioinf/research/Ruff_Sergej/10_compare_deconvolution_methods/analysis/code/methods_python/output/output_cov_pb/mead"

ci_levels <- c("95", "90", "80")

mean_out <- file.path(out_root, "mean")
se_out   <- file.path(out_root, "standard_error")

dir.create(mean_out, recursive = TRUE, showWarnings = FALSE)
dir.create(se_out,   recursive = TRUE, showWarnings = FALSE)
for (lv in ci_levels) {
  dir.create(file.path(out_root, lv, "upper"), recursive = TRUE, showWarnings = FALSE)
  dir.create(file.path(out_root, lv, "lower"), recursive = TRUE, showWarnings = FALSE)
}

get_idx <- function(f) as.integer(sub(".*run_(\\d+)_.*", "\\1", basename(f)))

write_props <- function(mat, file) {
  mat <- as.matrix(mat)
  df <- data.frame(sample = rownames(mat), mat, check.names = FALSE,
                   stringsAsFactors = FALSE)
  write.table(df, file = file, sep = "\t", quote = FALSE,
              row.names = FALSE, col.names = TRUE)
  dim(mat)
}

fill_na <- function(ci, p_hat) {
  ci <- as.matrix(ci)
  p_hat <- as.matrix(p_hat)
  stopifnot(identical(dim(ci), dim(p_hat)),
            identical(rownames(ci), rownames(p_hat)),
            identical(colnames(ci), colnames(p_hat)))
  na_idx <- is.na(ci)
  ci[na_idx] <- p_hat[na_idx]
  list(mat = ci, n_na = sum(na_idx))
}

files <- list.files(mead_dir, pattern = "_mead_predictions\\.rds$", full.names = TRUE)
files <- files[order(get_idx(files))]

report <- list()

for (f in files) {
  i <- get_idx(f)
  mead <- readRDS(f)

  p_hat <- as.matrix(mead$p_hat)
  n_cells <- prod(dim(p_hat))

  d <- write_props(p_hat, file.path(mean_out, sprintf("covid_%d_mead_mean.tsv", i)))
  write_props(mead$p_hat_se, file.path(se_out, sprintf("covid_%d_mead_se.tsv", i)))

  for (lv in ci_levels) {
    lo <- fill_na(mead$ci[[lv]]$ci_l, p_hat)
    hi <- fill_na(mead$ci[[lv]]$ci_r, p_hat)

    write_props(lo$mat, file.path(out_root, lv, "lower",
                                  sprintf("covid_%d_mead_ci%s_lower.tsv", i, lv)))
    write_props(hi$mat, file.path(out_root, lv, "upper",
                                  sprintf("covid_%d_mead_ci%s_upper.tsv", i, lv)))

    report[[length(report) + 1]] <- data.frame(
      dataset   = sprintf("covid_%d", i),
      ci_level  = lv,
      n_samples = d[1],
      n_celltypes = d[2],
      n_cells   = n_cells,
      na_ci_l   = lo$n_na,
      na_ci_r   = hi$n_na,
      na_p_hat  = sum(is.na(p_hat)),
      stringsAsFactors = FALSE
    )
  }

  cat(sprintf("run %2d: %d x %d\n", i, d[1], d[2]))
  rm(mead, p_hat); gc()
}

report <- do.call(rbind, report)
report$pct_na_ci_l <- round(100 * report$na_ci_l / report$n_cells, 3)
report$pct_na_ci_r <- round(100 * report$na_ci_r / report$n_cells, 3)

report_file <- file.path(out_root, "na_report.txt")

con <- file(report_file, open = "wt")
writeLines(c(
  "MEAD CI export - NA report",
  paste0("generated: ", format(Sys.time(), "%Y-%m-%d %H:%M:%S")),
  paste0("source: ", mead_dir),
  "NA values in ci_l / ci_r were replaced with the corresponding p_hat estimate.",
  "n_cells = n_samples * n_celltypes",
  ""
), con)
write.table(report, con, sep = "\t", quote = FALSE, row.names = FALSE)
writeLines(c(
  "",
  sprintf("TOTAL NA ci_l: %d", sum(report$na_ci_l)),
  sprintf("TOTAL NA ci_r: %d", sum(report$na_ci_r)),
  sprintf("TOTAL NA p_hat: %d", sum(report$na_p_hat)),
  sprintf("datasets with any NA: %s",
          paste(unique(report$dataset[report$na_ci_l > 0 | report$na_ci_r > 0]),
                collapse = ", "))
), con)
close(con)

print(report)
cat("\nreport written to:", report_file, "\n")