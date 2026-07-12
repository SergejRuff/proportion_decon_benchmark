library(data.table)

# COVID
cov_in  <- "/home/ag_bioinf/research/Ruff_Sergej/10_compare_deconvolution_methods/analysis/data_derived/covid_immune_atlas/split/scaden_input"
cov_out <- "/home/ag_bioinf/research/Ruff_Sergej/10_compare_deconvolution_methods/analysis/data_derived/covid_immune_atlas/split/scaden_input_cpm"

dir.create(cov_out, recursive = TRUE, showWarnings = FALSE)

cov_counts <- fread(file.path(cov_in, "sc_counts.txt"))
cov_mat <- as.matrix(cov_counts)
cov_rs <- rowSums(cov_mat)
cov_rs[cov_rs == 0] <- 1
cov_cpm <- cov_mat / cov_rs * 1e6

fwrite(
  as.data.table(cov_cpm),
  file = file.path(cov_out, "sc_counts.txt"),
  sep = "\t",
  quote = FALSE,
  row.names = FALSE,
  col.names = TRUE
)

file.copy(
  from = file.path(cov_in, "sc_celltypes.txt"),
  to   = file.path(cov_out, "sc_celltypes.txt"),
  overwrite = TRUE
)


# DENGUE
den_in  <- "/home/ag_bioinf/research/Ruff_Sergej/10_compare_deconvolution_methods/analysis/data_derived/dengue/split/scaden_input"
den_out <- "/home/ag_bioinf/research/Ruff_Sergej/10_compare_deconvolution_methods/analysis/data_derived/dengue/split/scaden_input_cpm"

dir.create(den_out, recursive = TRUE, showWarnings = FALSE)

den_counts <- fread(file.path(den_in, "sc_counts.txt"))
den_mat <- as.matrix(den_counts)
den_rs <- rowSums(den_mat)
den_rs[den_rs == 0] <- 1
den_cpm <- den_mat / den_rs * 1e6

fwrite(
  as.data.table(den_cpm),
  file = file.path(den_out, "sc_counts.txt"),
  sep = "\t",
  quote = FALSE,
  row.names = FALSE,
  col.names = TRUE
)

file.copy(
  from = file.path(den_in, "sc_celltypes.txt"),
  to   = file.path(den_out, "sc_celltypes.txt"),
  overwrite = TRUE
)