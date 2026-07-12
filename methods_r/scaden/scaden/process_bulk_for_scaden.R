

convert_rds_to_scaden <- function(input_dir) {
  output_dir <- file.path(input_dir, "scaden_input_bulk")
  if (!dir.exists(output_dir)) dir.create(output_dir, recursive = TRUE)


  rds_files <- list.files(input_dir, pattern = "\\.rds$", full.names = TRUE)

  for (f in rds_files) {
    message("Processing bulk: ", f)
    bulk_data <- readRDS(f)

    # Bulk matrix stored in your format as genes × samples
    mat <- bulk_data$bulk_expression_profiles
    # mat <- mat[sel_gene$genes, , drop=FALSE]  
    # stopifnot(all(rownames(mat) == sel_gene$genes))
    mat <- as.data.frame(mat)

    out_file <- file.path(output_dir,
                          paste0(tools::file_path_sans_ext(basename(f)), ".txt"))

    # Scaden expects genes × samples, rownames=gene names, colnames=sample IDs
    data.table::fwrite(
      mat,
      file = out_file,
      sep = "\t",
      row.names = TRUE,
      quote = FALSE, col.names=TRUE
    )
    message("  Saved: ", out_file)
  }
}


if(.Platform$OS.type == "unix"){
  os_prefix <- "/home/ag_bioinf/"
}else{
  os_prefix <- "G:/tiergenomik/AG_bioinf/"
}




convert_rds_to_scaden(paste0(os_prefix,"research/Ruff_Sergej/10_compare_deconvolution_methods/analysis/data_derived/dengue/pseudo_bulk_all"))


convert_rds_to_scaden(paste0(os_prefix,"research/Ruff_Sergej/10_compare_deconvolution_methods/analysis/data_derived/covid_immune_atlas/pseudo_bulk_all"))



# convert_rds_to_scaden("/home/sergej/Schreibtisch/program/10_compare_deconvolution_methods/analysis/data_derived/dengue/pseudo_bulk_all/")


# convert_rds_to_scaden("/home/sergej/Schreibtisch/program/10_compare_deconvolution_methods/analysis/data_derived/covid_immune_atlas/pseudo_bulk_all/")
