hp_download_sources <- function() {
  list(
    list(
      source_id = "GSE164898_RAW",
      dataset = "breast",
      role = "Healthy breast scRNA-seq (Bhat-Nakshatri et al. 2021); training and validation reference",
      accession = "GEO GSE164898",
      url = "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE164nnn/GSE164898/suppl/GSE164898_RAW.tar",
      file = "GSE164898_RAW.tar",
      expected_bytes = 137943040,
      extract_to = "GSE164898"
    ),
    list(
      source_id = "GSE176078_Wu_scRNA",
      dataset = "breast",
      role = "Breast cancer scRNA-seq (Wu et al. 2021); independent test reference and label-transfer reference",
      accession = "GEO GSE176078",
      url = "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE176nnn/GSE176078/suppl/GSE176078_Wu_etal_2021_BRCA_scRNASeq.tar.gz",
      file = "GSE176078_Wu_etal_2021_BRCA_scRNASeq.tar.gz",
      expected_bytes = 558829202,
      extract_to = "GSE176078"
    )
  )
}

hp_download_file <- function(url, destination, expected_bytes) {
  if (file.exists(destination) && file.size(destination) == expected_bytes) {
    hp_log("Present and complete: ", basename(destination))
    return(invisible(destination))
  }
  dir.create(dirname(destination), recursive = TRUE, showWarnings = FALSE)
  hp_log("Downloading ", basename(destination))
  status <- system2(
    "curl",
    c("-sS", "-L", "--retry", "5", "-C", "-", "-o", shQuote(destination), shQuote(url))
  )
  if (status != 0) stop("Download failed for ", url)
  if (file.size(destination) != expected_bytes) {
    stop("Size mismatch for ", destination, ": ", file.size(destination), " != ", expected_bytes)
  }
  invisible(destination)
}

hp_extract_archive <- function(archive, target_dir) {
  marker <- file.path(target_dir, ".extraction_complete")
  if (file.exists(marker)) return(invisible(target_dir))
  dir.create(target_dir, recursive = TRUE, showWarnings = FALSE)
  hp_log("Extracting ", basename(archive))
  utils::untar(archive, exdir = target_dir)
  writeLines(format(Sys.time()), marker)
  invisible(target_dir)
}

hp_download_all <- function(config) {
  sources <- hp_download_sources()
  for (source in sources) {
    raw_dir <- hp_dataset_dirs(config, source$dataset)$raw
    destination <- file.path(raw_dir, source$file)
    hp_download_file(source$url, destination, source$expected_bytes)
    hp_extract_archive(destination, file.path(raw_dir, source$extract_to))
  }
  invisible(sources)
}
