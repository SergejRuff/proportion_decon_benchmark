rm(list = ls())


# Uses https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE161918 data
#  https://pubmed.ncbi.nlm.nih.gov/33713619/ is the paper. 
# Expectation based on literature "negative correlation between severity … and the frequency of pDCs, CD8+ central memory T cells, and non-classical monocytes"
# So with COVID severity going up, non-classical monocytes should go down

quasar_files <- list.files(
  "/home/sergej/Schreibtisch/program/quasar/R/",
  full.names = TRUE
)

invisible(lapply(quasar_files, source))

data_dir <- paste0(
  "/home/sergej/Schreibtisch/program/",
  "10_compare_deconvolution_methods/",
  "analysis/data_derived/cov_lit/"
)

b1_file <- file.path(
  data_dir,
  "GSE161918_B1bulkRNAseq_countmtx.csv"
)

b23_file <- file.path(
  data_dir,
  "GSE161918_B2GSE161918_B3bulkRNAseq_countmtx.csv"
)

metadata_file <- file.path(
  data_dir,
  "GSE161918_allbatches.HTOandTimepointMetadata.csv"
)

rds_output <- file.path(
  data_dir,
  "GSE161918_bulk.rds"
)

h5ad_output <- file.path(
  data_dir,
  "GSE161918_bulk.h5ad"
)

input_files <- c(
  b1_file,
  b23_file,
  metadata_file
)

missing_files <- input_files[!file.exists(input_files)]

if (length(missing_files) > 0L) {
  stop(
    "The following input files do not exist:\n",
    paste(missing_files, collapse = "\n")
  )
}

read_liu_counts <- function(path) {

  message("Reading: ", basename(path))

  x <- read.csv(
    path,
    row.names = 1,
    check.names = FALSE,
    stringsAsFactors = FALSE
  )

  x[] <- lapply(
    x,
    function(z) as.numeric(as.character(z))
  )

  x <- as.matrix(x)
  storage.mode(x) <- "double"

  if (anyNA(x)) {
    stop(
      "NA values were generated while importing: ",
      basename(path)
    )
  }

  if (nrow(x) < ncol(x)) {
    x <- t(x)
  }

  if (is.null(rownames(x))) {
    stop(
      "No gene identifiers found in: ",
      basename(path)
    )
  }

  if (is.null(colnames(x))) {
    stop(
      "No sample identifiers found in: ",
      basename(path)
    )
  }

  is_versioned_ensembl <- grepl(
    "^ENSG[0-9]+\\.[0-9]+$",
    rownames(x)
  )

  if (mean(is_versioned_ensembl) > 0.5) {
    rownames(x) <- sub(
      "\\.[0-9]+$",
      "",
      rownames(x)
    )
  }

  if (anyDuplicated(rownames(x))) {
    x <- rowsum(
      x,
      group = rownames(x),
      reorder = FALSE
    )
  }

  message(
    "Dimensions: ",
    nrow(x),
    " genes x ",
    ncol(x),
    " samples"
  )

  x
}

bulk_b1 <- read_liu_counts(b1_file)

bulk_b23 <- read_liu_counts(b23_file)

liu_metadata <- read.csv(
  metadata_file,
  check.names = FALSE,
  stringsAsFactors = FALSE
)

duplicate_samples <- intersect(
  colnames(bulk_b1),
  colnames(bulk_b23)
)

if (length(duplicate_samples) > 0L) {
  stop(
    "Duplicate sample names occur in B1 and B2/B3:\n",
    paste(duplicate_samples, collapse = "\n")
  )
}

common_genes <- rownames(bulk_b1)[
  rownames(bulk_b1) %in% rownames(bulk_b23)
]

if (length(common_genes) == 0L) {
  stop(
    "No shared genes found between B1 and B2/B3."
  )
}

bulk_b1 <- bulk_b1[
  common_genes,
  ,
  drop = FALSE
]

bulk_b23 <- bulk_b23[
  common_genes,
  ,
  drop = FALSE
]

sample_metadata <- data.frame(
  sample = c(
    colnames(bulk_b1),
    colnames(bulk_b23)
  ),
  batch = c(
    rep("B1", ncol(bulk_b1)),
    rep("B2_B3", ncol(bulk_b23))
  ),
  stringsAsFactors = FALSE,
  check.names = FALSE
)

rownames(sample_metadata) <- sample_metadata$sample

bulk_liu <- cbind(
  bulk_b1,
  bulk_b23
)

sample_names <- colnames(bulk_liu)

exclude <- (
  grepl(
    "^CHI[-_]?014($|[_-])",
    sample_names,
    ignore.case = TRUE
  ) |
    grepl(
      "^SHD8$",
      sample_names,
      ignore.case = TRUE
    ) |
    grepl(
      "^HD[_-]ML[_-]bc$",
      sample_names,
      ignore.case = TRUE
    ) |
    grepl(
      "^HD[_-]VO[_-]bc$",
      sample_names,
      ignore.case = TRUE
    )
)

bulk_liu <- bulk_liu[
  ,
  !exclude,
  drop = FALSE
]

sample_metadata <- sample_metadata[
  colnames(bulk_liu),
  ,
  drop = FALSE
]

if (anyNA(bulk_liu)) {
  stop("Final bulk matrix contains NA values.")
}

if (any(bulk_liu < 0)) {
  stop("Final bulk matrix contains negative values.")
}

if (anyDuplicated(rownames(bulk_liu))) {
  stop("Final bulk matrix contains duplicated genes.")
}

if (anyDuplicated(colnames(bulk_liu))) {
  stop("Final bulk matrix contains duplicated sample names.")
}

stopifnot(
  identical(
    colnames(bulk_liu),
    rownames(sample_metadata)
  )
)

liu_bulk <- list(
  bulk_expression_profiles = bulk_liu,
  sample_metadata = sample_metadata,
  geo_metadata = liu_metadata
)

saveRDS(
  liu_bulk,
  rds_output
)

bulk_obs <- data.frame(
  sample = colnames(bulk_liu),
  batch = sample_metadata[
    colnames(bulk_liu),
    "batch"
  ],
  row.names = colnames(bulk_liu),
  check.names = FALSE,
  stringsAsFactors = FALSE
)

quasar_h5adexporter(
  object = bulk_liu,
  filename = h5ad_output,
  obs = bulk_obs,
  bulk_orientation = "genes_x_samples",
  overwrite = TRUE
)

message("Created:")
message(rds_output)
message(h5ad_output)
message(
  "Final dimensions: ",
  nrow(bulk_liu),
  " genes x ",
  ncol(bulk_liu),
  " samples"
)