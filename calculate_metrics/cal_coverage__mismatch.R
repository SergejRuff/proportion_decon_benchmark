rm(list = ls())

suppressPackageStartupMessages({
  library(ggplot2)
  library(dplyr)
  library(tidyr)
  library(patchwork)
})

quasar_files <- list.files(
  "/home/sergej/Schreibtisch/program/quasar/R/",
  full.names = TRUE
)

invisible(lapply(quasar_files, source))

if (!exists("quasar_sample_compositions", mode = "function")) {
  stop("quasar_sample_compositions() was not found.")
}

if (!exists("quasar_coverage_plot", mode = "function")) {
  stop("quasar_coverage_plot() was not found.")
}


# ============================================================================
# Paths
# ============================================================================

OUTPUT_ROOT <- paste0(
  "/home/sergej/Schreibtisch/program/proportion_decon_benchmark/methods_python/covid_healthy_mismatch/output"
)

GT_DIR <- paste0(
  "/home/sergej/Schreibtisch/program/10_compare_deconvolution_methods/analysis/data_derived/covid_immune_atlas/pseudo_bulk_all/"
)

QUASAR_RDS_DIR <-
  "/home/sergej/Schreibtisch/program/quasar_mismatch/"

MEAD_ROOT <- file.path(
  OUTPUT_ROOT,
  "mead"
)

RNASIEVE_ROOT <- file.path(
  OUTPUT_ROOT,
  "rna_sieve"
)


# ============================================================================
# Settings
# ============================================================================

DATASETS <- c(
  "pseudobulk_run_1",
  "pseudobulk_run_2",
  "pseudobulk_run_3",
  "pseudobulk_run_4",
  "pseudobulk_run_5",
  "pseudobulk_run_6",
  "pseudobulk_run_7",
  "pseudobulk_run_8",
  "pseudobulk_run_9",
  "pseudobulk_run_10"
)

LEVELS <- c(
  80L,
  90L,
  95L
)

FIG_DIR <- file.path(
  "/home/sergej/Schreibtisch/program/proportion_decon_benchmark/methods_python/covid_healthy_mismatch/output",
  "coverage_plots"
)

dir.create(
  FIG_DIR,
  recursive = TRUE,
  showWarnings = FALSE
)

FIG_DPI <- 300


# Every figure is written as PDF for the manuscript and TIFF for submission.
# ragg carries its own encoder, so it is preferred over grDevices::tiff, whose
# availability depends on how R was built.
save_plot <- function(
    plot,
    name,
    width,
    height,
    dir = FIG_DIR) {

  base <- file.path(
    dir,
    name
  )

  pdf_path <- paste0(
    base,
    ".pdf"
  )

  tif_path <- paste0(
    base,
    ".tif"
  )

  ggplot2::ggsave(
    pdf_path,
    plot,
    width = width,
    height = height,
    limitsize = FALSE
  )

  ok <- FALSE

  if (requireNamespace("ragg", quietly = TRUE)) {

    ragg::agg_tiff(
      tif_path,
      width = width,
      height = height,
      units = "in",
      res = FIG_DPI,
      compression = "lzw",
      background = "white"
    )

    print(plot)

    grDevices::dev.off()

    ok <- file.exists(tif_path) &&
      file.size(tif_path) > 0
  }

  if (!ok && isTRUE(capabilities("tiff"))) {

    args <- list(
      filename = tif_path,
      width = width,
      height = height,
      units = "in",
      res = FIG_DPI,
      compression = "lzw"
    )

    if (isTRUE(capabilities("cairo"))) {
      args$type <- "cairo"
    }

    do.call(
      grDevices::tiff,
      args
    )

    print(plot)

    grDevices::dev.off()

    ok <- file.exists(tif_path) &&
      file.size(tif_path) > 0
  }

  if (!ok) {
    message(
      "[WARN] no TIFF device available, wrote PDF only: ",
      basename(pdf_path)
    )
  }

  invisible(base)
}


N_SIM <- 10000L

SEED <- 1L

METHOD_LEVELS <- c(
  "QUASAR",
  "MEAD",
  "RNA-Sieve"
)

METHOD_COLS <- c(
  "QUASAR"   = "#332288",
  "MEAD"     = "#44AA99",
  "RNA-Sieve" = "#882255"
)


# ============================================================================
# Helpers
# ============================================================================

normalize_name <- function(x) {

  x <- tolower(
    trimws(x)
  )

  x <- gsub(
    "[._-]+",
    " ",
    x
  )

  x <- gsub(
    "\\s+",
    " ",
    x
  )

  trimws(x)
}


name_key <- function(x) {

  gsub(
    "[^a-z0-9]",
    "",
    normalize_name(x)
  )
}


read_matrix_tsv <- function(path) {

  if (!file.exists(path)) {
    stop(
      "File not found:\n",
      path
    )
  }

  df <- utils::read.delim(
    path,
    check.names = FALSE,
    stringsAsFactors = FALSE
  )

  if (!nrow(df) || !ncol(df)) {
    stop(
      "Empty file:\n",
      path
    )
  }

  first_name <- tolower(
    names(df)[1]
  )

  first_is_id <-
    !is.numeric(df[[1]]) ||
    grepl(
      "sample|^id$|row|^x$",
      first_name
    )

  if (first_is_id) {

    rn <- as.character(
      df[[1]]
    )

    df <- df[
      ,
      -1,
      drop = FALSE
    ]

  } else {

    rn <- NULL
  }

  for (j in seq_along(df)) {

    if (!is.numeric(df[[j]])) {

      df[[j]] <- suppressWarnings(
        as.numeric(
          df[[j]]
        )
      )
    }
  }

  keep <- vapply(
    df,
    is.numeric,
    logical(1)
  )

  df <- df[
    ,
    keep,
    drop = FALSE
  ]

  if (!ncol(df)) {

    stop(
      "No numeric columns found in:\n",
      path
    )
  }

  mat <- as.matrix(
    df
  )

  storage.mode(mat) <- "double"

  if (!is.null(rn)) {
    rownames(mat) <- rn
  }

  mat
}


# ============================================================================
# Ground truth
# ============================================================================

read_ground_truth <- function(dataset) {

  exact <- file.path(
    GT_DIR,
    paste0(
      dataset,
      ".rds"
    )
  )

  if (file.exists(exact)) {

    path <- exact

  } else {

    hit <- list.files(
      GT_DIR,
      pattern = paste0(
        "^",
        dataset,
        ".*\\.rds$"
      ),
      full.names = TRUE,
      ignore.case = TRUE
    )

    if (!length(hit)) {

      stop(
        "No ground-truth file found for ",
        dataset
      )
    }

    path <- hit[1]
  }

  obj <- readRDS(
    path
  )

  if (
    is.list(obj) &&
    !is.null(obj$ground_truth_proportions)
  ) {

    gt <- obj$ground_truth_proportions

  } else if (
    is.list(obj) &&
    !is.null(obj$gt_prop)
  ) {

    gt <- obj$gt_prop

  } else {

    gt <- obj
  }

  gt <- as.matrix(
    gt
  )

  storage.mode(gt) <- "double"

  gt
}


# ============================================================================
# Alignment
# ============================================================================

align_matrix_to_gt <- function(
    x,
    gt,
    label) {

  x <- as.matrix(
    x
  )

  storage.mode(x) <- "double"

  if (is.null(colnames(x))) {

    if (ncol(x) != ncol(gt)) {

      stop(
        label,
        ": no column names and cell-type count differs from ground truth."
      )
    }

    colnames(x) <- colnames(gt)
  }

  gt_keys <- name_key(
    colnames(gt)
  )

  x_keys <- name_key(
    colnames(x)
  )

  idx <- match(
    gt_keys,
    x_keys
  )

  keep <- which(
    !is.na(idx)
  )

  if (!length(keep)) {

    stop(
      label,
      ": no matching cell types.\n",
      "Prediction cell types: ",
      paste(
        colnames(x),
        collapse = ", "
      ),
      "\nGround truth cell types: ",
      paste(
        colnames(gt),
        collapse = ", "
      )
    )
  }

  x <- x[
    ,
    idx[keep],
    drop = FALSE
  ]

  colnames(x) <- colnames(gt)[keep]

  if (is.null(rownames(x))) {

    if (nrow(x) != nrow(gt)) {

      stop(
        label,
        ": no sample names and sample count differs from ground truth."
      )
    }

    rownames(x) <- rownames(gt)

  } else {

    common <- intersect(
      rownames(gt),
      rownames(x)
    )

    if (!length(common)) {

      if (nrow(x) == nrow(gt)) {

        warning(
          label,
          ": sample names do not match. Aligning by row order."
        )

        rownames(x) <- rownames(gt)

      } else {

        stop(
          label,
          ": no matching sample names."
        )
      }
    }
  }

  x
}


align_bundle <- function(
    mean,
    lower,
    upper,
    gt,
    dataset,
    method,
    level) {

  mean <- align_matrix_to_gt(
    mean,
    gt,
    paste(
      dataset,
      method,
      level,
      "mean"
    )
  )

  lower <- align_matrix_to_gt(
    lower,
    gt,
    paste(
      dataset,
      method,
      level,
      "lower"
    )
  )

  upper <- align_matrix_to_gt(
    upper,
    gt,
    paste(
      dataset,
      method,
      level,
      "upper"
    )
  )

  samples <- Reduce(
    intersect,
    list(
      rownames(gt),
      rownames(mean),
      rownames(lower),
      rownames(upper)
    )
  )

  celltypes <- Reduce(
    intersect,
    list(
      colnames(gt),
      colnames(mean),
      colnames(lower),
      colnames(upper)
    )
  )

  if (!length(samples)) {

    stop(
      dataset,
      " / ",
      method,
      " / ",
      level,
      "%: no shared samples."
    )
  }

  if (!length(celltypes)) {

    stop(
      dataset,
      " / ",
      method,
      " / ",
      level,
      "%: no shared cell types."
    )
  }

  mean <- mean[
    samples,
    celltypes,
    drop = FALSE
  ]

  lower <- lower[
    samples,
    celltypes,
    drop = FALSE
  ]

  upper <- upper[
    samples,
    celltypes,
    drop = FALSE
  ]

  gt <- gt[
    samples,
    celltypes,
    drop = FALSE
  ]

  bad_order <- (
    is.finite(lower) &
    is.finite(upper) &
    upper < lower
  )

  if (any(bad_order)) {

    stop(
      dataset,
      " / ",
      method,
      " / ",
      level,
      "% contains ",
      sum(bad_order),
      " interval(s) with upper < lower."
    )
  }

  list(
    mean = mean,
    lower = lower,
    upper = upper,
    gt = gt
  )
}


# ============================================================================
# Quasar
# ============================================================================

get_quasar_fit <- function(dataset) {

  path <- file.path(
    QUASAR_RDS_DIR,
    paste0(
      dataset,
      "_quasar.rds"
    )
  )

  if (!file.exists(path)) {

    stop(
      "QUASAR RDS not found:\n",
      path
    )
  }

  r <- readRDS(
    path
  )

  if (
    is.list(r) &&
    !is.null(r$fit)
  ) {

    f <- r$fit

  } else {

    f <- r
  }

  required <- c(
    "pred_per_member",
    "pred_retrain_per_member",
    "a0_per_member",
    "dirvar_per_member"
  )

  missing <- required[
    !vapply(
      required,
      function(nm) {
        !is.null(f[[nm]])
      },
      logical(1)
    )
  ]

  if (length(missing)) {

    stop(
      dataset,
      ": QUASAR result is missing:\n",
      paste(
        missing,
        collapse = ", "
      )
    )
  }

  f
}


get_quasar_mean <- function(f) {

  candidates <- c(
    "cell_proportions",
    "mean",
    "p_hat",
    "proportions"
  )

  for (nm in candidates) {

    if (!is.null(f[[nm]])) {

      m <- as.matrix(
        f[[nm]]
      )

      storage.mode(m) <- "double"

      return(m)
    }
  }

  stop(
    "No QUASAR mean proportion matrix found."
  )
}


orient_quantile_to_mean <- function(
    x,
    mean_mat) {

  x <- as.matrix(
    x
  )

  storage.mode(x) <- "double"

  if (
    nrow(x) == nrow(mean_mat) &&
    ncol(x) == ncol(mean_mat)
  ) {

    rownames(x) <- rownames(mean_mat)
    colnames(x) <- colnames(mean_mat)

    return(x)
  }

  if (
    nrow(x) == ncol(mean_mat) &&
    ncol(x) == nrow(mean_mat)
  ) {

    x <- t(x)

    rownames(x) <- rownames(mean_mat)
    colnames(x) <- colnames(mean_mat)

    return(x)
  }

  stop(
    "Quasar quantile dimensions are ",
    paste(
      dim(x),
      collapse = " x "
    ),
    " but mean dimensions are ",
    paste(
      dim(mean_mat),
      collapse = " x "
    )
  )
}


generate_quasar_intervals <- function(
    dataset,
    gt,
    levels = LEVELS,
    n_sim = N_SIM) {

  message(
    "\n[QUASAR] ",
    dataset
  )

  f <- get_quasar_fit(
    dataset
  )

  mean_mat <- get_quasar_mean(
    f
  )

  message(
    "  mean: ",
    nrow(mean_mat),
    " samples x ",
    ncol(mean_mat),
    " cell types"
  )

  message(
    "  generating ",
    n_sim,
    " Monte Carlo draws"
  )

  pi_draws <- quasar_sample_compositions(
    f$pred_per_member,
    f$pred_retrain_per_member,
    f$a0_per_member,
    f$dirvar_per_member,
    n_sim = n_sim,
    aleatoric = TRUE
  )

  if (length(dim(pi_draws)) != 3L) {

    stop(
      dataset,
      ": quasar_sample_compositions() returned dimensions: ",
      paste(
        dim(pi_draws),
        collapse = " x "
      )
    )
  }

  message(
    "  draw dimensions: ",
    paste(
      dim(pi_draws),
      collapse = " x "
    )
  )

  qgrab <- function(
      draws,
      p) {

    apply(
      draws,
      c(2, 3),
      stats::quantile,
      probs = p,
      names = FALSE,
      na.rm = TRUE
    )
  }

  out <- list()

  for (level in levels) {

    coverage <- level / 100

    alpha <- (
      1 - coverage
    ) / 2

    lo <- qgrab(
      pi_draws,
      alpha
    )

    hi <- qgrab(
      pi_draws,
      1 - alpha
    )

    lo <- orient_quantile_to_mean(
      lo,
      mean_mat
    )

    hi <- orient_quantile_to_mean(
      hi,
      mean_mat
    )

    key <- as.character(
      level
    )

    out[[key]] <- align_bundle(
      mean = mean_mat,
      lower = lo,
      upper = hi,
      gt = gt,
      dataset = dataset,
      method = "QUASAR",
      level = level
    )

    message(
      "  ",
      level,
      "% PI: ",
      sprintf("%.3f", alpha),
      " - ",
      sprintf("%.3f", 1 - alpha),
      " quantiles"
    )
  }

  rm(pi_draws)

  gc(
    verbose = FALSE
  )

  out
}


# ============================================================================
# Mead
# ============================================================================

# ============================================================================
# Mead
# ============================================================================

mead_dataset_aliases <- function(dataset) {

  aliases <- dataset

  # pseudobulk_run_1 -> covid_1
  if (grepl("^pseudobulk_run_[0-9]+$", dataset)) {

    run_id <- sub(
      "^pseudobulk_run_",
      "",
      dataset
    )

    aliases <- c(
      aliases,
      paste0("covid_", run_id)
    )
  }

  # covid_1 -> pseudobulk_run_1
  if (grepl("^covid_[0-9]+$", dataset)) {

    run_id <- sub(
      "^covid_",
      "",
      dataset
    )

    aliases <- c(
      aliases,
      paste0("pseudobulk_run_", run_id)
    )
  }

  unique(aliases)
}


find_mead_file <- function(
  dataset,
  directory,
  suffix
) {

  aliases <- mead_dataset_aliases(dataset)

  candidates <- file.path(
    directory,
    paste0(
      aliases,
      suffix
    )
  )

  hit <- candidates[file.exists(candidates)]

  if (!length(hit)) {

    stop(
      "No MEAD file found for dataset ",
      dataset,
      ".\nTried:\n",
      paste(
        candidates,
        collapse = "\n"
      )
    )
  }

  # Prefer the exact dataset name if both exist
  hit[1]
}


load_mead_level <- function(
  dataset,
  gt,
  level
) {

  mean_path <- find_mead_file(
    dataset = dataset,
    directory = file.path(
      MEAD_ROOT,
      "mean"
    ),
    suffix = "_mead_mean.tsv"
  )

  lower_path <- find_mead_file(
    dataset = dataset,
    directory = file.path(
      MEAD_ROOT,
      as.character(level),
      "lower"
    ),
    suffix = paste0(
      "_mead_ci",
      level,
      "_lower.tsv"
    )
  )

  upper_path <- find_mead_file(
    dataset = dataset,
    directory = file.path(
      MEAD_ROOT,
      as.character(level),
      "upper"
    ),
    suffix = paste0(
      "_mead_ci",
      level,
      "_upper.tsv"
    )
  )

  message(
    "  MEAD mean:  ",
    basename(mean_path)
  )

  message(
    "  MEAD lower: ",
    basename(lower_path)
  )

  message(
    "  MEAD upper: ",
    basename(upper_path)
  )

  align_bundle(
    mean = read_matrix_tsv(
      mean_path
    ),
    lower = read_matrix_tsv(
      lower_path
    ),
    upper = read_matrix_tsv(
      upper_path
    ),
    gt = gt,
    dataset = dataset,
    method = "MEAD",
    level = level
  )
}


# ============================================================================
# RNA-Sieve
# ============================================================================

read_rnasieve_ci <- function(
    path,
    mean_mat) {

  if (!file.exists(path)) {

    stop(
      "RNA-Sieve CI file not found:\n",
      path
    )
  }

  raw <- utils::read.delim(
    path,
    check.names = FALSE,
    stringsAsFactors = FALSE
  )

  if (!nrow(raw)) {

    stop(
      "RNA-Sieve CI file is empty:\n",
      path
    )
  }

  nm <- names(raw)

  nm_norm <- normalize_name(
    nm
  )

  sample_col <- grep(
    "^sample$|^sample id$|^sample name$|^id$",
    nm_norm
  )

  cell_col <- grep(
    "^celltype$|^cell type$|^cell$|^cell name$",
    nm_norm
  )

  lower_col <- grep(
    "lower|lwr|lower bound|ci lower",
    nm_norm
  )

  upper_col <- grep(
    "upper|upr|upper bound|ci upper",
    nm_norm
  )


  # --------------------------------------------------------------------------
  # Long format
  # --------------------------------------------------------------------------

  if (
    length(sample_col) &&
    length(cell_col) &&
    length(lower_col) &&
    length(upper_col)
  ) {

    message(
      "  RNA-Sieve CI format: long"
    )

    z <- data.frame(
      sample = as.character(
        raw[[sample_col[1]]]
      ),
      celltype = as.character(
        raw[[cell_col[1]]]
      ),
      lower = suppressWarnings(
        as.numeric(
          raw[[lower_col[1]]]
        )
      ),
      upper = suppressWarnings(
        as.numeric(
          raw[[upper_col[1]]]
        )
      ),
      stringsAsFactors = FALSE
    )

    duplicated_pairs <- duplicated(
      z[
        ,
        c(
          "sample",
          "celltype"
        ),
        drop = FALSE
      ]
    )

    if (any(duplicated_pairs)) {

      stop(
        "RNA-Sieve CI file contains duplicated sample/cell-type pairs:\n",
        path
      )
    }

    lo_long <- z[
      ,
      c(
        "sample",
        "celltype",
        "lower"
      ),
      drop = FALSE
    ]

    hi_long <- z[
      ,
      c(
        "sample",
        "celltype",
        "upper"
      ),
      drop = FALSE
    ]

    lo_wide <- tidyr::pivot_wider(
      lo_long,
      names_from = celltype,
      values_from = lower
    )

    hi_wide <- tidyr::pivot_wider(
      hi_long,
      names_from = celltype,
      values_from = upper
    )

    lo_mat <- as.matrix(
      lo_wide[
        ,
        setdiff(
          names(lo_wide),
          "sample"
        ),
        drop = FALSE
      ]
    )

    hi_mat <- as.matrix(
      hi_wide[
        ,
        setdiff(
          names(hi_wide),
          "sample"
        ),
        drop = FALSE
      ]
    )

    storage.mode(lo_mat) <- "double"
    storage.mode(hi_mat) <- "double"

    rownames(lo_mat) <- as.character(
      lo_wide$sample
    )

    rownames(hi_mat) <- as.character(
      hi_wide$sample
    )

    return(
      list(
        lower = lo_mat,
        upper = hi_mat
      )
    )
  }



  # --------------------------------------------------------------------------
  # Wide format fallback
  # --------------------------------------------------------------------------

  message(
    "  RNA-Sieve CI format: wide"
  )

  first_name <- tolower(
    names(raw)[1]
  )

  first_is_id <-
    !is.numeric(raw[[1]]) ||
    grepl(
      "sample|^id$|row|^x$",
      first_name
    )

  if (first_is_id) {

    samples <- as.character(
      raw[[1]]
    )

    dat <- raw[
      ,
      -1,
      drop = FALSE
    ]

  } else {

    dat <- raw

    if (
      !is.null(rownames(mean_mat)) &&
      nrow(dat) == nrow(mean_mat)
    ) {

      samples <- rownames(
        mean_mat
      )

    } else {

      samples <- as.character(
        seq_len(
          nrow(dat)
        )
      )
    }
  }

  for (j in seq_along(dat)) {

    if (!is.numeric(dat[[j]])) {

      dat[[j]] <- suppressWarnings(
        as.numeric(
          dat[[j]]
        )
      )
    }
  }

  ct <- colnames(
    mean_mat
  )

  if (is.null(ct)) {

    stop(
      "RNA-Sieve mean matrix has no cell-type names."
    )
  }

  lower <- matrix(
    NA_real_,
    nrow = nrow(dat),
    ncol = length(ct),
    dimnames = list(
      samples,
      ct
    )
  )

  upper <- lower

  cn <- normalize_name(
    names(dat)
  )

  lower_flag <- grepl(
    "lower|lwr|lower bound|ci lower",
    cn
  )

  upper_flag <- grepl(
    "upper|upr|upper bound|ci upper",
    cn
  )

  base_names <- cn

  base_names <- gsub(
    "confidence interval",
    " ",
    base_names
  )

  base_names <- gsub(
    "\\bci\\b",
    " ",
    base_names
  )

  base_names <- gsub(
    "lower bound|upper bound",
    " ",
    base_names
  )

  base_names <- gsub(
    "lower|upper|lwr|upr",
    " ",
    base_names
  )

  base_names <- gsub(
    "\\s+",
    " ",
    base_names
  )

  base_keys <- name_key(
    base_names
  )

  for (cell in ct) {

    key <- name_key(
      cell
    )

    lo_hit <- which(
      lower_flag &
      base_keys == key
    )

    hi_hit <- which(
      upper_flag &
      base_keys == key
    )

    if (!length(lo_hit)) {

      lo_hit <- which(
        lower_flag &
        grepl(
          key,
          base_keys,
          fixed = TRUE
        )
      )
    }

    if (!length(hi_hit)) {

      hi_hit <- which(
        upper_flag &
        grepl(
          key,
          base_keys,
          fixed = TRUE
        )
      )
    }

    if (length(lo_hit)) {

      lower[, cell] <-
        dat[[lo_hit[1]]]
    }

    if (length(hi_hit)) {

      upper[, cell] <-
        dat[[hi_hit[1]]]
    }
  }

  missing_lower <- colnames(lower)[
    colSums(
      is.finite(lower)
    ) == 0
  ]

  missing_upper <- colnames(upper)[
    colSums(
      is.finite(upper)
    ) == 0
  ]

  if (
    length(missing_lower) ||
    length(missing_upper)
  ) {

    cat(
      "\nRNA-Sieve file:\n",
      path,
      "\n\nColumns:\n",
      paste(
        names(raw),
        collapse = "\n"
      ),
      "\n\n",
      sep = ""
    )

    stop(
      "Could not identify all RNA-Sieve interval columns.\n",
      "Missing lower: ",
      paste(
        missing_lower,
        collapse = ", "
      ),
      "\nMissing upper: ",
      paste(
        missing_upper,
        collapse = ", "
      )
    )
  }

  list(
    lower = lower,
    upper = upper
  )
}


load_rnasieve_level <- function(
  dataset,
  gt,
  level
) {

  mean_path <- file.path(
    RNASIEVE_ROOT,
    "mean",
    paste0(
      dataset,
      "_rnasieve_covid_mismatch_proportions.tsv"
    )
  )

  ci_path <- file.path(
    RNASIEVE_ROOT,
    "confidence_intervals",
    paste0(
      dataset,
      "_rnasieve_covid_mismatch_ci_",
      level,
      ".tsv"
    )
  )

  message(
    "  RNA-Sieve mean: ",
    basename(mean_path)
  )

  message(
    "  RNA-Sieve CI:   ",
    basename(ci_path)
  )

  mean_mat <- read_matrix_tsv(
    mean_path
  )

  ci <- read_rnasieve_ci(
    ci_path,
    mean_mat
  )

  align_bundle(
    mean = mean_mat,
    lower = ci$lower,
    upper = ci$upper,
    gt = gt,
    dataset = dataset,
    method = "RNA-Sieve",
    level = level
  )
}


# ============================================================================
# Load all datasets
# ============================================================================

set.seed(
  SEED
)

intervals <- list()

for (dataset in DATASETS) {

  message(
    "\n",
    strrep(
      "=",
      75
    )
  )

  message(
    dataset
  )

  message(
    strrep(
      "=",
      75
    )
  )

  gt <- read_ground_truth(
    dataset
  )

  intervals[[dataset]] <- list(
    Quasar = generate_quasar_intervals(
      dataset = dataset,
      gt = gt,
      levels = LEVELS,
      n_sim = N_SIM
    ),
    Mead = list(),
    Rnasieve = list()
  )

  for (level in LEVELS) {

    key <- as.character(
      level
    )

    message(
      "\n[MEAD] ",
      dataset,
      " / ",
      level,
      "%"
    )

    intervals[[dataset]]$Mead[[key]] <-
      load_mead_level(
        dataset = dataset,
        gt = gt,
        level = level
      )

    message(
      "\n[RNA-SIEVE] ",
      dataset,
      " / ",
      level,
      "%"
    )

    intervals[[dataset]]$Rnasieve[[key]] <-
      load_rnasieve_level(
        dataset = dataset,
        gt = gt,
        level = level
      )
  }
}


# ============================================================================
# Per-cell-type coverage and interval width
# ============================================================================

summarise_interval <- function(
    x,
    dataset,
    method,
    level) {

  celltypes <- colnames(
    x$gt
  )

  out <- lapply(
    celltypes,
    function(cell) {

      truth <- x$gt[
        ,
        cell
      ]

      lower <- x$lower[
        ,
        cell
      ]

      upper <- x$upper[
        ,
        cell
      ]

      valid <-
        is.finite(truth) &
        is.finite(lower) &
        is.finite(upper)

      n_total <- length(
        truth
      )

      n_valid <- sum(
        valid
      )

      if (!n_valid) {

        return(
          data.frame(
            dataset = dataset,
            method = method,
            level = level,
            celltype = cell,
            coverage = NA_real_,
            mean_width = NA_real_,
            median_width = NA_real_,
            n_total = n_total,
            n_valid = 0L,
            n_missing = n_total,
            stringsAsFactors = FALSE
          )
        )
      }

      covered <-
        truth[valid] >= lower[valid] &
        truth[valid] <= upper[valid]

      widths <-
        upper[valid] -
        lower[valid]

      data.frame(
        dataset = dataset,
        method = method,
        level = level,
        celltype = cell,
        coverage = mean(
          covered
        ),
        mean_width = mean(
          widths,
          na.rm = TRUE
        ),
        median_width = stats::median(
          widths,
          na.rm = TRUE
        ),
        n_total = n_total,
        n_valid = n_valid,
        n_missing = n_total - n_valid,
        stringsAsFactors = FALSE
      )
    }
  )

  dplyr::bind_rows(
    out
  )
}


summary_list <- list()

for (dataset in DATASETS) {

  for (method in METHOD_LEVELS) {

    for (level in LEVELS) {

      key <- as.character(
        level
      )

      summary_list[[
        length(summary_list) + 1L
      ]] <- summarise_interval(
        x = intervals[[dataset]][[method]][[key]],
        dataset = dataset,
        method = method,
        level = level
      )
    }
  }
}

celltype_summary <- dplyr::bind_rows(
  summary_list
)

# The facet strips carry the dataset name, and "pseudobulk_run_7" is long
# enough to force the panels apart. The run number is the only part that
# varies, so the strips show that alone.
DATASET_LABELS <- paste(
  "Sim",
  seq_along(DATASETS)
)

names(DATASET_LABELS) <- DATASETS

celltype_summary$dataset <- factor(
  celltype_summary$dataset,
  levels = DATASETS,
  labels = DATASET_LABELS
)

celltype_summary$method <- factor(
  celltype_summary$method,
  levels = METHOD_LEVELS
)

celltype_summary$level <- factor(
  celltype_summary$level,
  levels = LEVELS,
  labels = paste0(
    LEVELS,
    "%"
  )
)


# ============================================================================
# Print numerical summaries
# ============================================================================

print(
  celltype_summary[
    order(
      celltype_summary$dataset,
      celltype_summary$level,
      celltype_summary$method,
      celltype_summary$celltype
    ),
  ]
)

overall_summary <- celltype_summary |>
  dplyr::group_by(
    dataset,
    method,
    level
  ) |>
  dplyr::summarise(
    mean_coverage = mean(
      coverage,
      na.rm = TRUE
    ),
    median_coverage = stats::median(
      coverage,
      na.rm = TRUE
    ),
    mean_interval_width = mean(
      mean_width,
      na.rm = TRUE
    ),
    median_interval_width = stats::median(
      mean_width,
      na.rm = TRUE
    ),
    .groups = "drop"
  )

print(
  overall_summary
)


# ============================================================================
# Coverage and interval width
#
# Both panels put the metric on the x axis and the nominal level on the y, so
# the levels read top to bottom in one column and the two panels sit side by
# side sharing that axis. Coverage carries vertical guides at the three nominal
# levels: a well calibrated method has its 95% box centred on the 95% guide.
# ============================================================================

# Sized for a figure roughly half a page wide in Word: larger type throughout
# and margins trimmed, so the panels carry more ink per inch than the default.
interval_theme <- ggplot2::theme_bw(
  base_size = 15
) +
  ggplot2::theme(
    panel.grid.minor =
      ggplot2::element_blank(),
    panel.grid.major.y =
      ggplot2::element_blank(),
    panel.spacing =
      ggplot2::unit(
        0.25,
        "lines"
      ),
    plot.margin =
      ggplot2::margin(
        2,
        4,
        2,
        2
      ),
    strip.background =
      ggplot2::element_rect(
        fill = "grey92",
        colour = NA
      ),
    strip.text =
      ggplot2::element_text(
        face = "bold",
        size = 13
      ),
    axis.text =
      ggplot2::element_text(
        size = 12
      ),
    axis.title =
      ggplot2::element_text(
        size = 15
      ),
    legend.text =
      ggplot2::element_text(
        size = 13
      ),
    legend.key.size =
      ggplot2::unit(
        0.9,
        "lines"
      ),
    legend.margin =
      ggplot2::margin(
        0,
        0,
        0,
        0
      ),
    legend.box.margin =
      ggplot2::margin(
        -10,
        0,
        -4,
        0
      ),
    legend.box.spacing =
      ggplot2::unit(
        2,
        "pt"
      ),
    legend.position = "bottom"
  )

nominal_guides <- LEVELS / 100


coverage_boxplot <- ggplot2::ggplot(
  celltype_summary,
  ggplot2::aes(
    x = level,
    y = coverage,
    fill = method
  )
) +
  ggplot2::geom_hline(
    yintercept = nominal_guides,
    linetype = 2,
    colour = "grey35",
    linewidth = 0.45
  ) +
  ggplot2::geom_boxplot(
    position = ggplot2::position_dodge2(
      width = 0.8,
      preserve = "single"
    ),
    width = 0.85,
    outlier.shape = NA,
    alpha = 0.85
  ) +
  ggplot2::geom_point(
    ggplot2::aes(
      colour = method
    ),
    position = ggplot2::position_jitterdodge(
      jitter.width = 0.08,
      jitter.height = 0,
      dodge.width = 0.8
    ),
    size = 1.5,
    alpha = 0.75
  ) +
  ggplot2::facet_grid(
    dataset ~ .
  ) +
  ggplot2::scale_fill_manual(
    values = METHOD_COLS,
    drop = FALSE,
    name = NULL
  ) +
  ggplot2::scale_colour_manual(
    values = METHOD_COLS,
    drop = FALSE,
    guide = "none"
  ) +
  ggplot2::scale_x_discrete(
    expand = ggplot2::expansion(
      add = 0.45
    )
  ) +
  ggplot2::scale_y_continuous(
    limits = c(
      0,
      1
    ),
    breaks = c(
      0,
      0.5,
      0.8,
      0.9,
      0.95
    ),
    labels = function(x) {
      x * 100
    },
    expand = ggplot2::expansion(
      mult = 0.02
    )
  ) +
  ggplot2::coord_flip() +
  ggplot2::labs(
    x = "Nominal interval level",
    y = "Coverage [in %]"
  ) +
  interval_theme +
  ggplot2::theme(
    strip.background =
      ggplot2::element_blank(),
    strip.text =
      ggplot2::element_blank()
  )


width_boxplot <- ggplot2::ggplot(
  celltype_summary,
  ggplot2::aes(
    x = level,
    y = mean_width,
    fill = method
  )
) +
  ggplot2::geom_boxplot(
    position = ggplot2::position_dodge2(
      width = 0.8,
      preserve = "single"
    ),
    width = 0.85,
    outlier.shape = NA,
    alpha = 0.85
  ) +
  ggplot2::geom_point(
    ggplot2::aes(
      colour = method
    ),
    position = ggplot2::position_jitterdodge(
      jitter.width = 0.08,
      jitter.height = 0,
      dodge.width = 0.8
    ),
    size = 1.5,
    alpha = 0.75
  ) +
  ggplot2::facet_grid(
    dataset ~ .,
    scales = "free_x"
  ) +
  ggplot2::scale_fill_manual(
    values = METHOD_COLS,
    drop = FALSE,
    name = NULL
  ) +
  ggplot2::scale_colour_manual(
    values = METHOD_COLS,
    drop = FALSE,
    guide = "none"
  ) +
  ggplot2::scale_x_discrete(
    expand = ggplot2::expansion(
      add = 0.45
    )
  ) +
  ggplot2::scale_y_continuous(
    breaks = scales::breaks_pretty(
      n = 3
    ),
    expand = ggplot2::expansion(
      mult = 0.03
    )
  ) +
  ggplot2::coord_flip() +
  ggplot2::labs(
    x = NULL,
    y = "Mean interval width"
  ) +
  interval_theme +
  ggplot2::theme(
    axis.text.y =
      ggplot2::element_blank(),
    axis.ticks.y =
      ggplot2::element_blank()
  )


# The two panels share the level axis, so only the left one carries its labels.
interval_summary_plot <-
  coverage_boxplot +
  width_boxplot +
  patchwork::plot_layout(
    ncol = 2,
    widths = c(
      1,
      0.85
    ),
    guides = "collect"
  ) +
  patchwork::plot_annotation(
    tag_levels = "A"
  ) &
  ggplot2::theme(
    legend.position = "bottom",
    plot.tag =
      ggplot2::element_text(
        face = "bold",
        size = 18
      )
  )

print(
  interval_summary_plot
)


# ============================================================================
# quasar_coverage_plot
# ============================================================================

make_coverage_plot <- function(
    x,
    dataset,
    method,
    level) {

  test_d <- list(
    cell_proportions = x$mean
  )

  bulk <- list(
    ground_truth_proportions = x$gt
  )

  if (method == "QUASAR") {

    quasar_coverage_plot(
      test_d = test_d,
      bulk = bulk,
      pi = list(
        lower = x$lower,
        upper = x$upper
      ),
      na_action = "report",
      na_quiet = FALSE,
      show_coverage = TRUE,
      coverage_show = "pi",
      y_scale = "unit",
      sort_by = "mean",
      color_pi = METHOD_COLS[["QUASAR"]],
      title = NA,
      subtitle = NA,
      legend_position = "bottom"
    )

  } else {

    quasar_coverage_plot(
      test_d = test_d,
      bulk = bulk,
      ci = list(
        lower = x$lower,
        upper = x$upper
      ),
      na_action = "report",
      na_quiet = FALSE,
      show_coverage = TRUE,
      coverage_show = "ci",
      y_scale = "unit",
      sort_by = "mean",
      color_ci = METHOD_COLS[[method]],
      title = NA,
      subtitle = NA,
      legend_position = "bottom"
    )
  }
}


# ============================================================================
# Create all coverage plots
#
# Examples:
# coverage_plots$GSE107011[["80"]]$Quasar
# coverage_plots$GSE107011[["90"]]$Mead
# coverage_plots$GSE107011[["95"]]$Rnasieve
# ============================================================================

coverage_plots <- list()

for (dataset in DATASETS) {

  coverage_plots[[dataset]] <- list()

  for (level in LEVELS) {

    key <- as.character(
      level
    )

    coverage_plots[[dataset]][[key]] <-
      list()

    for (method in METHOD_LEVELS) {

      coverage_plots[[dataset]][[key]][[method]] <-
        make_coverage_plot(
          x = intervals[[dataset]][[method]][[key]],
          dataset = dataset,
          method = method,
          level = level
        )
    }
  }
}


# ============================================================================
# Comparison grids
#
# One dataset / interval level:
# Quasar | Mead | RNA-Sieve
# ============================================================================

coverage_grids <- list()

for (dataset in DATASETS) {

  coverage_grids[[dataset]] <-
    list()

  for (level in LEVELS) {

    key <- as.character(
      level
    )

    coverage_grids[[dataset]][[key]] <-
      patchwork::wrap_plots(
        coverage_plots[[dataset]][[key]]$Quasar,
        coverage_plots[[dataset]][[key]]$Mead,
        coverage_plots[[dataset]][[key]]$Rnasieve,
        ncol = 3
      ) +
      patchwork::plot_annotation(
        tag_levels = "A"
      )
  }
}


# ============================================================================
# Export
#
# Every figure is written as PDF and TIFF. The faceted summary is additionally
# split into one file per dataset, and each panel of every comparison grid is
# also written on its own, so any of them can be used independently of the
# composite.
# ============================================================================

message(
  "\n[INFO] Writing figures to ",
  FIG_DIR
)

n_datasets <- length(
  DATASETS
)

n_methods <- length(
  METHOD_LEVELS
)


# --- coverage and width, faceted across datasets -----------------------------

# A narrower, shorter canvas with the enlarged type gives a figure that stays
# legible at the width of a Word page.
save_plot(
  interval_summary_plot,
  "interval_summary",
  width = 9,
  height = max(
    5,
    0.95 * n_datasets + 1.6
  )
)


# --- the same, one file per dataset ------------------------------------------
#
# Subsetting the data and dropping the facet gives a standalone panel rather
# than a one-row slice of the grid.

summary_dir <- file.path(
  FIG_DIR,
  "interval_summary_by_dataset"
)

dir.create(
  summary_dir,
  recursive = TRUE,
  showWarnings = FALSE
)

for (dataset in DATASETS) {

  # celltype_summary$dataset now holds the display label, so the filter uses
  # that while the file name keeps the original identifier.
  label <- DATASET_LABELS[[dataset]]

  d <- celltype_summary[
    celltype_summary$dataset == label,
    ,
    drop = FALSE
  ]

  if (!nrow(d)) {
    next
  }

  cov_one <- coverage_boxplot %+% d +
    ggplot2::facet_null()

  wid_one <- width_boxplot %+% d +
    ggplot2::facet_null()

  one <- cov_one +
    wid_one +
    patchwork::plot_layout(
      ncol = 2,
      guides = "collect"
    ) +
    patchwork::plot_annotation(
      tag_levels = "A"
    ) &
    ggplot2::theme(
      legend.position = "bottom",
      plot.tag =
        ggplot2::element_text(
          face = "bold",
          size = 16
        )
    )

  save_plot(
    one,
    paste0(
      "interval_summary_",
      dataset
    ),
    width = 9,
    height = 4,
    dir = summary_dir
  )
}


# --- comparison grids, and each of their panels ------------------------------

grid_dir <- file.path(
  FIG_DIR,
  "coverage_grids"
)

panel_dir <- file.path(
  FIG_DIR,
  "coverage_single"
)

dir.create(
  grid_dir,
  recursive = TRUE,
  showWarnings = FALSE
)

dir.create(
  panel_dir,
  recursive = TRUE,
  showWarnings = FALSE
)

for (dataset in DATASETS) {

  for (level in LEVELS) {

    key <- as.character(
      level
    )

    save_plot(
      coverage_grids[[dataset]][[key]],
      paste0(
        "coverage_grid_",
        dataset,
        "_",
        key
      ),
      width = 5.5 * n_methods,
      height = 6,
      dir = grid_dir
    )

    for (method in METHOD_LEVELS) {

      save_plot(
        coverage_plots[[dataset]][[key]][[method]],
        paste0(
          "coverage_",
          dataset,
          "_",
          method,
          "_",
          key
        ),
        width = 6.5,
        height = 6,
        dir = panel_dir
      )
    }
  }
}

message(
  "[DONE] figures:  ",
  FIG_DIR
)

message(
  "[DONE] by dataset: ",
  summary_dir
)

message(
  "[DONE] grids:    ",
  grid_dir
)

message(
  "[DONE] panels:   ",
  panel_dir
)