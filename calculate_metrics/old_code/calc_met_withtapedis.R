#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(openxlsx)
  library(tools)
})

epsilon_val <- 1e-12

# ------------------------------------------------------------------------------
# OS paths
# ------------------------------------------------------------------------------

os_prefix <- if (.Platform$OS.type == "unix") {
  "/home/ag_bioinf/"
} else {
  "G:/tiergenomik/AG_bioinf/"
}

# ------------------------------------------------------------------------------
# Source metric code + QUASAR helpers
# ------------------------------------------------------------------------------

source(file.path(
  os_prefix,
  "research", "Ruff_Sergej", "10_compare_deconvolution_methods",
  "analysis", "code", "calculate_metrics", "help_met.R"
))

quasar_r_dir <- file.path(
  os_prefix, "research", "Ruff_Sergej", "13_QUASAR",
  "analysis", "code", "quasar","quasar_wokflow", "R"
)

if (dir.exists(quasar_r_dir)) {
  quasar_sources <- list.files(quasar_r_dir, pattern = "\\.[Rr]$", full.names = TRUE)
  invisible(lapply(quasar_sources, source))
}

quasar_prop_metrics <- function(estimated_proportions, ground_truth_proportions, epsilon = 1e-12) {

  ground_truth_proportions <- as.matrix(ground_truth_proportions)
  estimated_proportions    <- as.matrix(estimated_proportions)

  if (!is.numeric(ground_truth_proportions)) stop("Ground truth must be numeric")
  if (!is.numeric(estimated_proportions))    stop("Estimated proportions must be numeric")

  common_samples   <- intersect(rownames(estimated_proportions), rownames(ground_truth_proportions))
  common_celltypes <- intersect(colnames(estimated_proportions), colnames(ground_truth_proportions))

  if (length(common_celltypes) == 0) {
    stop("No common cell types found.\n",
         "Estimated has: ",    paste(colnames(estimated_proportions),    collapse = ", "), "\n",
         "Ground truth has: ", paste(colnames(ground_truth_proportions), collapse = ", "))
  }
  if (length(common_samples) == 0) {
    stop("No common samples between estimated and ground truth proportions")
  }

  estimated_proportions    <- estimated_proportions[common_samples,    common_celltypes, drop = FALSE]
  ground_truth_proportions <- ground_truth_proportions[common_samples, common_celltypes, drop = FALSE]

  q_pm_check_input_type(estimated_proportions,    colnames(ground_truth_proportions), 2)
  q_pm_check_input_type(ground_truth_proportions, colnames(estimated_proportions),    2)

  # RMSE per cell type
  cell_type_rmse <- sqrt(colMeans((estimated_proportions - ground_truth_proportions)^2))

  cell_type_mad <- apply(abs(estimated_proportions - ground_truth_proportions), 2,
                         function(x) median(abs(x - median(x))))

  mean_ground_truth <- colMeans(ground_truth_proportions)

  # Normalized MAE per cell type
  compute_nmae <- function(Y, X) {
    if (length(Y) != length(X)) stop("Vectors must be of equal length.")
    na_mask <- !(is.na(X) | is.na(Y))
    X <- X[na_mask]; Y <- Y[na_mask]
    n <- length(X)
    if (n == 0) stop("No valid (non-NA) pairs remain for NMAE calculation.")
    range_X <- max(X) - min(X)
    if (range_X == 0) {
      if (all(X == Y)) return(0) else return(mean(abs(Y - X)))
    } else {
      return(mean(abs(Y - X) / range_X))
    }
  }

  cell_type_nmae <- sapply(common_celltypes, function(ct) {
    compute_nmae(estimated_proportions[, ct], ground_truth_proportions[, ct])
  })

  # Pearson correlation per cell type
  pearson_celltype_cor <- sapply(common_celltypes, function(ct) {
    est <- estimated_proportions[, ct]
    gt  <- ground_truth_proportions[, ct]
    if (sd(est) < epsilon) est <- est + rnorm(length(est), mean = 0, sd = epsilon)
    if (sd(gt)  < epsilon) gt  <- gt  + rnorm(length(gt),  mean = 0, sd = epsilon)
    cor(est, gt, method = "pearson")
  })

  # Spearman correlation per cell type
  spearman_celltype_cor <- sapply(common_celltypes, function(ct) {
    est <- estimated_proportions[, ct]
    gt  <- ground_truth_proportions[, ct]
    if (sd(est) < epsilon) est <- est + rnorm(length(est), mean = 0, sd = epsilon)
    if (sd(gt)  < epsilon) gt  <- gt  + rnorm(length(gt),  mean = 0, sd = epsilon)
    cor(est, gt, method = "spearman")
  })

  KL_div <- function(P, Q, eps = epsilon) {
    P <- P + eps; Q <- Q + eps
    sum(P * log(P / Q))
  }

  JSD_func <- function(P, Q, eps = epsilon) {
    P <- P / sum(P); Q <- Q / sum(Q)
    M <- 0.5 * (P + Q)
    sqrt(0.5 * KL_div(P, M, eps) + 0.5 * KL_div(Q, M, eps))
  }

  per_celltype_jsd <- sapply(common_celltypes, function(ct) {
    JSD_func(ground_truth_proportions[, ct], estimated_proportions[, ct], epsilon)
  })

  per_sample_jsd <- sapply(common_samples, function(sm) {
    JSD_func(ground_truth_proportions[sm, ], estimated_proportions[sm, ], epsilon)
  })

  message("\n[SUCCESS]: All metrics calculated!\n")

  return(list(
    cell_type_rmse             = cell_type_rmse,
    cell_type_mad              = cell_type_mad,
    cell_type_nmae             = cell_type_nmae,
    mean_ground_truth_for_nmae = mean_ground_truth,
    pearson_celltype_cor       = pearson_celltype_cor,
    spearman_celltype_cor      = spearman_celltype_cor,
    per_celltype_jsd           = per_celltype_jsd,
    per_sample_jsd             = per_sample_jsd
  ))
}

q_pm_check_input_type <- function(file, columns, option) {
  if (!option %in% c(1, 2)) stop("Invalid option. Please choose 1 for character or 2 for numeric.")
  expected_class <- if (option == 1) "character" else c("numeric", "integer")
  all_names <- colnames(file)
  for (col in columns) {
    if (!(col %in% all_names)) {
      stop("Column '", col, "' not found in file. Available column names: ", paste(all_names, collapse = ", "))
    }
    if (!inherits(file[, col], expected_class)) {
      stop("Error: Column '", col, "' must be of type ", expected_class, ".")
    }
  }
}

# ------------------------------------------------------------------------------
# Paths
# ------------------------------------------------------------------------------

data_root <- file.path(
  os_prefix, "research", "Ruff_Sergej",
  "10_compare_deconvolution_methods", "analysis", "data_derived"
)

exports_root <- file.path(
  os_prefix, "research", "Ruff_Sergej",
  "10_compare_deconvolution_methods", "analysis", "output_results_exports"
)

# ------------------------------------------------------------------------------
# Targets
# ------------------------------------------------------------------------------

targets <- list(
  dengue = list(
    gt_dir     = file.path(data_root, "dengue", "pseudo_bulk_all"),
    export_dir = file.path(exports_root, "dengue")
  ),
  covid = list(
    gt_dir     = file.path(data_root, "covid_immune_atlas", "pseudo_bulk_all"),
    export_dir = file.path(exports_root, "covid")
  )
)

# ------------------------------------------------------------------------------
# Methods
#
# is_rds_pred  : TRUE  -> predictions are per-file *.rds outputs that must be
#                         assembled into flat text files before evaluation
#                         (formerly `is_scaden`; now covers Scaden, DISSECT, TAPE)
# pred_pattern : regex matching the prediction .rds files inside the run dir
#                (only used when is_rds_pred = TRUE)
# ------------------------------------------------------------------------------

method_specs <- list(
  music = list(
    prefix        = "music_output",
    subfolder     = NULL,
    expr_gt_col   = FALSE,
    transpose_est = FALSE,
    is_rds_pred   = FALSE,
    pred_pattern  = NULL
  ),
  scaden = list(
    prefix        = "scaden_output",
    subfolder     = NULL,
    expr_gt_col   = "cell_proportions",
    transpose_est = FALSE,
    is_rds_pred   = TRUE,
    pred_pattern  = "_scaden_prediction\\.rds$"
  ),
  quasar = list(
    prefix        = "quasar_output",
    subfolder     = "no_bootstrap",
    expr_gt_col   = "cell_proportions",
    transpose_est = FALSE,
    is_rds_pred   = FALSE,
    pred_pattern  = NULL
  ),
  bayes = list(
    prefix        = "bayes_output",
    subfolder     = NULL,
    expr_gt_col   = FALSE,
    transpose_est = FALSE,
    is_rds_pred   = FALSE,
    pred_pattern  = NULL
  ),
  # ---- new methods -----------------------------------------------------------
  dissect = list(
    prefix        = "dissect_output",
    subfolder     = NULL,
    expr_gt_col   = FALSE,   # fractions stored directly as a numeric matrix/df
    transpose_est = FALSE,
    is_rds_pred   = TRUE,
    pred_pattern  = "_dissect_prediction\\.rds$"
  ),
  tape = list(
    prefix        = "tape_output",
    subfolder     = NULL,
    expr_gt_col   = FALSE,   # result$pred is a numeric matrix/df (samples x celltypes)
    transpose_est = FALSE,
    is_rds_pred   = TRUE,
    pred_pattern  = "_tape_prediction\\.rds$"
  ),
  omicstweezer = list(
    prefix        = "omicstweezer_output",
    subfolder     = NULL,
    expr_gt_col   = FALSE,   # result$pred is a numeric matrix/df (samples x celltypes)
    transpose_est = FALSE,
    is_rds_pred   = TRUE,
    pred_pattern  = "_tweezer_prediction\\.rds$"
  )
)

# ------------------------------------------------------------------------------
# Optional date override
#   Rscript run_metrics.R --date=20Mär2026
# or:
#   Sys.setenv(ANALYSIS_DATE_TAG = "20Mär2026")
# ------------------------------------------------------------------------------

args           <- commandArgs(trailingOnly = TRUE)
requested_date <- "03Jul2026"

for (a in args) {
  if (grepl("^--date=", a)) {
    requested_date <- sub("^--date=", "", a)
  }
}

if (is.na(requested_date) || !nzchar(requested_date)) {
  env_date <- Sys.getenv("ANALYSIS_DATE_TAG", unset = "")
  if (nzchar(env_date)) requested_date <- env_date
}

if (is.na(requested_date) || !nzchar(requested_date)) {
  requested_date <- NA_character_
}

# ------------------------------------------------------------------------------
# Helper 1: parse date tags like "20Mär2026"
# ------------------------------------------------------------------------------

parse_date_tag <- function(tag) {
  if (is.na(tag) || !nzchar(tag)) return(as.Date(NA))

  m     <- regexec("^(\\d{2})(.{3})(\\d{4})$", tag, perl = TRUE)
  parts <- regmatches(tag, m)[[1]]
  if (length(parts) != 4) return(as.Date(NA))

  day   <- parts[2]
  month <- trimws(parts[3])
  year  <- parts[4]

  month_map <- c(
    "Jan" = "01", "Feb" = "02", "Mär" = "03", "Mrz" = "03", "Mar" = "03",
    "Apr" = "04", "Mai" = "05", "May" = "05",
    "Jun" = "06", "Jul" = "07", "Aug" = "08",
    "Sep" = "09", "Okt" = "10", "Oct" = "10",
    "Nov" = "11", "Dez" = "12", "Dec" = "12"
  )

  if (!month %in% names(month_map)) return(as.Date(NA))
  as.Date(sprintf("%s-%s-%s", year, month_map[[month]], day))
}

# ------------------------------------------------------------------------------
# Helper 2: pick requested or latest run directory for one method
# ------------------------------------------------------------------------------

pick_run_dir <- function(base_dir, prefix, requested_date_tag = NA_character_) {
  if (!dir.exists(base_dir)) return(list(path = NULL, date_tag = NA_character_))

  esc_prefix <- gsub("([][{}()+*^$|\\\\?.])", "\\\\\\1", prefix)
  dirs       <- list.dirs(base_dir, recursive = FALSE, full.names = FALSE)

  candidates <- dirs[grepl(paste0("^", esc_prefix, "_?.+"), dirs, perl = TRUE)]
  if (length(candidates) == 0) return(list(path = NULL, date_tag = NA_character_))

  extract_date_tag <- function(x) sub(paste0("^", esc_prefix, "_?"), "", x, perl = TRUE)

  if (!is.na(requested_date_tag) && nzchar(requested_date_tag)) {
    exact_hits <- candidates[extract_date_tag(candidates) == requested_date_tag]
    if (length(exact_hits) >= 1) {
      return(list(path = file.path(base_dir, exact_hits[1]), date_tag = requested_date_tag))
    }
    message(sprintf(
      "WARN: requested date '%s' not found for '%s' in %s. Using latest available instead.",
      requested_date_tag, prefix, base_dir
    ))
  }

  date_tags    <- vapply(candidates, extract_date_tag, character(1))
  parsed_dates <- as.Date(vapply(date_tags, parse_date_tag, as.Date(NA)))

  if (all(is.na(parsed_dates))) {
    chosen <- sort(candidates, decreasing = TRUE)[1]
    return(list(path = file.path(base_dir, chosen), date_tag = extract_date_tag(chosen)))
  }

  chosen_dir <- candidates[which.max(parsed_dates)]
  list(path = file.path(base_dir, chosen_dir), date_tag = extract_date_tag(chosen_dir))
}

# ------------------------------------------------------------------------------
# Helper 3: generic extractor for any RDS prediction object
#   Handles: data.frame, matrix, torch_tensor, named numeric vector, list
# ------------------------------------------------------------------------------

extract_pred_from_rds <- function(x) {
  if (is.data.frame(x)) return(x)

  if (is.matrix(x)) return(as.data.frame(x, stringsAsFactors = FALSE))

  if (inherits(x, "torch_tensor")) {
    return(as.data.frame(as.array(x), stringsAsFactors = FALSE))
  }

  if (is.numeric(x) && is.null(dim(x))) {
    out <- as.data.frame(t(x), stringsAsFactors = FALSE)
    if (!is.null(names(x))) colnames(out) <- names(x)
    return(out)
  }

  if (is.list(x)) {
    preferred_slots <- c(
      "prediction", "predictions", "pred", "y_pred",
      "props", "proportions", "fractions", "result", "results"
    )
    for (nm in preferred_slots) {
      if (nm %in% names(x)) {
        out <- extract_pred_from_rds(x[[nm]])
        if (!is.null(out)) return(out)
      }
    }
    # fallback: recurse through unnamed / other elements, skip nn objects
    for (elt in x) {
      if (inherits(elt, c("nn_sequential", "nn_module"))) next
      out <- extract_pred_from_rds(elt)
      if (!is.null(out)) return(out)
    }
  }

  NULL
}

# ------------------------------------------------------------------------------
# Helper 4: assemble per-file RDS predictions into a temp directory of .txt
#   files that evaluate_proportion_estimates() can consume.
#
#   Works for Scaden, DISSECT, TAPE — or any future method that follows the
#   same one-RDS-per-bulk-file convention.
#
#   pred_pattern : regex matching prediction files (e.g. "_tape_prediction\\.rds$")
# ------------------------------------------------------------------------------

prepare_rds_pred_dir <- function(run_dir, gt_dir, pred_pattern, method_label = "method") {

  pred_files <- list.files(run_dir, pattern = pred_pattern, full.names = TRUE)
  if (length(pred_files) == 0) {
    stop(sprintf("No prediction files matching '%s' found in: %s", pred_pattern, run_dir))
  }

  gt_files <- list.files(gt_dir, pattern = "\\.rds$", full.names = TRUE)
  if (length(gt_files) == 0) {
    stop("No ground-truth .rds files found in: ", gt_dir)
  }

  # Numeric sort: 1,2,...,10 rather than 1,10,2,...
  # Extract the first integer embedded in the filename for ordering.
  extract_num <- function(paths) {
    suppressWarnings(as.numeric(regmatches(
      basename(paths),
      regexpr("\\d+", basename(paths))
    )))
  }

  pred_files <- pred_files[order(extract_num(pred_files), basename(pred_files))]
  gt_files   <- gt_files[order(extract_num(gt_files),   basename(gt_files))]

  if (length(pred_files) != length(gt_files)) {
    stop(sprintf(
      "%s prediction count (%d) does not match ground-truth count (%d).",
      method_label, length(pred_files), length(gt_files)
    ))
  }

  out_dir <- file.path(
    tempdir(),
    paste0(method_label, "_eval_", basename(run_dir), "_", format(Sys.time(), "%Y%m%d%H%M%S"))
  )
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

  for (i in seq_along(pred_files)) {
    raw_obj <- readRDS(pred_files[i])
    pred_df <- extract_pred_from_rds(raw_obj)

    if (is.null(pred_df)) {
      stop(sprintf(
        "Could not extract a prediction table from: %s | top-level class: %s",
        basename(pred_files[i]), paste(class(raw_obj), collapse = ", ")
      ))
    }

    # If accidentally transposed (one column, many rows) -> flip to one row
    if (ncol(pred_df) == 1 && nrow(pred_df) > 1) {
      pred_df <- as.data.frame(t(as.matrix(pred_df)), stringsAsFactors = FALSE)
    }

    # Ensure all values are numeric
    pred_df[] <- lapply(pred_df, function(z) as.numeric(as.character(z)))

    sample_stub <- file_path_sans_ext(basename(gt_files[i]))

    if (is.null(rownames(pred_df)) || all(rownames(pred_df) == as.character(seq_len(nrow(pred_df))))) {
      rownames(pred_df) <- if (nrow(pred_df) == 1) sample_stub else paste0(sample_stub, "_", seq_len(nrow(pred_df)))
    }

    out_file <- file.path(out_dir, paste0(sample_stub, ".txt"))

    write.table(
      pred_df,
      file      = out_file,
      sep       = "\t",
      quote     = FALSE,
      row.names = TRUE,
      col.names = NA
    )

    message(sprintf(
      "[INFO] %s: %s <-> %s",
      method_label, basename(gt_files[i]), basename(pred_files[i])
    ))
  }

  out_dir
}

# ------------------------------------------------------------------------------
# Run settings
# ------------------------------------------------------------------------------

#targets_to_run <- c("covid", "dengue")
targets_to_run <- c("covid")
methods_to_run <- names(method_specs)
# methods_to_run <- c("dissect", "tape")   # uncomment to run a subset

# ------------------------------------------------------------------------------
# Main
# ------------------------------------------------------------------------------

for (target_name in targets_to_run) {
  target <- targets[[target_name]]

  if (is.null(target)) {
    message(sprintf("SKIP: unknown target '%s'", target_name)); next
  }
  if (!dir.exists(target$gt_dir)) {
    message(sprintf("SKIP: ground-truth directory missing: %s", target$gt_dir)); next
  }
  if (!dir.exists(target$export_dir)) {
    message(sprintf("SKIP: export directory missing: %s", target$export_dir)); next
  }

  for (method_name in methods_to_run) {
    spec <- method_specs[[method_name]]

    run <- pick_run_dir(
      base_dir           = target$export_dir,
      prefix             = spec$prefix,
      requested_date_tag = requested_date
    )

    if (is.null(run$path)) {
      message(sprintf("SKIP: no run directory found for target=%s method=%s", target_name, method_name))
      next
    }

    date_tag <- run$date_tag
    if (is.na(date_tag) || !nzchar(date_tag)) date_tag <- format(Sys.Date(), "%Y%m%d")

    # ------------------------------------------------------------------
    # Resolve estimates_dir: either a flat directory (music, quasar, bayes)
    # or assembled on-the-fly from per-file RDS predictions (scaden, dissect, tape)
    # ------------------------------------------------------------------
    estimates_dir <- run$path

    if (!is.null(spec$subfolder) && nzchar(spec$subfolder)) {
      estimates_dir <- file.path(estimates_dir, spec$subfolder)
    }

    if (isTRUE(spec$is_rds_pred)) {
      estimates_dir <- tryCatch(
        prepare_rds_pred_dir(
          run_dir      = run$path,
          gt_dir       = target$gt_dir,
          pred_pattern = spec$pred_pattern,
          method_label = method_name
        ),
        error = function(e) {
          message(sprintf(
            "SKIP: failed to prepare RDS predictions for target=%s method=%s date=%s: %s",
            target_name, method_name, date_tag, e$message
          ))
          NULL
        }
      )
      if (is.null(estimates_dir)) next

    } else {
      if (!dir.exists(estimates_dir)) {
        message(sprintf(
          "SKIP: estimates directory missing for target=%s method=%s: %s",
          target_name, method_name, estimates_dir
        ))
        next
      }
    }

    # ------------------------------------------------------------------
    # Output paths
    # ------------------------------------------------------------------
    out_dir <- file.path(
      target$export_dir, "metrics",
      paste0(method_name, "_metrics_", date_tag)
    )
    dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

    out_xlsx <- file.path(out_dir, paste0(method_name, "_metrics_", date_tag, ".xlsx"))

    message(sprintf("Running: target=%s method=%s date=%s", target_name, method_name, date_tag))
    message(sprintf("  GT : %s", target$gt_dir))
    message(sprintf("  EST: %s", estimates_dir))
    message(sprintf("  OUT: %s", out_xlsx))

    ok <- tryCatch(
      {
        evaluate_proportion_estimates(
          ground_truth_dir  = target$gt_dir,
          estimates_dir     = estimates_dir,
          output_excel_path = out_xlsx,
          epsilon           = epsilon_val,
          expr_gt_col       = spec$expr_gt_col,
          transpose_gt      = FALSE,
          transpose_est     = spec$transpose_est
        )
        TRUE
      },
      error = function(e) {
        message(sprintf(
          "FAILED: target=%s method=%s date=%s -> %s",
          target_name, method_name, date_tag, e$message
        ))
        FALSE
      }
    )

    if (ok) message(sprintf("DONE: %s / %s", target_name, method_name))
  }
}

message("All metric runs finished.")