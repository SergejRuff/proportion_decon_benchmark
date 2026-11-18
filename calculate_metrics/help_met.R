


suppressPackageStartupMessages({
  library(openxlsx)
  library(readxl)
  library(dplyr)
  library(tidyr)
  library(ggplot2)
  library(stringr)
  library(forcats)
  library(gt)
  library(tools)
})



ensure_dir <- function(path) {
  if (!dir.exists(path)) {
    dir.create(path, recursive = TRUE)
    message("Folder created: ", path)
  } else {
    message("Folder already exists: ", path)
  }
}


# quasar_prop_metrics() appends the arithmetic mean to every metric vector as
# an element named "mean" (mean across cell types, or across samples for
# per_sample_jsd). This splits the result into
#   $values : the per-cell-type / per-sample vectors WITHOUT the "mean" entry
#   $mean   : named numeric vector of those means (one per metric)
# so per-cell-type tables and plots never pick up "mean" as a cell type.
split_quasar_metrics <- function(metrics) {
  has_mean <- vapply(metrics, function(v) "mean" %in% names(v), logical(1))
  if (!all(has_mean)) {
    stop("quasar_prop_metrics() returned no 'mean' element for: ",
         paste(names(metrics)[!has_mean], collapse = ", "),
         ". Update/reload the quasar package.")
  }
  list(
    values = lapply(metrics, function(v) v[names(v) != "mean"]),
    mean   = vapply(metrics, function(v) unname(v[["mean"]]), numeric(1))
  )
}


load_proportions_file <- function(path, expr_gt_col = NULL) {
  ext <- tolower(file_ext(path))

  if (ext == "rds") {
    obj <- readRDS(path)

    # --- Ground Truth ---
    if (is.list(obj) && "ground_truth_proportions" %in% names(obj)) {
      return(as.matrix(obj$ground_truth_proportions))
    }

    # --- Quasar estimates ---
    if (is.list(obj) && "cell_proportions" %in% names(obj)) {
      return(as.matrix(obj$cell_proportions))
    }

    # --- BayesPrism estimates ---
    if (isS4(obj) && "posterior.theta_f" %in% slotNames(obj)) {
      return(as.matrix(obj@posterior.theta_f@theta))
    }
    if (isS4(obj) && "mean_proportions" %in% slotNames(obj)) {
      return(as.matrix(obj@mean_proportions))
    }

    # --- Named list with expr_gt_col ---
    if (is.list(obj) && !is.null(expr_gt_col) && expr_gt_col %in% names(obj)) {
      return(as.matrix(obj[[expr_gt_col]]))
    }

    # --- Generic matrix or DF ---
    if (is.matrix(obj) || is.data.frame(obj)) {
      return(as.matrix(obj))
    }

    stop("RDS file format not recognized: ", path)
  }

  if (ext == "txt") {
    message("  [TXT] Detected text file")
    df <- read.delim(path, check.names = FALSE, stringsAsFactors = FALSE)
    rownames(df) <- df[[1]]
    df <- df[, -1, drop = FALSE]
    return(as.matrix(df))
  }

  stop("Unsupported file type: ", ext)
}


# evaluate_proportion_estimates <- function(ground_truth_dir,
#                                           estimates_dir,
#                                           output_excel_path,
#                                           epsilon = 1e-12,
#                                           expr_gt_col = NULL,
#                                           transpose_gt = FALSE,
#                                           transpose_est = FALSE) {
#   # Ensure output dir
#   if (!dir.exists(dirname(output_excel_path))) {
#     dir.create(dirname(output_excel_path), recursive = TRUE)
#   }

#   # Get GT & Estimates
#   gt_files <- sort(list.files(ground_truth_dir, pattern = "\\.rds$", full.names = TRUE))
#   est_all <- list.files(estimates_dir, pattern = "\\.rds$|\\.txt$", full.names = TRUE)
#   est_files <- sort(est_all[!grepl("log\\.txt$", est_all, ignore.case = TRUE)])

#   if (length(gt_files) != length(est_files)) {
#     stop(sprintf("Mismatch: %d GT files vs %d estimate files", length(gt_files), length(est_files)))
#   }

#   normalize_celltype_names <- function(nms) {
#     tolower(trimws(gsub("\\.", " ", nms)))
#   }

#   match_log <- character(length(gt_files))

#   metrics_list <- list(RMSE=list(), MAD=list(), NMAE=list(),
#                        MeanGT=list(), Pearson=list(), Spearman=list())

#   for (i in seq_along(gt_files)) {
#     gt_path <- gt_files[i]
#     est_path <- est_files[i]
#     msg <- sprintf("[INFO] GT: %s <-> Est: %s", basename(gt_path), basename(est_path))
#     message(msg)
#     match_log[i] <- msg

#     # Load
#     gt_mat <- load_proportions_file(gt_path, expr_gt_col)
#     est_mat <- load_proportions_file(est_path, expr_gt_col)

#     # Optional transpose
#     if (transpose_gt) gt_mat <- t(gt_mat)
#     if (transpose_est) est_mat <- t(est_mat)

#     # Clean colnames
#     colnames(gt_mat) <- normalize_celltype_names(colnames(gt_mat))
#     colnames(est_mat) <- normalize_celltype_names(colnames(est_mat))

#     # Match cols
#     common_cols <- intersect(colnames(gt_mat), colnames(est_mat))
#     if (!length(common_cols)) stop("No matching cell types for ", basename(gt_path))
#     gt_mat <- gt_mat[, common_cols, drop = FALSE]
#     est_mat <- est_mat[, common_cols, drop = FALSE]

#     # Match rows
#     rownames(est_mat) = rownames(gt_mat)
#     common_rows <- intersect(rownames(gt_mat), rownames(est_mat))
#     if (!length(common_rows)) stop("No matching samples for ", basename(gt_path))
#     gt_mat <- gt_mat[common_rows, , drop = FALSE]
#     est_mat <- est_mat[common_rows, , drop = FALSE]

#     print(head(rownames(est_mat)))
#     print(head(colnames(est_mat)))


#     metrics <- quasar_prop_metrics(est_mat, gt_mat, epsilon = epsilon)
#     run_name <- paste0("pair_", i)
#     metrics_list$RMSE[[run_name]]     <- metrics$cell_type_rmse
#     metrics_list$MAD[[run_name]]      <- metrics$cell_type_mad
#     metrics_list$NMAE[[run_name]]     <- metrics$cell_type_nmae
#     metrics_list$MeanGT[[run_name]]   <- metrics$mean_ground_truth_for_nmae
#     metrics_list$Pearson[[run_name]]  <- metrics$pearson_celltype_cor
#     metrics_list$Spearman[[run_name]] <- metrics$spearman_celltype_cor
#     metrics_list$JSD[[run_name]] <- metrics$spearman_celltype_cor
#   }


#   writeLines(match_log, file.path(dirname(output_excel_path), "match_log.txt"))

#   rmse_df     <- do.call(rbind, metrics_list$RMSE)
#   mad_df      <- do.call(rbind, metrics_list$MAD)
#   nmae_df     <- do.call(rbind, metrics_list$NMAE)
#   mean_gt_df  <- do.call(rbind, metrics_list$MeanGT)
#   pearson_df  <- do.call(rbind, metrics_list$Pearson)
#   spearman_df <- do.call(rbind, metrics_list$Spearman)

#   avg_df <- data.frame(
#     metric    = rep(c("RMSE", "MAD", "NMAE", "Pearson", "Spearman"), each = ncol(rmse_df)),
#     cell_type = rep(colnames(rmse_df), times = 5),
#     mean      = c(colMeans(rmse_df), colMeans(mad_df), colMeans(nmae_df),
#                   colMeans(pearson_df), colMeans(spearman_df)),
#     sd        = c(apply(rmse_df, 2, sd), apply(mad_df, 2, sd), apply(nmae_df, 2, sd),
#                   apply(pearson_df, 2, sd), apply(spearman_df, 2, sd)),
#     mean_ground_truth = rep(colMeans(mean_gt_df), times = 5)
#   )


#   wb <- createWorkbook()
#   addWorksheet(wb, "RMSE");     writeData(wb, "RMSE", rmse_df, rowNames = TRUE)
#   addWorksheet(wb, "MAD");      writeData(wb, "MAD", mad_df, rowNames = TRUE)
#   addWorksheet(wb, "NMAE");     writeData(wb, "NMAE", nmae_df, rowNames = TRUE)
#   addWorksheet(wb, "Mean_GT");  writeData(wb, "Mean_GT", mean_gt_df, rowNames = TRUE)
#   addWorksheet(wb, "Pearson");  writeData(wb, "Pearson", pearson_df, rowNames = TRUE)
#   addWorksheet(wb, "Spearman"); writeData(wb, "Spearman", spearman_df, rowNames = TRUE)
#   addWorksheet(wb, "Averages"); writeData(wb, "Averages", avg_df)

#   saveWorkbook(wb, file = output_excel_path, overwrite = TRUE)
#   message("[INFO] Metrics saved to: ", output_excel_path)
# }

evaluate_proportion_estimates <- function(ground_truth_dir,
                                          estimates_dir,
                                          output_excel_path,
                                          epsilon = 1e-12,
                                          expr_gt_col = NULL,
                                          transpose_gt = FALSE,
                                          transpose_est = FALSE) {
  # Ensure output dir
  if (!dir.exists(dirname(output_excel_path))) {
    dir.create(dirname(output_excel_path), recursive = TRUE)
  }
 
  # Get GT & Estimates
  gt_files <- sort(list.files(ground_truth_dir, pattern = "\\.rds$", full.names = TRUE))
  est_all <- list.files(estimates_dir, pattern = "\\.rds$|\\.txt$", full.names = TRUE)
  est_files <- sort(est_all[!grepl("log\\.txt$", est_all, ignore.case = TRUE)])
 
  if (length(gt_files) != length(est_files)) {
    stop(sprintf("Mismatch: %d GT files vs %d estimate files", length(gt_files), length(est_files)))
  }
 
  normalize_celltype_names <- function(nms) {
    tolower(trimws(gsub("\\.", " ", nms)))
  }
 
  match_log <- character(length(gt_files))
 
  metrics_list <- list(RMSE=list(), MAD=list(), NMAE=list(),
                       MeanGT=list(), Pearson=list(), Spearman=list())
 
  per_sample_jsd_long <- list()          # <-- per-SAMPLE JSD (long), the only JSD export
  run_means <- list()                    # <-- per-run means returned by quasar_prop_metrics

  for (i in seq_along(gt_files)) {
    gt_path <- gt_files[i]
    est_path <- est_files[i]
    msg <- sprintf("[INFO] GT: %s <-> Est: %s", basename(gt_path), basename(est_path))
    message(msg)
    match_log[i] <- msg
 
    # Load
    gt_mat <- load_proportions_file(gt_path, expr_gt_col)
    est_mat <- load_proportions_file(est_path, expr_gt_col)
 
    # Optional transpose
    if (transpose_gt) gt_mat <- t(gt_mat)
    if (transpose_est) est_mat <- t(est_mat)
 
    # Clean colnames
    colnames(gt_mat) <- normalize_celltype_names(colnames(gt_mat))
    colnames(est_mat) <- normalize_celltype_names(colnames(est_mat))
 
    # Match cols
    common_cols <- intersect(colnames(gt_mat), colnames(est_mat))
    if (!length(common_cols)) stop("No matching cell types for ", basename(gt_path))
    gt_mat <- gt_mat[, common_cols, drop = FALSE]
    est_mat <- est_mat[, common_cols, drop = FALSE]
 
    # Match rows
    rownames(est_mat) = rownames(gt_mat)
    common_rows <- intersect(rownames(gt_mat), rownames(est_mat))
    if (!length(common_rows)) stop("No matching samples for ", basename(gt_path))
    gt_mat <- gt_mat[common_rows, , drop = FALSE]
    est_mat <- est_mat[common_rows, , drop = FALSE]
 
    print(head(rownames(est_mat)))
    print(head(colnames(est_mat)))
 
 
    metrics_split <- split_quasar_metrics(
      quasar_prop_metrics(est_mat, gt_mat, epsilon = epsilon)
    )
    metrics <- metrics_split$values
    run_name <- paste0("pair_", i)
    run_means[[run_name]] <- metrics_split$mean
    metrics_list$RMSE[[run_name]]     <- metrics$cell_type_rmse
    metrics_list$MAD[[run_name]]      <- metrics$cell_type_mad
    metrics_list$NMAE[[run_name]]     <- metrics$cell_type_nmae
    metrics_list$MeanGT[[run_name]]   <- metrics$mean_ground_truth_for_nmae
    metrics_list$Pearson[[run_name]]  <- metrics$pearson_celltype_cor
    metrics_list$Spearman[[run_name]] <- metrics$spearman_celltype_cor
 
    # per-SAMPLE JSD: one value per sample in this pair -> long
    ps <- metrics$per_sample_jsd
    if (!is.null(ps) && length(ps)) {
      per_sample_jsd_long[[run_name]] <- data.frame(
        pair   = run_name,
        sample = if (!is.null(names(ps))) names(ps) else paste0(run_name, "_s", seq_along(ps)),
        jsd    = as.numeric(ps),
        stringsAsFactors = FALSE
      )
    }
  }
 
 
  writeLines(match_log, file.path(dirname(output_excel_path), "match_log.txt"))
 
  rmse_df     <- do.call(rbind, metrics_list$RMSE)
  mad_df      <- do.call(rbind, metrics_list$MAD)
  nmae_df     <- do.call(rbind, metrics_list$NMAE)
  mean_gt_df  <- do.call(rbind, metrics_list$MeanGT)
  pearson_df  <- do.call(rbind, metrics_list$Pearson)
  spearman_df <- do.call(rbind, metrics_list$Spearman)
 
  avg_df <- data.frame(
    metric    = rep(c("RMSE", "MAD", "NMAE", "Pearson", "Spearman"), each = ncol(rmse_df)),
    cell_type = rep(colnames(rmse_df), times = 5),
    mean      = c(colMeans(rmse_df), colMeans(mad_df), colMeans(nmae_df),
                  colMeans(pearson_df), colMeans(spearman_df)),
    sd        = c(apply(rmse_df, 2, sd), apply(mad_df, 2, sd), apply(nmae_df, 2, sd),
                  apply(pearson_df, 2, sd), apply(spearman_df, 2, sd)),
    mean_ground_truth = rep(colMeans(mean_gt_df), times = 5)
  )
 
  # per-sample JSD long table (pair | sample | jsd) -> drives the JSD boxplots
  jsd_sample_long <- if (length(per_sample_jsd_long)) {
    do.call(rbind, per_sample_jsd_long)
  } else {
    data.frame(pair = character(0), sample = character(0), jsd = numeric(0))
  }

  # per-run means across cell types (or samples for per_sample_jsd),
  # taken directly from the "mean" element of quasar_prop_metrics
  mean_per_run_df <- as.data.frame(do.call(rbind, run_means))


  wb <- createWorkbook()
  addWorksheet(wb, "RMSE");     writeData(wb, "RMSE", rmse_df, rowNames = TRUE)
  addWorksheet(wb, "MAD");      writeData(wb, "MAD", mad_df, rowNames = TRUE)
  addWorksheet(wb, "NMAE");     writeData(wb, "NMAE", nmae_df, rowNames = TRUE)
  addWorksheet(wb, "Mean_GT");  writeData(wb, "Mean_GT", mean_gt_df, rowNames = TRUE)
  addWorksheet(wb, "Pearson");  writeData(wb, "Pearson", pearson_df, rowNames = TRUE)
  addWorksheet(wb, "Spearman"); writeData(wb, "Spearman", spearman_df, rowNames = TRUE)
  addWorksheet(wb, "JSD_PerSample_Long"); writeData(wb, "JSD_PerSample_Long", jsd_sample_long)
  addWorksheet(wb, "Averages"); writeData(wb, "Averages", avg_df)
  addWorksheet(wb, "Mean_Per_Run"); writeData(wb, "Mean_Per_Run", mean_per_run_df, rowNames = TRUE)

  saveWorkbook(wb, file = output_excel_path, overwrite = TRUE)
  message("[INFO] Metrics saved to: ", output_excel_path)
}




# combine_metrics_files <- function(date_str, file_list, dataset_name, output_root) {
#   ensure_dir(output_root)

#   output_excel <- file.path(output_root,
#                             paste0(dataset_name, "_combined_metrics_", date_str, ".xlsx"))

#   combine_and_export_metrics(
#     file_list = file_list,
#     output_excel_path = output_excel
#   )

#   return(output_excel)
# }




# combine_and_export_metrics <- function(file_list, output_excel_path) {
#   read_method_file <- function(path) openxlsx::read.xlsx(path, sheet = "Averages")

#   # standardize names helper (same spirit as your plotting clean_names)
#   std_names <- function(nm) {
#     nm <- gsub("[^A-Za-z0-9]", "_", nm)
#     nm <- gsub("_+", "_", nm)
#     tolower(trimws(nm))
#   }

#   method_names <- names(file_list)
#   dfs <- list()

#   for (i in seq_along(file_list)) {
#     method <- method_names[i]
#     fpath  <- file_list[[i]]

#     if (!file.exists(fpath)) {
#       warning(sprintf("[SKIP] Metrics file not found for method '%s': %s", method, fpath))
#       next
#     }

#     message(sprintf("[INFO] Loading metrics for method '%s'", method))
#     dat <- read_method_file(fpath)

#     names(dat) <- std_names(names(dat))

#     # required columns in Averages
#     req <- c("metric", "cell_type", "mean", "sd")
#     miss <- setdiff(req, names(dat))
#     if (length(miss)) stop("Missing columns in ", fpath, ": ", paste(miss, collapse=", "))

#     # --- ensure mean_ground_truth exists (robust) ---
#     if (!"mean_ground_truth" %in% names(dat)) {
#       # pick any repaired variant like mean_ground_truth_1, mean_ground_truth_2, ...
#       gt_candidates <- grep("^mean_ground_truth", names(dat), value = TRUE)
#       if (length(gt_candidates) > 0) {
#         dat$mean_ground_truth <- dat[[gt_candidates[1]]]
#       } else {
#         # fallback: compute from Mean_GT sheet if available
#         gt_try <- try(openxlsx::read.xlsx(fpath, sheet = "Mean_GT"), silent = TRUE)
#         if (!inherits(gt_try, "try-error")) {
#           gt_df <- gt_try
#           # keep numeric columns only (Mean_GT was written with rowNames=TRUE, so first col may be character)
#           gt_num <- gt_df[, vapply(gt_df, is.numeric, logical(1)), drop = FALSE]
#           if (ncol(gt_num) > 0) {
#             gt_vec <- colMeans(gt_num, na.rm = TRUE)
#             gt_map <- data.frame(cell_type = names(gt_vec), mean_ground_truth = as.numeric(gt_vec))
#             dat <- dplyr::left_join(dat, gt_map, by = "cell_type")
#           }
#         }
#       }
#     }

#     # keep only what we need and rename mean/sd BEFORE join
#     keep <- c("metric", "cell_type", "mean", "sd")
#     if ("mean_ground_truth" %in% names(dat)) keep <- c(keep, "mean_ground_truth")
#     dat <- dat[, keep, drop = FALSE]

#     names(dat)[names(dat) == "mean"] <- paste0(method, "_mean")
#     names(dat)[names(dat) == "sd"]   <- paste0(method, "_sd")

#     dfs[[method]] <- dat
#   }

#   if (!length(dfs)) stop("[ERROR] No metric files found to combine.")

#   merged_df <- Reduce(function(x, y) dplyr::full_join(x, y, by = c("metric","cell_type")), dfs)

#   # collapse multiple GT columns if they exist
#   gt_cols <- grep("^mean_ground_truth", names(merged_df), value = TRUE)
#   if (length(gt_cols) > 1) {
#     merged_df$mean_ground_truth <- merged_df[[gt_cols[1]]]
#     for (k in gt_cols[-1]) merged_df$mean_ground_truth <- dplyr::coalesce(merged_df$mean_ground_truth, merged_df[[k]])
#     merged_df <- merged_df[, setdiff(names(merged_df), gt_cols), drop = FALSE]
#   }

#   # nice order
#   method_cols <- unlist(lapply(names(dfs), \(m) c(paste0(m,"_mean"), paste0(m,"_sd"))))
#   method_cols <- method_cols[method_cols %in% names(merged_df)]
#   base_cols <- c("metric","cell_type")
#   if ("mean_ground_truth" %in% names(merged_df)) {
#     merged_df <- merged_df[, c(base_cols,"mean_ground_truth",method_cols), drop = FALSE]
#   } else {
#     merged_df <- merged_df[, c(base_cols,method_cols), drop = FALSE]
#   }

#   metric_list <- split(merged_df, merged_df$metric)

#   wb <- openxlsx::createWorkbook()
#   for (metric_name in names(metric_list)) {
#     sheet_df <- metric_list[[metric_name]]
#     safe_name <- substr(gsub("[^A-Za-z0-9]", "_", metric_name), 1, 31)
#     openxlsx::addWorksheet(wb, safe_name)
#     openxlsx::writeData(wb, safe_name, sheet_df, rowNames = FALSE)
#   }

#   dir.create(dirname(output_excel_path), recursive = TRUE, showWarnings = FALSE)
#   openxlsx::saveWorkbook(wb, file = output_excel_path, overwrite = TRUE)
#   message("[INFO] Exported combined metrics to: ", output_excel_path)
# }


# generate_metrics_plots <- function(combined_excel_path, dataset_name, date_str,
#                                    digits_table = 5, digits_label = 3) {

#   clean_names <- function(df) {
#     names(df) <- names(df) |>
#       stringr::str_replace_all("[^A-Za-z0-9]", "_") |>
#       stringr::str_replace_all("_+", "_") |>
#       stringr::str_trim(side = "both") |>
#       tolower()
#     df
#   }

#   # make sure GT column exists under the exact name if any variant exists
#   ensure_gt <- function(df) {
#     if (!"mean_ground_truth" %in% names(df)) {
#       gt_candidates <- grep("^mean_ground_truth", names(df), value = TRUE)
#       if (length(gt_candidates) > 0) {
#         df$mean_ground_truth <- df[[gt_candidates[1]]]
#       }
#     }
#     df
#   }

#   make_gt_table <- function(df, digits) {
#     if (nrow(df) == 0) return(NULL)

#     mean_cols <- grep("_mean$", names(df), value = TRUE)
#     sd_cols   <- grep("_sd$", names(df), value = TRUE)
#     if (!length(mean_cols) || !length(sd_cols)) return(NULL)

#     methods <- gsub("_mean$", "", mean_cols)

#     out <- if ("mean_ground_truth" %in% names(df)) {
#       dplyr::select(df, cell_type, mean_ground_truth)
#     } else {
#       warning("[WARN] mean_ground_truth missing in ", dataset_name, " - GT column omitted from table.")
#       dplyr::select(df, cell_type)
#     }

#     for (m in methods) {
#       out[[m]] <- sprintf(paste0("%.", digits, "f ± %.", digits, "f"),
#                           df[[paste0(m, "_mean")]],
#                           df[[paste0(m, "_sd")]])
#     }

#     gt::gt(out) |>
#       gt::tab_header(title = gt::md(paste0("**Mean ± SD - ", dataset_name, "**"))) |>
#       gt::tab_options(table.font.size = gt::px(12))
#   }

#   plot_nmae_faceted <- function(df) {
#     if (nrow(df) == 0) return(NULL)

#     df_long <- df |>
#       tidyr::pivot_longer(
#         cols = dplyr::matches("_mean$|_sd$"),
#         names_to = c("method", ".value"),
#         names_pattern = "(.*)_(mean|sd)"
#       ) |>
#       dplyr::mutate(cell_type = stringr::str_wrap(cell_type, width = 25))

#     if (!("mean" %in% names(df_long) && "sd" %in% names(df_long))) return(NULL)

#     global_max <- suppressWarnings(max(df_long$mean + df_long$sd, na.rm = TRUE))
#     if (!is.finite(global_max) || global_max <= 0) return(NULL)

#     ggplot2::ggplot(df_long, ggplot2::aes(x = method, y = mean, color = method)) +
#       ggplot2::geom_point(size = 2) +
#       ggplot2::geom_errorbar(ggplot2::aes(ymin = mean - sd, ymax = mean + sd), width = 0.2) +
#       ggplot2::facet_wrap(~cell_type, scales = "fixed") +
#       ggplot2::coord_cartesian(ylim = c(0, global_max * 1.1)) +
#       ggplot2::labs(title = paste("NMAE per cell type -", dataset_name),
#                     x = "Method", y = "NMAE") +
#       ggplot2::theme_bw(base_size = 10) +
#       ggplot2::theme(legend.position = "none",
#                      strip.text = ggplot2::element_text(face = "bold", size = 8))
#   }

#   plot_pearson_heatmap_clean <- function(df, digits_label) {
#     if (nrow(df) == 0) return(NULL)

#     mean_cols <- grep("_mean$", names(df), value = TRUE)
#     if (!length(mean_cols)) return(NULL
#     )

#     methods <- gsub("_mean$", "", mean_cols)

#     heat_df <- lapply(methods, function(m) {
#       tibble::tibble(
#         cell_type = forcats::fct_rev(as.factor(df$cell_type)),
#         method    = m,
#         mean      = df[[paste0(m, "_mean")]],
#         sd        = df[[paste0(m, "_sd")]]
#       )
#     }) |>
#       dplyr::bind_rows() |>
#       dplyr::mutate(label = sprintf(paste0("%.", digits_label, "f (±%." , digits_label, "f)"), mean, sd),
#                     text_color = ifelse(mean > 0.5, "white", "black"))

#     ggplot2::ggplot(heat_df, ggplot2::aes(x = method, y = cell_type, fill = mean)) +
#       ggplot2::geom_tile(color = "white", linewidth = 0.4) +
#       ggplot2::geom_text(ggplot2::aes(label = label, color = text_color), size = 3) +
#       ggplot2::scale_color_identity() +
#       ggplot2::scale_fill_distiller(palette = "RdBu", limits = c(-1, 1), direction = 1, na.value = "grey90") +
#       ggplot2::labs(title = paste("Pearson correlation (mean ± sd) -", dataset_name),
#                     x = "Method", y = "Cell type", fill = "Mean") +
#       ggplot2::theme_minimal(base_size = 12) +
#       ggplot2::theme(legend.position = "right",
#                      panel.grid.major = ggplot2::element_blank(),
#                      panel.grid.minor = ggplot2::element_blank(),
#                      axis.text.x = ggplot2::element_text(face = "bold"),
#                      axis.text.y = ggplot2::element_text(size = 9, face = "bold"),
#                      plot.title  = ggplot2::element_text(size = 14, face = "bold", hjust = 0.5))
#   }

#   nmae_df    <- readxl::read_excel(combined_excel_path, sheet = "NMAE")    |> clean_names() |> ensure_gt()
#   pearson_df <- readxl::read_excel(combined_excel_path, sheet = "Pearson") |> clean_names() |> ensure_gt()

#   nmae_gt    <- make_gt_table(nmae_df, digits_table)
#   pearson_gt <- make_gt_table(pearson_df, digits_table)

#   nmae_plot    <- plot_nmae_faceted(nmae_df)
#   pearson_plot <- plot_pearson_heatmap_clean(pearson_df, digits_label)

#   plot_dir <- file.path(dirname(combined_excel_path), paste0(dataset_name, "_plots_", date_str))
#   ensure_dir(plot_dir)

#   if (!is.null(nmae_plot)) ggplot2::ggsave(file.path(plot_dir, paste0(dataset_name,"_NMAE_facet.png")),
#                                           nmae_plot, width = 13, height = 10, dpi = 300)
#   if (!is.null(pearson_plot)) ggplot2::ggsave(file.path(plot_dir, paste0(dataset_name,"_Pearson_heatmap.png")),
#                                               pearson_plot, width = 13, height = 10, dpi = 300)
#   if (!is.null(nmae_gt)) gt::gtsave(nmae_gt, file.path(plot_dir, paste0(dataset_name, "_NMAE_table.png")))
#   if (!is.null(pearson_gt)) gt::gtsave(pearson_gt, file.path(plot_dir, paste0(dataset_name, "_Pearson_table.png")))

#   message("[INFO] Finished plots/tables for ", dataset_name)

#   list(NMAE_table = nmae_gt,
#        Pearson_table = pearson_gt,
#        NMAE_plot = nmae_plot,
#        Pearson_plot = pearson_plot)
# }


# ============================================================================
#  Combine + plot deconvolution metrics  (RMSE / Pearson / per-sample JSD)
# ----------------------------------------------------------------------------
#  Changes vs the original NMAE version:
#   * RMSE replaces NMAE everywhere (sheet matched by keyword, so a metric
#     named "RMSE" or "cell_type_rmse" are both picked up automatically).
#   * RMSE  -> horizontal grouped BARPLOT: y = cell type (+ method), x = RMSE,
#             SD shown as horizontal whiskers, plus an "Average" category.
#   * JSD   -> per-cell-type BOXPLOTS from raw per-sample values:
#             y = cell type, x = JSD, methods faceted in ROWS, mean diamond.
#   * Pearson / RMSE / JSD each show AVERAGE-per-method performance inside
#     their plot, and a combined per-method SUMMARY HEATMAP is produced.
#
#  Per-sample JSD requirement (read this):
#   Boxplots need the raw per-sample values, which the aggregated `Averages`
#   sheet does not contain. `extract_per_sample_jsd()` reads them from each
#   source workbook. It auto-detects the sheet (name contains "jsd", else
#   "sample") and accepts either of these layouts:
#       long : columns  cell_type | sample | jsd
#       wide : a `sample` column + one numeric column per cell type
#   If your sheet differs, pass jsd_source_sheet= and/or adapt the column
#   name candidates below.
# ============================================================================

# ============================================================================
#  Combine + plot deconvolution metrics  (RMSE / Pearson / per-SAMPLE JSD)
# ----------------------------------------------------------------------------
#  JSD is whole-composition per SAMPLE (one value per sample, no cell-type
#  axis) -> drawn as one boxplot per method (distribution across samples).
#  Source sheet for JSD is "JSD_PerSample_Long" (written by help_met.R).
#
#  Methods share ONE colorblind-safe (Okabe-Ito) palette, so each method has
#  the same colour in the RMSE barplot and the JSD boxplot.
# ============================================================================
suppressPackageStartupMessages({
  library(openxlsx)
  library(readxl)
  library(dplyr)
  library(tidyr)
  library(ggplot2)
  library(stringr)
  library(forcats)
  library(gt)
  library(tools)
  library(tibble)
})

# =============================================================================
# Helpers
# =============================================================================

if (!exists("ensure_dir")) {
  ensure_dir <- function(p) {
    dir.create(p, recursive = TRUE, showWarnings = FALSE)
  }
}

.std_names <- function(nm) {
  nm <- gsub("[^A-Za-z0-9]", "_", nm)
  nm <- gsub("_+", "_", nm)
  tolower(trimws(nm))
}

# Display names used in every figure and table. Lookup is by lower-case
# alphanumerics, so raw keys ("tape_overall"), title-cased forms ("Tape
# Overall") and display names ("TAPE (overall)") all map to the same label.
METHOD_DISPLAY_NAMES <- c(
  quasar             = "QUASAR",
  quasarnoadapt      = "QUASAR (no adapt.)",
  bayesprism         = "BayesPrism",
  dissect            = "DISSECT",
  music              = "MuSiC",
  mead               = "MEAD",
  omicstweezer       = "OmicsTweezer",
  scaden             = "Scaden",
  rnasieve           = "RNA-Sieve",
  tape               = "TAPE",
  tapeoverall        = "TAPE (overall)",
  tapepersample      = "TAPE (per sample)",
  tapehighresolution = "TAPE (per sample)",
  tapehighres        = "TAPE (per sample)"
)

method_display_name <- function(x) {
  key <- tolower(gsub("[^A-Za-z0-9]", "", x))
  out <- unname(METHOD_DISPLAY_NAMES[key])
  ifelse(is.na(out), tools::toTitleCase(gsub("_", " ", x)), out)
}

# One colour per method, shared by all figures of the project.
METHOD_COLOURS <- c(
  "QUASAR"            = "#332288",
  "QUASAR (no adapt.)" = "#9C93D6",
  "BayesPrism"        = "#4477AA",
  "DISSECT"           = "#66CCEE",
  "MuSiC"             = "#228833",
  "OmicsTweezer"      = "#CCBB44",
  "Scaden"            = "#EE6677",
  "TAPE"              = "#AA3377",
  "TAPE (overall)"    = "#AA3377",
  "TAPE (per sample)" = "#D081A8",
  "MEAD"              = "#44AA99",
  "RNA-Sieve"         = "#882255"
)

.pretty_method <- function(x) {
  method_display_name(x)
}

# QUASAR variants (QUASAR, then its ablations) first, then the other methods alphabetically.
QUASAR_VARIANTS <- c("QUASAR", "QUASAR (no adapt.)")

order_methods_common <- function(methods) {
  methods <- unique(.pretty_method(methods))
  lead <- intersect(QUASAR_VARIANTS, methods)
  c(lead, sort(setdiff(methods, lead)))
}

# Professional colorblind-friendly palette, consistent across RMSE and JSD.
# Based on Paul Tol-style categorical colors.
make_method_palette <- function(methods) {
  method_order <- order_methods_common(methods)

  fixed_cols <- METHOD_COLOURS

  missing_methods <- setdiff(method_order, names(fixed_cols))

  if (length(missing_methods) > 0) {
    fallback_cols <- c(
      "#BBBBBB", "#44AA99", "#999933", "#882255",
      "#661100", "#6699CC", "#AA4466", "#DDCC77"
    )
    fallback_cols <- rep(fallback_cols, length.out = length(missing_methods))
    names(fallback_cols) <- missing_methods
    fixed_cols <- c(fixed_cols, fallback_cols)
  }

  fixed_cols[method_order]
}

# For Pearson heatmap:
# Quasar first, then a small whitespace gap, then other methods alphabetically.
make_heatmap_method_positions <- function(methods, gap_after_quasar = 0.45) {
  method_order <- order_methods_common(methods)

  lead <- intersect(QUASAR_VARIANTS, method_order)
  if (length(lead) && length(method_order) > length(lead)) {
    others <- setdiff(method_order, lead)
    x_pos <- c(
      stats::setNames(seq_along(lead), lead),
      stats::setNames(seq(length(lead) + 1 + gap_after_quasar,
                          by = 1,
                          length.out = length(others)), others)
    )
  } else {
    x_pos <- stats::setNames(seq_along(method_order), method_order)
  }

  list(
    method_order = names(x_pos),
    x_pos = x_pos
  )
}

rescale01 <- function(x) {
  r <- range(x, na.rm = TRUE)
  if (!is.finite(diff(r)) || diff(r) == 0) return(rep(0.5, length(x)))
  (x - r[1]) / diff(r)
}

# =============================================================================
# Driver wrapper
# =============================================================================

combine_metrics_files <- function(date_str,
                                  file_list,
                                  dataset_name,
                                  output_root,
                                  jsd_source_sheet = "JSD_PerSample_Long") {
  ensure_dir(output_root)

  output_excel <- file.path(
    output_root,
    paste0(dataset_name, "_combined_metrics_", date_str, ".xlsx")
  )

  combine_and_export_metrics(
    file_list         = file_list,
    output_excel_path = output_excel,
    jsd_source_sheet  = jsd_source_sheet
  )

  return(output_excel)
}

# =============================================================================
# Read per-sample JSD from each source workbook
# Returns: method | pair | sample | jsd
# =============================================================================

extract_per_sample_jsd <- function(file_list,
                                   source_sheet = "JSD_PerSample_Long",
                                   verbose = TRUE) {
  pick_sheet <- function(fpath) {
    sh <- openxlsx::getSheetNames(fpath)

    if (!is.null(source_sheet)) {
      hit <- sh[.std_names(sh) %in% .std_names(source_sheet)]
      if (length(hit)) return(hit[1])
    }

    cand <- sh[grepl("persamplejsd|jsd_persample|jsdpersample", .std_names(sh))]

    if (!length(cand)) {
      cand <- sh[grepl("sample", .std_names(sh)) & grepl("jsd", .std_names(sh))]
    }

    if (!length(cand)) {
      cand <- sh[grepl("jsd", .std_names(sh))]
    }

    if (length(cand)) cand[1] else NA_character_
  }

  rows <- list()

  for (i in seq_along(file_list)) {
    method <- names(file_list)[i]
    fpath  <- file_list[[i]]

    if (is.null(fpath) || !file.exists(fpath)) next

    sheet <- pick_sheet(fpath)

    if (is.na(sheet)) {
      if (verbose) {
        warning(sprintf("[JSD] No per-sample JSD sheet for '%s': %s", method, fpath))
      }
      next
    }

    dat <- try(openxlsx::read.xlsx(fpath, sheet = sheet), silent = TRUE)

    if (inherits(dat, "try-error") || is.null(dat) || !nrow(dat)) next

    names(dat) <- .std_names(names(dat))

    smp_col <- intersect(
      c("sample", "sample_id", "sampleid", "sample_name", "id"),
      names(dat)
    )[1]

    pair_col <- intersect(
      c("pair", "run", "file"),
      names(dat)
    )[1]

    val_col <- intersect(
      c("jsd", "per_sample_jsd", "value", "js_divergence", "jensen_shannon"),
      names(dat)
    )[1]

    if (is.na(val_col)) {
      num <- names(dat)[vapply(dat, is.numeric, logical(1))]
      if (length(num) == 1) val_col <- num
    }

    if (is.na(val_col)) {
      if (verbose) {
        warning(sprintf(
          "[JSD] Could not find a JSD value column for '%s' in sheet '%s'",
          method, sheet
        ))
      }
      next
    }

    long <- data.frame(
      method = method,
      pair   = if (!is.na(pair_col)) as.character(dat[[pair_col]]) else NA_character_,
      sample = if (!is.na(smp_col)) {
        as.character(dat[[smp_col]])
      } else {
        paste0(method, "_s", seq_len(nrow(dat)))
      },
      jsd = suppressWarnings(as.numeric(dat[[val_col]])),
      stringsAsFactors = FALSE
    )

    long <- long[is.finite(long$jsd), , drop = FALSE]

    if (nrow(long)) rows[[method]] <- long
  }

  if (!length(rows)) return(NULL)

  dplyr::bind_rows(rows)
}

# =============================================================================
# Combine aggregated metrics and export per-sample JSD
# =============================================================================

combine_and_export_metrics <- function(file_list,
                                       output_excel_path,
                                       jsd_source_sheet = "JSD_PerSample_Long") {
  read_method_file <- function(path) {
    openxlsx::read.xlsx(path, sheet = "Averages")
  }

  method_names <- names(file_list)
  dfs <- list()

  for (i in seq_along(file_list)) {
    method <- method_names[i]
    fpath  <- file_list[[i]]

    if (!file.exists(fpath)) {
      warning(sprintf("[SKIP] Metrics file not found for method '%s': %s", method, fpath))
      next
    }

    message(sprintf("[INFO] Loading metrics for method '%s'", method))

    dat <- read_method_file(fpath)
    names(dat) <- .std_names(names(dat))

    req  <- c("metric", "cell_type", "mean", "sd")
    miss <- setdiff(req, names(dat))

    if (length(miss)) {
      stop("Missing columns in ", fpath, ": ", paste(miss, collapse = ", "))
    }

    if (!"mean_ground_truth" %in% names(dat)) {
      gt_candidates <- grep("^mean_ground_truth", names(dat), value = TRUE)

      if (length(gt_candidates) > 0) {
        dat$mean_ground_truth <- dat[[gt_candidates[1]]]
      } else {
        gt_try <- try(openxlsx::read.xlsx(fpath, sheet = "Mean_GT"), silent = TRUE)

        if (!inherits(gt_try, "try-error")) {
          gt_num <- gt_try[, vapply(gt_try, is.numeric, logical(1)), drop = FALSE]

          if (ncol(gt_num) > 0) {
            gt_vec <- colMeans(gt_num, na.rm = TRUE)

            gt_map <- data.frame(
              cell_type = names(gt_vec),
              mean_ground_truth = as.numeric(gt_vec),
              stringsAsFactors = FALSE
            )

            dat <- dplyr::left_join(dat, gt_map, by = "cell_type")
          }
        }
      }
    }

    keep <- c("metric", "cell_type", "mean", "sd")

    if ("mean_ground_truth" %in% names(dat)) {
      keep <- c(keep, "mean_ground_truth")
    }

    dat <- dat[, keep, drop = FALSE]

    names(dat)[names(dat) == "mean"] <- paste0(method, "_mean")
    names(dat)[names(dat) == "sd"]   <- paste0(method, "_sd")

    dfs[[method]] <- dat
  }

  if (!length(dfs)) stop("[ERROR] No metric files found to combine.")

  merged_df <- Reduce(
    function(x, y) dplyr::full_join(x, y, by = c("metric", "cell_type")),
    dfs
  )

  gt_cols <- grep("^mean_ground_truth", names(merged_df), value = TRUE)

  if (length(gt_cols) > 1) {
    merged_df$mean_ground_truth <- merged_df[[gt_cols[1]]]

    for (k in gt_cols[-1]) {
      merged_df$mean_ground_truth <- dplyr::coalesce(
        merged_df$mean_ground_truth,
        merged_df[[k]]
      )
    }

    merged_df <- merged_df[, setdiff(names(merged_df), gt_cols), drop = FALSE]
  }

  method_cols <- unlist(lapply(names(dfs), function(m) {
    c(paste0(m, "_mean"), paste0(m, "_sd"))
  }))

  method_cols <- method_cols[method_cols %in% names(merged_df)]
  base_cols   <- c("metric", "cell_type")

  if ("mean_ground_truth" %in% names(merged_df)) {
    merged_df <- merged_df[, c(base_cols, "mean_ground_truth", method_cols), drop = FALSE]
  } else {
    merged_df <- merged_df[, c(base_cols, method_cols), drop = FALSE]
  }

  metric_list <- split(merged_df, merged_df$metric)

  wb <- openxlsx::createWorkbook()

  for (metric_name in names(metric_list)) {
    sheet_df  <- metric_list[[metric_name]]
    safe_name <- substr(gsub("[^A-Za-z0-9]", "_", metric_name), 1, 31)

    openxlsx::addWorksheet(wb, safe_name)
    openxlsx::writeData(wb, safe_name, sheet_df, rowNames = FALSE)
  }

  jsd_long <- tryCatch(
    extract_per_sample_jsd(file_list, source_sheet = jsd_source_sheet),
    error = function(e) {
      warning(conditionMessage(e))
      NULL
    }
  )

  if (!is.null(jsd_long) && nrow(jsd_long)) {
    openxlsx::addWorksheet(wb, "JSD_PerSample_Long")
    openxlsx::writeData(wb, "JSD_PerSample_Long", jsd_long, rowNames = FALSE)

    message(
      "[INFO] Stored per-sample JSD: ",
      nrow(jsd_long),
      " rows across ",
      length(unique(jsd_long$method)),
      " methods."
    )
  } else {
    message("[WARN] No per-sample JSD found -> JSD boxplot will be skipped.")
  }

  dir.create(dirname(output_excel_path), recursive = TRUE, showWarnings = FALSE)

  openxlsx::saveWorkbook(wb, file = output_excel_path, overwrite = TRUE)

  message("[INFO] Exported combined metrics to: ", output_excel_path)
}

# =============================================================================
# Generate plots and tables
# =============================================================================
generate_metrics_plots <- function(combined_excel_path,
                                   dataset_name,
                                   date_str,
                                   digits_table = 5,
                                   digits_label = 3) {
  clean_names <- function(df) {
    names(df) <- names(df) |>
      stringr::str_replace_all("[^A-Za-z0-9]", "_") |>
      stringr::str_replace_all("_+", "_") |>
      stringr::str_trim(side = "both") |>
      tolower()

    df
  }

  ensure_gt <- function(df) {
    if (!"mean_ground_truth" %in% names(df)) {
      gt_candidates <- grep("^mean_ground_truth", names(df), value = TRUE)

      if (length(gt_candidates) > 0) {
        df$mean_ground_truth <- df[[gt_candidates[1]]]
      }
    }

    df
  }

  # ---------------------------------------------------------------------------
  # Pick a readable text colour per heatmap tile based on the *actual* fill
  # luminance, instead of a single threshold on the value. Dark tiles (the
  # saturated red and blue ends of RdBu) get white text; light / mid tiles get
  # black text. This keeps every label high-contrast when projected on a slide.
  #
  # The ramp mirrors scale_fill_distiller(palette = "RdBu", direction = 1),
  # so the luminance we compute matches what is actually rendered.
  # ---------------------------------------------------------------------------
  contrast_text_color <- function(values, limits = c(-1, 1)) {
    pal  <- RColorBrewer::brewer.pal(7, "RdBu")        # direction = 1 -> red low, blue high
    ramp <- scales::gradient_n_pal(pal)

    s <- scales::rescale(values, from = limits, to = c(0, 1))
    s <- pmin(pmax(s, 0), 1)
    s[is.na(s)] <- 0.5                                 # NA tiles render white -> dark text

    rgb <- grDevices::col2rgb(ramp(s)) / 255

    lin <- function(ch) {
      ifelse(ch <= 0.03928, ch / 12.92, ((ch + 0.055) / 1.055)^2.4)
    }

    L <- 0.2126 * lin(rgb[1, ]) +
         0.7152 * lin(rgb[2, ]) +
         0.0722 * lin(rgb[3, ])

    ifelse(L < 0.42, "white", "black")
  }

  to_long <- function(df) {
    df |>
      tidyr::pivot_longer(
        cols          = dplyr::matches("_mean$|_sd$"),
        names_to      = c("method", ".value"),
        names_pattern = "(.*)_(mean|sd)"
      ) |>
      dplyr::mutate(method = .pretty_method(method))
  }

  make_gt_table <- function(df, digits, metric_label) {
    if (is.null(df) || nrow(df) == 0) return(NULL)

    mean_cols <- grep("_mean$", names(df), value = TRUE)
    sd_cols   <- grep("_sd$", names(df), value = TRUE)

    if (!length(mean_cols) || !length(sd_cols)) return(NULL)

    methods <- gsub("_mean$", "", mean_cols)

    out <- if ("mean_ground_truth" %in% names(df)) {
      dplyr::select(df, cell_type, mean_ground_truth)
    } else {
      dplyr::select(df, cell_type)
    }

    for (m in methods) {
      out[[.pretty_method(m)]] <- sprintf(
        paste0("%.", digits, "f \u00b1 %.", digits, "f"),
        df[[paste0(m, "_mean")]],
        df[[paste0(m, "_sd")]]
      )
    }

    gt::gt(out) |>
      gt::tab_header(
        title = gt::md(
          paste0("**", metric_label, " (Mean \u00b1 SD) - ", dataset_name, "**")
        )
      ) |>
      gt::tab_options(table.font.size = gt::px(12))
  }

  plot_rmse_barplot <- function(df, method_pal) {
    if (is.null(df) || nrow(df) == 0) return(NULL)

    long <- to_long(df)

    if (!all(c("mean", "sd") %in% names(long))) return(NULL)

    long <- long |>
      dplyr::mutate(sd = ifelse(is.na(sd), 0, sd)) |>
      dplyr::filter(is.finite(mean))

    avg <- long |>
      dplyr::group_by(method) |>
      dplyr::summarise(
        avg_mean = mean(mean, na.rm = TRUE),
        avg_sd   = stats::sd(mean, na.rm = TRUE),
        .groups  = "drop"
      ) |>
      dplyr::transmute(
        method,
        cell_type = "\u00d8 Average",
        mean = avg_mean,
        sd   = ifelse(is.na(avg_sd), 0, avg_sd)
      )

    plot_df <- dplyr::bind_rows(
      long[, c("method", "cell_type", "mean", "sd")],
      avg
    )

    cts <- setdiff(unique(plot_df$cell_type), "\u00d8 Average")

    plot_df$cell_type <- factor(
      plot_df$cell_type,
      levels = c(sort(cts, decreasing = TRUE), "\u00d8 Average")
    )

    plot_df$method <- factor(
      plot_df$method,
      levels = names(method_pal)
    )

    max_x <- suppressWarnings(max(plot_df$mean + plot_df$sd, na.rm = TRUE))

    if (!is.finite(max_x) || max_x <= 0) {
      max_x <- 1
    }

    n_ct <- length(levels(plot_df$cell_type))

    sep_y <- if (n_ct > 1) {
      seq(1.5, n_ct - 0.5, by = 1)
    } else {
      numeric(0)
    }

    dodge <- ggplot2::position_dodge(width = 0.82)

    ggplot2::ggplot(plot_df, ggplot2::aes(x = mean, y = cell_type, fill = method)) +
      ggplot2::geom_hline(
        yintercept = sep_y,
        colour = "grey82",
        linewidth = 0.55
      ) +
      ggplot2::geom_col(
        position = dodge,
        width = 0.68,
        colour = NA
      ) +
      ggplot2::geom_errorbarh(
        ggplot2::aes(
          xmin = pmax(mean - sd, 0),
          xmax = mean + sd
        ),
        position = dodge,
        height = 0.22,
        colour = "grey20",
        linewidth = 0.42
      ) +
      ggplot2::scale_fill_manual(values = method_pal, drop = FALSE) +
      ggplot2::scale_x_continuous(
        limits = c(0, max_x * 1.05),
        expand = ggplot2::expansion(mult = c(0, 0))
      ) +
      ggplot2::labs(
        title = paste("RMSE per cell type -", dataset_name),
        x = "RMSE",
        y = "Cell type",
        fill = "Method"
      ) +
      ggplot2::theme_bw(base_size = 11) +
      ggplot2::theme(
        legend.position = "right",
        legend.text = ggplot2::element_text(size = 11),
        legend.title = ggplot2::element_text(size = 12, face = "bold"),
        panel.grid.major.y = ggplot2::element_blank(),
        panel.grid.minor = ggplot2::element_blank(),
        panel.grid.major.x = ggplot2::element_line(colour = "grey90", linewidth = 0.4),
        panel.border = ggplot2::element_rect(colour = "grey45", fill = NA, linewidth = 0.5),
        axis.title = ggplot2::element_text(face = "bold", size = 12),
        axis.text.y = ggplot2::element_text(face = "bold", size = 10),
        axis.text.x = ggplot2::element_text(size = 10.5),
        plot.title = ggplot2::element_text(face = "bold", hjust = 0.5, size = 13)
      )
  }

  plot_pearson_heatmap <- function(df, digits_label) {
    if (is.null(df) || nrow(df) == 0) return(NULL)

    mean_cols <- grep("_mean$", names(df), value = TRUE)

    if (!length(mean_cols)) return(NULL)

    methods <- gsub("_mean$", "", mean_cols)

    heat_df <- lapply(methods, function(m) {
      tibble::tibble(
        cell_type = as.character(df$cell_type),
        method    = .pretty_method(m),
        mean      = df[[paste0(m, "_mean")]],
        sd        = df[[paste0(m, "_sd")]]
      )
    }) |>
      dplyr::bind_rows()

    avg_row <- heat_df |>
      dplyr::group_by(method) |>
      dplyr::summarise(
        cell_type = "\u00d8 Average",
        mean = mean(mean, na.rm = TRUE),
        sd   = stats::sd(mean, na.rm = TRUE),
        .groups = "drop"
      )

    heat_df <- dplyr::bind_rows(heat_df, avg_row)

    cts <- setdiff(unique(heat_df$cell_type), "\u00d8 Average")

    heat_df$cell_type <- factor(
      heat_df$cell_type,
      levels = c(sort(cts, decreasing = TRUE), "\u00d8 Average")
    )

    pos <- make_heatmap_method_positions(heat_df$method, gap_after_quasar = 0.45)

    heat_df$x_pos <- unname(pos$x_pos[as.character(heat_df$method)])

    heat_df <- heat_df |>
      dplyr::mutate(
        label = dplyr::case_when(
          is.na(mean) ~ "",
          TRUE ~ sprintf(
            paste0("%.", digits_label, "f\n(\u00b1%.", digits_label, "f)"),
            mean,
            ifelse(is.na(sd), 0, sd)
          )
        ),
        text_color = contrast_text_color(mean)
      )

    ggplot2::ggplot(
      heat_df,
      ggplot2::aes(x = x_pos, y = cell_type, fill = mean)
    ) +
      ggplot2::geom_tile(
        color = "white",
        linewidth = 0.65,
        width = 0.92,
        height = 0.92
      ) +
      ggplot2::geom_text(
        ggplot2::aes(label = label, color = text_color),
        size = 3.4,
        fontface = "bold",
        lineheight = 0.9
      ) +
      ggplot2::scale_color_identity() +
      ggplot2::scale_x_continuous(
        breaks = unname(pos$x_pos),
        labels = names(pos$x_pos),
        expand = ggplot2::expansion(add = c(0.45, 0.45))
      ) +
      ggplot2::scale_fill_distiller(
        palette = "RdBu",
        limits = c(-1, 1),
        direction = 1,
        na.value = "white"
      ) +
      ggplot2::labs(
        title = paste("Pearson correlation (mean \u00b1 sd) -", dataset_name),
        x = "Method",
        y = "Cell type",
        fill = "Mean"
      ) +
      ggplot2::theme_minimal(base_size = 12) +
      ggplot2::theme(
        legend.position = "right",
        legend.text = ggplot2::element_text(size = 11),
        legend.title = ggplot2::element_text(size = 12, face = "bold"),
        panel.grid = ggplot2::element_blank(),
        axis.text.x = ggplot2::element_text(face = "bold", angle = 0, hjust = 0.5, size = 11),
        axis.text.y = ggplot2::element_text(size = 11, face = "bold"),
        axis.title = ggplot2::element_text(face = "bold", size = 13),
        plot.title = ggplot2::element_text(size = 14, face = "bold", hjust = 0.5)
      )
  }

  plot_jsd_boxplot <- function(jsd_long, method_pal) {
    if (is.null(jsd_long) || nrow(jsd_long) == 0) return(NULL)

    d <- jsd_long |>
      dplyr::mutate(method = .pretty_method(method)) |>
      dplyr::filter(is.finite(jsd))

    if (!nrow(d)) return(NULL)

    d$method <- factor(d$method, levels = names(method_pal))

    max_x <- suppressWarnings(max(d$jsd, na.rm = TRUE))

    if (!is.finite(max_x) || max_x <= 0) {
      max_x <- 1
    }

    ggplot2::ggplot(d, ggplot2::aes(x = jsd, y = method, fill = method)) +
      ggplot2::geom_boxplot(
        outlier.size = 0.65,
        linewidth = 0.42,
        alpha = 0.95,
        width = 0.62,
        colour = "grey25"
      ) +
      ggplot2::stat_summary(
        fun = mean,
        geom = "point",
        shape = 23,
        size = 2.35,
        fill = "white",
        colour = "black",
        stroke = 0.55
      ) +
      ggplot2::scale_fill_manual(values = method_pal, drop = FALSE) +
      ggplot2::scale_x_continuous(
        limits = c(0, max_x * 1.05),
        expand = ggplot2::expansion(mult = c(0, 0))
      ) +
      ggplot2::labs(
        title = paste("Per-sample JSD per method -", dataset_name),
        x = "JSD (per sample)",
        y = "Method"
      ) +
      ggplot2::theme_bw(base_size = 11) +
      ggplot2::theme(
        legend.position = "none",
        panel.grid.minor = ggplot2::element_blank(),
        panel.grid.major.y = ggplot2::element_blank(),
        panel.grid.major.x = ggplot2::element_line(colour = "grey90", linewidth = 0.4),
        panel.border = ggplot2::element_rect(colour = "grey45", fill = NA, linewidth = 0.5),
        axis.title = ggplot2::element_text(face = "bold", size = 12),
        axis.text.y = ggplot2::element_text(face = "bold", size = 11),
        axis.text.x = ggplot2::element_text(size = 10.5),
        plot.title = ggplot2::element_text(face = "bold", hjust = 0.5, size = 13)
      )
  }

  plot_summary_heatmap <- function(rmse_df, pearson_df, jsd_long) {
    method_avg <- function(df, lower_is_better) {
      if (is.null(df) || nrow(df) == 0) return(NULL)

      mean_cols <- grep("_mean$", names(df), value = TRUE)

      if (!length(mean_cols)) return(NULL)

      tibble::tibble(
        method = .pretty_method(gsub("_mean$", "", mean_cols)),
        value  = vapply(
          mean_cols,
          function(cn) mean(df[[cn]], na.rm = TRUE),
          numeric(1)
        ),
        lower_is_better = lower_is_better
      )
    }

    parts <- list()

    p <- method_avg(pearson_df, FALSE)
    if (!is.null(p)) parts$Pearson <- p

    r <- method_avg(rmse_df, TRUE)
    if (!is.null(r)) parts$RMSE <- r

    if (!is.null(jsd_long) && nrow(jsd_long)) {
      parts$JSD <- jsd_long |>
        dplyr::group_by(method) |>
        dplyr::summarise(
          value = mean(jsd, na.rm = TRUE),
          .groups = "drop"
        ) |>
        dplyr::mutate(
          method = .pretty_method(method),
          lower_is_better = TRUE
        )
    }

    if (!length(parts)) return(NULL)

    summ <- dplyr::bind_rows(parts, .id = "metric") |>
      dplyr::group_by(metric) |>
      dplyr::mutate(
        score = if (lower_is_better[1]) {
          1 - rescale01(value)
        } else {
          rescale01(value)
        }
      ) |>
      dplyr::ungroup() |>
      dplyr::mutate(
        metric = factor(metric, levels = c("Pearson", "RMSE", "JSD")),
        method = factor(method, levels = order_methods_common(method)),
        label  = sprintf("%.3f", value)
      )

    ggplot2::ggplot(summ, ggplot2::aes(x = metric, y = method, fill = score)) +
      ggplot2::geom_tile(color = "white", linewidth = 0.55) +
      ggplot2::geom_text(
        ggplot2::aes(label = label, color = ifelse(score > 0.55, "white", "black")),
        size = 3.7,
        fontface = "bold"
      ) +
      ggplot2::scale_color_identity() +
      ggplot2::scale_fill_distiller(
        palette = "Greens",
        direction = 1,
        limits = c(0, 1),
        na.value = "grey90"
      ) +
      ggplot2::labs(
        title = paste("Average performance per method -", dataset_name),
        x = "Metric",
        y = "Method",
        fill = "Score"
      ) +
      ggplot2::theme_minimal(base_size = 12) +
      ggplot2::theme(
        panel.grid = ggplot2::element_blank(),
        legend.text = ggplot2::element_text(size = 11),
        legend.title = ggplot2::element_text(size = 12, face = "bold"),
        axis.text = ggplot2::element_text(face = "bold", size = 12),
        axis.title = ggplot2::element_text(face = "bold", size = 13),
        plot.title = ggplot2::element_text(face = "bold", hjust = 0.5, size = 14)
      )
  }

  make_jsd_table <- function(jsd_long, digits) {
    if (is.null(jsd_long) || nrow(jsd_long) == 0) return(NULL)

    tab <- jsd_long |>
      dplyr::mutate(method = .pretty_method(method)) |>
      dplyr::group_by(method) |>
      dplyr::summarise(
        mean_sd = sprintf(
          paste0("%.", digits, "f \u00b1 %.", digits, "f"),
          mean(jsd, na.rm = TRUE),
          stats::sd(jsd, na.rm = TRUE)
        ),
        Median = round(stats::median(jsd, na.rm = TRUE), digits),
        n = dplyr::n(),
        .groups = "drop"
      ) |>
      dplyr::arrange(Median)

    names(tab)[names(tab) == "mean_sd"] <- "Mean \u00b1 SD"

    gt::gt(tab) |>
      gt::tab_header(
        title = gt::md(paste0("**Per-sample JSD - ", dataset_name, "**"))
      ) |>
      gt::tab_options(table.font.size = gt::px(12))
  }

  # ===========================================================================
  # Load sheets
  # ===========================================================================

  sheets <- readxl::excel_sheets(combined_excel_path)

  find_sheet <- function(keyword) {
    key <- gsub("[^a-z0-9]", "", tolower(keyword))
    hit <- sheets[grepl(key, gsub("[^a-z0-9]", "", tolower(sheets)))]

    if (length(hit)) hit[1] else NA_character_
  }

  read_sheet <- function(name) {
    if (is.na(name)) return(NULL)

    readxl::read_excel(combined_excel_path, sheet = name) |>
      clean_names() |>
      ensure_gt()
  }

  rmse_df    <- read_sheet(find_sheet("rmse"))
  pearson_df <- read_sheet(find_sheet("pearson"))

  jsd_sheet <- find_sheet("jsdpersamplelong")

  if (is.na(jsd_sheet)) {
    jsd_sheet <- find_sheet("persamplejsd")
  }

  jsd_long <- if (!is.na(jsd_sheet)) {
    readxl::read_excel(combined_excel_path, sheet = jsd_sheet) |>
      clean_names()
  } else {
    NULL
  }

  if (!is.null(jsd_long) && !"jsd" %in% names(jsd_long)) {
    vcand <- intersect(c("value", "per_sample_jsd"), names(jsd_long))[1]

    if (!is.na(vcand)) {
      names(jsd_long)[names(jsd_long) == vcand] <- "jsd"
    }
  }

  if (is.null(rmse_df)) {
    warning("[WARN] No RMSE sheet found in ", combined_excel_path)
  }

  if (is.null(pearson_df)) {
    warning("[WARN] No Pearson sheet found in ", combined_excel_path)
  }

  # ===========================================================================
  # Shared method palette
  # ===========================================================================

  all_methods <- character(0)

  if (!is.null(rmse_df)) {
    all_methods <- c(
      all_methods,
      .pretty_method(gsub("_mean$", "", grep("_mean$", names(rmse_df), value = TRUE)))
    )
  }

  if (!is.null(pearson_df)) {
    all_methods <- c(
      all_methods,
      .pretty_method(gsub("_mean$", "", grep("_mean$", names(pearson_df), value = TRUE)))
    )
  }

  if (!is.null(jsd_long) && "method" %in% names(jsd_long)) {
    all_methods <- c(all_methods, .pretty_method(unique(jsd_long$method)))
  }

  method_pal <- make_method_palette(unique(all_methods))

  # ===========================================================================
  # Build plots and tables
  # ===========================================================================

  rmse_plot    <- plot_rmse_barplot(rmse_df, method_pal)
  pearson_plot <- plot_pearson_heatmap(pearson_df, digits_label)
  jsd_plot     <- plot_jsd_boxplot(jsd_long, method_pal)
  summary_plot <- plot_summary_heatmap(rmse_df, pearson_df, jsd_long)

  rmse_gt    <- make_gt_table(rmse_df, digits_table, "RMSE")
  pearson_gt <- make_gt_table(pearson_df, digits_table, "Pearson")
  jsd_gt     <- make_jsd_table(jsd_long, digits_table)

  # ===========================================================================
  # Save outputs
  # ===========================================================================

  plot_dir <- file.path(
    dirname(combined_excel_path),
    paste0(dataset_name, "_plots_", date_str)
  )

  ensure_dir(plot_dir)

  pp <- function(suffix) {
    file.path(plot_dir, paste0(dataset_name, suffix))
  }

  if (!is.null(rmse_plot)) {
    ggplot2::ggsave(
      pp("_RMSE_barplot.png"),
      rmse_plot,
      width = 12,
      height = 10,
      dpi = 300
    )
  }

  if (!is.null(pearson_plot)) {
    ggplot2::ggsave(
      pp("_Pearson_heatmap.png"),
      pearson_plot,
      width = 13,
      height = 10,
      dpi = 300
    )
  }

  if (!is.null(jsd_plot)) {
    ggplot2::ggsave(
      pp("_JSD_boxplot.png"),
      jsd_plot,
      width = 10,
      height = 6,
      dpi = 300
    )
  }

  if (!is.null(summary_plot)) {
    ggplot2::ggsave(
      pp("_Summary_heatmap.png"),
      summary_plot,
      width = 8,
      height = 6,
      dpi = 300
    )
  }

  if (!is.null(rmse_gt)) {
    gt::gtsave(rmse_gt, pp("_RMSE_table.png"))
  }

  if (!is.null(pearson_gt)) {
    gt::gtsave(pearson_gt, pp("_Pearson_table.png"))
  }

  if (!is.null(jsd_gt)) {
    gt::gtsave(jsd_gt, pp("_JSD_table.png"))
  }

  message("[INFO] Finished plots/tables for ", dataset_name)

  list(
    RMSE_barplot    = rmse_plot,
    Pearson_heatmap = pearson_plot,
    JSD_boxplot     = jsd_plot,
    Summary_heatmap = summary_plot,
    RMSE_table      = rmse_gt,
    Pearson_table   = pearson_gt,
    JSD_table       = jsd_gt,
    method_palette  = method_pal
  )
}


# =============================================================================
# Summary grid (combine_all_covid_results.R / combine_results_mismatch.R)
#
#   A | B : mean Pearson r and mean RMSE per method (bars, mean +/- SD across
#           runs; the per-run value is the mean across cell types returned by
#           quasar_prop_metrics as element "mean").
#   C     : one table, cell types x methods, split into a Pearson r and an RMSE
#           section; each cell mean +/- SD across runs.
#   D     : per-sample JSD table (mean, SD per method).
#   In every table row the best method is bold and the runner-up underlined.
#
# `tables` is a named list (one entry per method) with
#   $rmse, $pearson : runs x cell types matrices
#   $means          : data frame, one row per run, columns named like the
#                     quasar_prop_metrics elements (cell_type_rmse, ...)
#   $jsd            : data frame with a column `jsd` (one row per sample)
# =============================================================================

# "b cell" -> "B cell", "cd4 t cell" -> "CD4 T cell", "natural killer cell" kept.
pretty_celltype <- function(x) {
  upper_words <- c("b", "t", "nk", "nkt", "dc", "pdc", "mdc", "ilc", "mait", "hsc", "gdt")
  vapply(strsplit(tolower(trimws(gsub("[._]+", " ", x))), " +"), function(w) {
    w[w %in% upper_words] <- toupper(w[w %in% upper_words])
    w <- ifelse(grepl("^cd[0-9]+[a-z]*$", w), toupper(w), w)
    paste(w, collapse = " ")
  }, character(1))
}

plot_metrics_summary_grid <- function(tables, dataset_name, path_no_ext,
                                      digits = 3, base_size = 15) {
  tables <- Filter(Negate(is.null), tables)
  if (!length(tables)) return(NULL)

  methods <- .pretty_method(names(tables))
  names(tables) <- methods
  methods <- order_methods_common(methods)
  pal <- make_method_palette(methods)
  n_m <- length(methods)
  num <- paste0("%.", digits, "f")
  text_size <- base_size / 2.6            # ggplot size (mm) for table numbers
  text_pt <- text_size * ggplot2::.pt     # same in points

  sd_or_na <- function(x) {
    x <- x[is.finite(x)]
    if (length(x) < 2L) NA_real_ else stats::sd(x)
  }
  mean_or_na <- function(x) {
    x <- x[is.finite(x)]
    if (length(x)) mean(x) else NA_real_
  }

  # rank 1 = best, 2 = runner-up within each group; ties keep method order
  rank_in_group <- function(value, group, higher) {
    rank <- integer(length(value))
    for (g in unique(group)) {
      k <- which(group == g & is.finite(value))
      if (!length(k)) next
      ord <- k[order(if (higher) -value[k] else value[k])]
      rank[ord[1]] <- 1L
      if (length(ord) >= 2L) rank[ord[2]] <- 2L
    }
    rank
  }

  # Rendered width of labels in inches (sizes underlines to the text).
  text_width_in <- function(labels, fontsize, bold = FALSE) {
    grDevices::pdf(NULL)
    on.exit(grDevices::dev.off())
    vapply(labels, function(l) {
      g <- grid::textGrob(l, gp = grid::gpar(fontsize = fontsize, fontface = if (bold) 2 else 1))
      grid::convertWidth(grid::grobWidth(g), "inches", valueOnly = TRUE)
    }, numeric(1))
  }

  # Shared look of both tables: white, bold header, one rule below the header.
  table_theme <- ggplot2::theme_void(base_size = base_size) +
    ggplot2::theme(plot.margin = ggplot2::margin(6, 12, 6, 12))

  # --- data -------------------------------------------------------------------
  overall <- do.call(rbind, lapply(methods, function(m) {
    mm <- tables[[m]]$means
    data.frame(
      method = m,
      metric = c("pearson", "rmse"),
      mean = c(mean_or_na(mm$pearson_celltype_cor), mean_or_na(mm$cell_type_rmse)),
      sd   = c(sd_or_na(mm$pearson_celltype_cor), sd_or_na(mm$cell_type_rmse)),
      stringsAsFactors = FALSE
    )
  }))
  overall$method <- factor(overall$method, levels = methods)

  per_celltype <- function(key) {
    do.call(rbind, lapply(methods, function(m) {
      x <- as.matrix(tables[[m]][[key]])
      data.frame(
        method = m,
        celltype = pretty_celltype(colnames(x)),
        mean = apply(x, 2, mean_or_na),
        sd = apply(x, 2, sd_or_na),
        stringsAsFactors = FALSE
      )
    }))
  }

  jsd <- do.call(rbind, lapply(methods, function(m) {
    x <- tables[[m]]$jsd$jsd
    x <- x[is.finite(x)]
    if (!length(x)) return(NULL)
    data.frame(method = m, mean = mean(x), sd = sd_or_na(x), n = length(x),
               stringsAsFactors = FALSE)
  }))

  # --- figure size ---------------------------------------------------------------
  pearson_ct <- per_celltype("pearson")
  rmse_ct    <- per_celltype("rmse")
  celltypes  <- sort(unique(c(pearson_ct$celltype, rmse_ct$celltype)))
  n_ct <- length(celltypes)

  label_in <- max(text_width_in(celltypes, base_size + 3))
  col_in   <- 1.45                                    # one method column
  gap      <- 0.8                                     # space between sections (columns)
  width    <- max(18, (2 * n_m + gap) * col_in + label_in + 1.2)

  bar_h <- 5
  tab_h <- 0.78 * n_ct + 2.2
  jsd_h <- 0.46 * n_m + 1.1
  height <- bar_h + tab_h + jsd_h + 0.8

  # --- A | B: bars ------------------------------------------------------------------
  bar_panel <- function(metric, ylab) {
    d <- overall[overall$metric == metric & is.finite(overall$mean), ]
    if (!nrow(d)) return(patchwork::plot_spacer())
    spread <- ifelse(is.na(d$sd), 0, d$sd)
    top <- max(d$mean + spread, na.rm = TRUE)
    d$label <- ifelse(is.na(d$sd), sprintf(num, d$mean),
                      sprintf(paste0(num, "\n± ", num), d$mean, d$sd))
    ggplot2::ggplot(d, ggplot2::aes(x = method, y = mean, fill = method)) +
      ggplot2::geom_col(width = 0.72) +
      ggplot2::geom_errorbar(ggplot2::aes(ymin = pmax(mean - spread, 0), ymax = mean + spread),
                             width = 0.25, linewidth = 0.5, colour = "grey25") +
      ggplot2::geom_text(ggplot2::aes(y = mean + spread, label = label),
                         vjust = -0.3, size = base_size / 2.9, lineheight = 0.9,
                         colour = "grey10") +
      ggplot2::scale_fill_manual(values = pal, drop = FALSE, guide = "none") +
      ggplot2::scale_y_continuous(limits = c(0, top * 1.28),
                                  expand = ggplot2::expansion(mult = c(0, 0))) +
      ggplot2::labs(x = NULL, y = ylab) +
      ggplot2::theme_bw(base_size = base_size) +
      ggplot2::theme(
        panel.grid.minor = ggplot2::element_blank(),
        panel.grid.major.x = ggplot2::element_blank(),
        axis.text.x = ggplot2::element_text(angle = 40, hjust = 1, size = base_size + 2,
                                            colour = "black"),
        axis.text.y = ggplot2::element_text(size = base_size, colour = "black")
      )
  }

  # --- C: one table, Pearson r section | RMSE section ------------------------------
  celltype_table <- function() {
    x_p <- seq_len(n_m)
    x_r <- n_m + gap + seq_len(n_m)
    x_max <- max(x_r) + 0.5
    sep_x <- n_m + 0.5 + gap / 2

    cells <- rbind(
      transform(pearson_ct, section = "pearson", x = x_p[match(method, methods)],
                rank = rank_in_group(pearson_ct$mean, pearson_ct$celltype, higher = TRUE)),
      transform(rmse_ct, section = "rmse", x = x_r[match(method, methods)],
                rank = rank_in_group(rmse_ct$mean, rmse_ct$celltype, higher = FALSE))
    )
    cells$y <- n_ct + 1L - match(cells$celltype, celltypes)
    cells$face <- ifelse(cells$rank == 1L, "bold", "plain")
    cells$mean_label <- ifelse(is.finite(cells$mean), sprintf(num, cells$mean), "")
    cells$sd_label <- ifelse(is.finite(cells$sd), sprintf(paste0("± ", num), cells$sd), "")

    # underline width = rendered width of a number, converted to x units
    panel_in <- width - label_in - 0.9
    units_per_in <- (x_max - 0.5) / panel_in
    ul_half <- text_width_in(sprintf(num, 0.123), text_pt) * units_per_in / 2
    ul <- cells[cells$rank == 2L & nzchar(cells$mean_label), , drop = FALSE]

    head_y  <- n_ct + 0.95
    group_y <- n_ct + 1.95
    heads <- data.frame(x = c(x_p, x_r), label = sub(" ", "\n", rep(methods, 2)))
    groups <- data.frame(x = c(mean(x_p), mean(x_r)), label = c("Pearson r", "RMSE"),
                         x0 = c(min(x_p) - 0.4, min(x_r) - 0.4),
                         x1 = c(max(x_p) + 0.4, max(x_r) + 0.4))

    ggplot2::ggplot(cells) +
      ggplot2::geom_text(ggplot2::aes(x = x, y = y + 0.16, label = mean_label, fontface = face),
                         size = text_size, colour = "black") +
      ggplot2::geom_text(ggplot2::aes(x = x, y = y - 0.21, label = sd_label, fontface = face),
                         size = text_size * 0.8, colour = "grey30") +
      ggplot2::geom_segment(data = ul, ggplot2::aes(x = x - ul_half, xend = x + ul_half,
                                                    y = y - 0.02, yend = y - 0.02),
                            linewidth = 0.5, colour = "black") +
      ggplot2::geom_text(data = heads, ggplot2::aes(x = x, y = head_y, label = label),
                         size = text_size, fontface = "bold", lineheight = 0.9, colour = "black") +
      ggplot2::geom_text(data = groups, ggplot2::aes(x = x, y = group_y, label = label),
                         size = text_size * 1.1, fontface = "bold", colour = "black") +
      ggplot2::geom_segment(data = groups, ggplot2::aes(x = x0, xend = x1,
                                                        y = group_y - 0.35, yend = group_y - 0.35),
                            linewidth = 0.5, colour = "grey40") +
      ggplot2::geom_hline(yintercept = n_ct + 0.5, linewidth = 0.5, colour = "grey40") +
      ggplot2::geom_segment(x = sep_x, xend = sep_x, y = 0.5, yend = group_y + 0.3,
                            linewidth = 0.5, colour = "grey40") +
      ggplot2::scale_x_continuous(expand = c(0, 0)) +
      ggplot2::scale_y_continuous(breaks = rev(seq_len(n_ct)), labels = celltypes,
                                  expand = c(0, 0)) +
      ggplot2::coord_cartesian(xlim = c(0.5, x_max), ylim = c(0.45, n_ct + 2.4), clip = "off") +
      table_theme +
      ggplot2::theme(axis.text.y = ggplot2::element_text(size = base_size + 3, colour = "black",
                                                         hjust = 0, margin = ggplot2::margin(r = 10)))
  }

  # --- D: JSD table --------------------------------------------------------------------
  jsd_widths <- c(1, 1.3, 1)
  jsd_table <- function(d) {
    if (is.null(d) || !nrow(d)) return(patchwork::plot_spacer())
    d$method <- factor(d$method, levels = methods)
    d <- d[order(d$method), ]
    n <- nrow(d)
    d$y <- rev(seq_len(n))
    d$rank <- rank_in_group(d$mean, rep(1L, n), higher = FALSE)
    d$face <- ifelse(d$rank == 1L, "bold", "plain")
    x_mean <- 2.3
    x_sd <- 3.2
    cols <- data.frame(x = c(1, x_mean, x_sd), label = c("Method", "Mean JSD", "SD"),
                       hjust = c(0, 1, 1))
    long <- rbind(
      data.frame(x = 1,      y = d$y, label = as.character(d$method), hjust = 0, face = d$face),
      data.frame(x = x_mean, y = d$y, label = sprintf(num, d$mean), hjust = 1, face = d$face),
      data.frame(x = x_sd,   y = d$y, label = ifelse(is.na(d$sd), "", sprintf(num, d$sd)),
                 hjust = 1, face = d$face)
    )
    x_lim <- c(0.9, 3.3)
    panel_in <- width * jsd_widths[2] / sum(jsd_widths) - 0.4
    units_per_in <- diff(x_lim) / panel_in
    second <- d[d$rank == 2L, , drop = FALSE]
    ul <- if (nrow(second)) {
      lab <- long[long$y == second$y, ]
      w <- text_width_in(lab$label, fontsize = text_pt) * units_per_in
      data.frame(x = ifelse(lab$hjust == 0, lab$x, lab$x - w),
                 xend = ifelse(lab$hjust == 0, lab$x + w, lab$x),
                 y = second$y - 0.3)
    } else data.frame(x = numeric(), xend = numeric(), y = numeric())

    ggplot2::ggplot() +
      ggplot2::geom_text(data = long, ggplot2::aes(x = x, y = y, label = label,
                                                   hjust = hjust, fontface = face),
                         size = text_size, colour = "black") +
      ggplot2::geom_segment(data = ul, ggplot2::aes(x = x, xend = xend, y = y, yend = y),
                            linewidth = 0.5, colour = "black") +
      ggplot2::geom_text(data = cols, ggplot2::aes(x = x, y = n + 1, label = label, hjust = hjust),
                         size = text_size, fontface = "bold", colour = "black") +
      ggplot2::geom_hline(yintercept = n + 0.55, colour = "grey40", linewidth = 0.5) +
      ggplot2::coord_cartesian(xlim = x_lim, ylim = c(0.5, n + 1.5), expand = FALSE) +
      table_theme
  }

  # --- compose -----------------------------------------------------------------------
  grid_plot <- patchwork::wrap_plots(
    A = bar_panel("pearson", "Mean Pearson r"),
    B = bar_panel("rmse", "Mean RMSE"),
    C = patchwork::free(celltype_table()),   # its wide label column must not shift A
    D = patchwork::wrap_plots(patchwork::plot_spacer(), jsd_table(jsd), patchwork::plot_spacer(),
                              widths = jsd_widths),
    design = "AB\nCC\nDD", heights = c(bar_h, tab_h, jsd_h)
  ) +
    patchwork::plot_annotation(tag_levels = list(c("A", "B", "C", "D"))) &
    ggplot2::theme(plot.tag = ggplot2::element_text(face = "bold", size = base_size + 3))

  ggplot2::ggsave(paste0(path_no_ext, ".png"), grid_plot, width = width, height = height,
                  dpi = 300, limitsize = FALSE, bg = "white")
  ggplot2::ggsave(paste0(path_no_ext, ".pdf"), grid_plot, width = width, height = height,
                  limitsize = FALSE, bg = "white",
                  device = if (capabilities("cairo")) grDevices::cairo_pdf else grDevices::pdf)
  ggplot2::ggsave(paste0(path_no_ext, ".tiff"), grid_plot, width = width, height = height,
                  dpi = 300, compression = "lzw", limitsize = FALSE, bg = "white")
  message(sprintf("[INFO] Summary grid (%.0f x %.0f in): %s.{png,pdf,tiff}", width, height, path_no_ext))

  invisible(list(plot = grid_plot, overall = overall, jsd = jsd))
}
