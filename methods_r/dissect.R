rm(list = ls())

# ================================ #
# Setup                            #
# ================================ #

if (.Platform$OS.type == "unix") {
  os_prefix <- "/home/ag_bioinf/"
} else {
  os_prefix <- "G:/tiergenomik/AG_bioinf/"
}

library(SingleCellExperiment)
library(Seurat)
library(Matrix)
library(data.table)

# Source QUASAR / Scaden functions
quasar_dir <- paste0(os_prefix, "research/Ruff_Sergej/13_QUASAR/analysis/code/quasar/quasar_workflow/R")
quasar_files <- list.files(quasar_dir, pattern = "\\.[Rr]$", full.names = TRUE)
invisible(lapply(quasar_files, source))

# ================================ #
# Helper functions                 #
# ================================ #

ensure_dir <- function(path) {
  if (!dir.exists(path)) {
    dir.create(path, recursive = TRUE)
    message("Folder created: ", path)
  }
}

format_german_date <- function(x = Sys.Date()) {
  d <- as.POSIXlt(x)
  months_de <- c("Jan", "Feb", "Mär", "Apr", "Mai", "Jun",
                 "Jul", "Aug", "Sep", "Okt", "Nov", "Dez")
  paste0(sprintf("%02d", d$mday), months_de[d$mon + 1], d$year + 1900)
}

sort_bulk_files_numeric <- function(files) {
  if (length(files) == 0) return(files)

  nums <- suppressWarnings(as.numeric(gsub("\\D", "", basename(files))))
  ord <- order(is.na(nums), nums, basename(files))
  files[ord]
}




extract_bulk_expression <- function(bulk_obj, bulk_slot = "bulk_expression_profiles") {
  if (is.list(bulk_obj)) {
    if (!bulk_slot %in% names(bulk_obj)) {
      stop(
        "Bulk object does not contain slot '", bulk_slot, "'. Available names: ",
        paste(names(bulk_obj), collapse = ", ")
      )
    }
    bulk_mat <- bulk_obj[[bulk_slot]]
  } else {
    bulk_mat <- bulk_obj
  }

  bulk_mat <- as.matrix(bulk_mat)
  storage.mode(bulk_mat) <- "numeric"
  bulk_mat
}
# ================================ #
# DISSECT batch runner             #
# regenerate PB + retrain each time#
# ================================ #

run_dissect_bulk_cpm <- function(single_cell_path,
                                  bulk_dir,
                                  output_dir,
                                  celltype_column,
                                  base_name        = "bulk_result",
                                  cells_per_sample = 500,    # was `n` in Scaden
                                  seed             = 1,
                                  bulk_slot        = "bulk_expression_profiles",
                                  save_simulated_pb = FALSE,
                                  n_steps          = 5000,
                                  device           = "auto",
                                  ...) {

  ensure_dir(output_dir)

  log_file  <- file.path(output_dir, "pseudobulk_results_log.txt")
  log_lines <- character()

  message("[INFO] Loading single-cell reference: ", single_cell_path)
  sc_d <- readRDS(single_cell_path)

  bulk_files <- list.files(bulk_dir, pattern = "\\.rds$", full.names = TRUE)
  bulk_files <- sort_bulk_files_numeric(bulk_files)

  if (length(bulk_files) == 0) {
    stop("No .rds files found in bulk_dir: ", bulk_dir)
  }

  message("[INFO] Found ", length(bulk_files), " bulk files")

  for (i in seq_along(bulk_files)) {

    bulk_file <- bulk_files[i]
    message("\n[INFO] Processing file ", i, "/", length(bulk_files),
            ": ", basename(bulk_file))

    # -------------------------------- #
    # Read bulk (genes x samples)      #
    # -------------------------------- #
    bulk_obj <- readRDS(bulk_file)
    bulk_mat <- extract_bulk_expression(bulk_obj, bulk_slot = bulk_slot)
    # bulk_mat stays as genes x samples — dissect_process expects this format

    # -------------------------------- #
    # Simulate DISSECT pseudobulks     #
    # -------------------------------- #
    file_seed <- seed + i - 1L
    set.seed(file_seed)

    message("[INFO] Simulating DISSECT training pseudobulks")
    sim_data <- dissect_simulate(
      sc_data          = sc_d,
      celltype_col     = celltype_column,
      cells_per_sample = cells_per_sample,
      save_expr        = FALSE,   # expression estimation not needed
      seed             = file_seed,
      ...
    )

    if (save_simulated_pb) {
      sim_file <- file.path(output_dir,
                            paste0(base_name, "_", i, "_dissect_sim_pb.rds"))
      saveRDS(sim_data, sim_file)
    }

    # -------------------------------- #
    # Process: CPM + gene intersection #
    # -------------------------------- #
    message("[INFO] Running dissect_process")
    processed <- dissect_process(
      bulk                 = bulk_mat,
      sim_data             = sim_data,
      normalize_simulated  = "cpm",   # CPM-normalise pseudobulks
      normalize_test       = "cpm"    # CPM-normalise real bulk
    )

    # -------------------------------- #
    # Estimate proportions             #
    # -------------------------------- #
    message("[INFO] Estimating proportions with DISSECT")
    prop_result <- dissect_prop(
      processed = processed,
      n_steps   = n_steps,
      device    = device
    )

    # -------------------------------- #
    # Save prediction (fractions only) #
    # -------------------------------- #
    pred_file <- file.path(output_dir,
                           paste0(base_name, "_", i, "_dissect_prediction.rds"))
    saveRDS(prop_result$fractions, pred_file)

    log_msg <- paste0("Processed ", basename(bulk_file),
                      " ----> ", basename(pred_file))
    message(log_msg)
    log_lines <- c(log_lines, log_msg)
  }

  writeLines(log_lines, log_file)

  message("\n[INFO] Finished all bulks")
  message("[INFO] Results saved to: ", output_dir)
  message("[INFO] Log written to:   ", log_file)

  invisible(list(
    output_dir = output_dir,
    log_file   = log_file,
    bulk_files = bulk_files
  ))
}


# ================================ #
# Paths + runs                     #
# ================================ #

date <- format_german_date(Sys.Date())

output_dir_base <- paste0(
  os_prefix,
  "research/Ruff_Sergej/10_compare_deconvolution_methods/analysis/data_derived"
)

# ------------------------------ #
# Dengue                         #
# ------------------------------ #
dengue_bulk_path <- file.path(output_dir_base, "dengue/pseudo_bulk_all")
dengue_train     <- file.path(output_dir_base, "dengue/split/train_dengue.RDS")

output_dissect_dengue <- paste0(
  os_prefix,
  "research/Ruff_Sergej/10_compare_deconvolution_methods/analysis/output_results_exports/dengue/dissect_output_",
  date
)

# run_dissect_bulk_cpm(
#   single_cell_path = dengue_train,
#   bulk_dir         = dengue_bulk_path,
#   output_dir       = output_dissect_dengue,
#   celltype_column  = "cell_type",
#   base_name        = "dengue",
#   cells_per_sample = 500,
#   seed             = 1,
#   bulk_slot        = "bulk_expression_profiles"
# )

# ------------------------------ #
# COVID                          #
# ------------------------------ #
cov_bulk_path <- file.path(output_dir_base, "covid_immune_atlas/pseudo_bulk_all")
cov_train     <- file.path(output_dir_base, "covid_immune_atlas/split/train_cov_imm.RDS")

output_dissect_cov <- paste0(
  os_prefix,
  "research/Ruff_Sergej/10_compare_deconvolution_methods/analysis/output_results_exports/covid/dissect_output_",
  date
)

run_dissect_bulk_cpm(
  single_cell_path = cov_train,
  bulk_dir         = cov_bulk_path,
  output_dir       = output_dissect_cov,
  celltype_column  = "cell_type",
  base_name        = "covid",
  cells_per_sample = 500,
  seed             = 1,
  bulk_slot        = "bulk_expression_profiles"
)

# ------------------------------ #
# COVID high_grad_ct             #
# ------------------------------ #
cov_hg_bulk_path <- file.path(output_dir_base, "covid_immune_atlas/high_grad_ct/pseudo_bulk_all")
cov_hg_train     <- file.path(output_dir_base, "covid_immune_atlas/high_grad_ct/split/train_cov_imm.RDS")

output_dissect_cov_hg <- paste0(
  os_prefix,
  "research/Ruff_Sergej/10_compare_deconvolution_methods/analysis/output_results_exports/covid/high_grad_ct/dissect_output_",
  date
)

# run_dissect_bulk_cpm(
#   single_cell_path = cov_hg_train,
#   bulk_dir         = cov_hg_bulk_path,
#   output_dir       = output_dissect_cov_hg,
#   celltype_column  = "cell_type",
#   base_name        = "covid_high_grad_ct",
#   cells_per_sample = 500,
#   seed             = 1,
#   bulk_slot        = "bulk_expression_profiles"
# )