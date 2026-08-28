#!/usr/bin/env Rscript
# =============================================================================
# QUASAR hyperparameter search - dengue pseudobulk (train = source, test = target)
#
#   commands:  pipeline | prepare | stage <n> | select <n> | analyze
#              status | configs | reset-locks
#
# Source domain : train_pseudobulk_dengue.RDS  (500 cells/bulk, labelled)
# Target domain : test_pseudobulk_dengue.RDS   (100 cells/bulk, labels used
#                                               ONLY for evaluation)
# No simulation happens here - both inputs are already pseudobulk.
# =============================================================================

rm(list = ls())
options(warn = 1, stringsAsFactors = FALSE)

# ------------------------------------------------------------------ helpers --
hpo_chr <- function(name, default) {
  value <- Sys.getenv(name, unset = "")
  if (nzchar(value)) value else default
}
hpo_int <- function(name, default) as.integer(hpo_chr(name, as.character(default)))
hpo_num <- function(name, default) as.numeric(hpo_chr(name, as.character(default)))
hpo_parts <- function(name) {
  value <- Sys.getenv(name, unset = "")
  if (!nzchar(value)) return(NULL)
  trimws(strsplit(value, ",", fixed = TRUE)[[1]])
}
hpo_int_vec <- function(name, default) {
  parts <- hpo_parts(name)
  if (is.null(parts)) as.integer(default) else as.integer(parts)
}
hpo_chr_vec <- function(name, default = character()) {
  parts <- hpo_parts(name)
  if (is.null(parts)) default else parts
}

HPO <- new.env(parent = emptyenv())

# ------------------------------------------------------------------- paths ---
HPO$project_dir  <- hpo_chr("QUASAR_PROJECT_DIR",
                            "/mnt/ceph-hdd/cold/nhr_ni_starter_26854/bulk_deconvolution")
HPO$workflow_dir <- hpo_chr("QUASAR_WORKFLOW_R",
                            file.path(HPO$project_dir, "code/quasar_method/quasar_workflow/R"))
HPO$method_file  <- hpo_chr("QUASAR_METHOD_FILE", "")

HPO$data_dir <- hpo_chr("QUASAR_DATA_DIR",
                        file.path(HPO$project_dir,
                                  "data/data_derived/dengue/hyperparameter_search_data"))
HPO$train_bulk_file <- hpo_chr("QUASAR_TRAIN_BULK",
                               file.path(HPO$data_dir, "train_pseudobulk_dengue.RDS"))
HPO$test_bulk_file  <- hpo_chr("QUASAR_TEST_BULK",
                               file.path(HPO$data_dir, "test_pseudobulk_dengue.RDS"))

HPO$output_dir <- hpo_chr("QUASAR_SEARCH_OUTPUT",
                          file.path(HPO$project_dir,
                                    "proportion_decon_benchmark/hyperparameter_search/output"))
HPO$run_version <- hpo_chr("QUASAR_RUN_VERSION", "dengue_grid_v1")

HPO$cache_dir  <- file.path(HPO$output_dir, "cache")
HPO$run_dir    <- file.path(HPO$output_dir, "runs",   HPO$run_version)
HPO$state_dir  <- file.path(HPO$output_dir, "state",  HPO$run_version)
HPO$lock_dir   <- file.path(HPO$output_dir, "locks",  HPO$run_version)
HPO$table_dir  <- file.path(HPO$output_dir, "tables", HPO$run_version)
HPO$plot_dir   <- file.path(HPO$output_dir, "plots",  HPO$run_version)

HPO$setup_file  <- file.path(HPO$cache_dir, paste0("setup_", HPO$run_version, ".rds"))
HPO$result_file <- file.path(HPO$output_dir,
                             paste0("quasar_hpo_results_", HPO$run_version, ".rds"))

# --------------------------------------------------------------- data prep ---
HPO$top_perc            <- hpo_num("QUASAR_TOP_PERC", 0.9)
HPO$top_n               <- hpo_int("QUASAR_TOP_N", 0L)
HPO$var_cutoff          <- if (nzchar(Sys.getenv("QUASAR_VAR_CUTOFF")))
                             hpo_num("QUASAR_VAR_CUTOFF", 0) else NULL
HPO$max_source_samples  <- hpo_int("QUASAR_MAX_SOURCE_SAMPLES", 0L)   # 0 = keep all
HPO$max_target_samples  <- hpo_int("QUASAR_MAX_TARGET_SAMPLES", 0L)   # 0 = keep all
HPO$validation_frac     <- hpo_num("QUASAR_VALIDATION_FRACTION", 0.5)
HPO$excluded_celltypes  <- hpo_chr_vec("QUASAR_EXCLUDED_CELLTYPES", character())
HPO$selection_celltypes_override <- hpo_chr_vec("QUASAR_SELECTION_CELLTYPES")

# The two preprocessing pipelines that are being compared head to head.
#   cpm_minmax : counts -> CPM (matrix level) -> log1p + min-max (per batch)
#   raw_zscore : raw counts (no matrix level scaling) -> log1p + z-score (per batch)
HPO$preprocessing <- list(
  cpm_minmax = list(matrix_normalization = "cpm",
                    normalization_per_batch = "log1p-minmax",
                    label = "CPM + log1p/min-max"),
  raw_zscore = list(matrix_normalization = "none",
                    normalization_per_batch = "log1p-zscore",
                    label = "raw counts + log1p/z-score")
)

HPO$architectures <- list(
  a512  = list(c(512L, 256L, 128L, 64L),   c(0, 0, 0, 0)),
  a1024 = list(c(1024L, 512L, 256L, 128L), c(0, 0, 0, 0))
)
HPO$architecture_labels <- c(a512  = "512-256-128-64",
                             a1024 = "1024-512-256-128")

# ------------------------------------------------------------ search space ---
HPO$search_space <- list(
  batch_size    = c(32L, 64L, 128L, 256L),
  learning_rate = c(1e-2, 5e-3, 1e-3, 5e-4, 1e-4, 5e-5, 1e-5),
  preprocessing = names(HPO$preprocessing),
  architecture  = names(HPO$architectures),
  lambda_basis  = c(0, 0.00025, 0.0005, 0.001, 0.0015, 0.0025, 0.00375,
                    0.005, 0.00625, 0.0075, 0.01, 0.015, 0.025, 0.05),
  lambda_rank   = c(0, 0.0001, 0.00025, 0.0005, 0.00075, 0.001, 0.0015,
                    0.0025, 0.0035, 0.005, 0.0075, 0.01, 0.015, 0.025),
  warmup_steps  = c(1000L, 1500L, 2000L, 2500L, 3000L, 3500L, 4000L, 4500L),
  lambda_rec    = c(0, 0.0005, 0.001, 0.0015, 0.0025, 0.00375, 0.005,
                    0.0075, 0.01, 0.015, 0.025, 0.05, 0.075, 0.1)
)

HPO$parameter_names <- names(HPO$search_space)
HPO$numeric_parameters <- c("batch_size", "learning_rate", "warmup_steps",
                            "lambda_rec", "lambda_basis", "lambda_rank")
HPO$categorical_parameters <- c("preprocessing", "architecture")

HPO$parameter_labels <- c(
  batch_size    = "Batch size",
  learning_rate = "Learning rate",
  preprocessing = "Preprocessing",
  architecture  = "Architecture",
  lambda_basis  = expression(lambda[basis]),
  lambda_rank   = expression(lambda[rank]),
  warmup_steps  = "Warm-up steps",
  lambda_rec    = expression(lambda[rec])
)
HPO$parameter_plain <- c(
  batch_size = "Batch size", learning_rate = "Learning rate",
  preprocessing = "Preprocessing", architecture = "Architecture",
  lambda_basis = "lambda_basis", lambda_rank = "lambda_rank",
  warmup_steps = "Warm-up steps", lambda_rec = "lambda_rec"
)

# --------------------------------------------------------- fixed settings ---
HPO$n_steps          <- hpo_int("QUASAR_N_STEPS", 5000L)
HPO$shuffle_buffer   <- hpo_int("QUASAR_SHUFFLE_BUFFER", 1000L)
HPO$reg_lambda       <- hpo_num("QUASAR_REG_LAMBDA", 1.5)
HPO$reg_anneal_frac  <- hpo_num("QUASAR_REG_ANNEAL_FRACTION", 0.125)
HPO$nll_weight       <- hpo_num("QUASAR_NLL_WEIGHT", 1.0)
HPO$evidence_shift   <- hpo_num("QUASAR_EVIDENCE_SHIFT", 1.0)
HPO$predictor_hidden <- hpo_int("QUASAR_PREDICTOR_HIDDEN_DIM", 64L)
HPO$basis_dim        <- hpo_int("QUASAR_BASIS_DIM", 30L)
HPO$basis_hidden_dim <- hpo_int("QUASAR_BASIS_HIDDEN_DIM", 64L)
HPO$basis_ridge      <- hpo_num("QUASAR_BASIS_RIDGE", 1.0)
HPO$tau_basis        <- hpo_num("QUASAR_TAU_BASIS", 1.0)
HPO$tau_rank         <- hpo_num("QUASAR_TAU_RANK", 1.0)
HPO$norm_log_base    <- hpo_chr("QUASAR_NORM_LOG_BASE", "e")
HPO$torch_threads    <- max(1L, hpo_int("QUASAR_TORCH_THREADS", 4L))
HPO$train_verbose    <- hpo_chr("QUASAR_TRAIN_VERBOSE", "1") != "0"
HPO$log_every        <- max(1L, hpo_int("QUASAR_LOG_EVERY", 250L))
HPO$history_thin     <- max(1L, hpo_int("QUASAR_HISTORY_THIN", 10L))

# --------------------------------------------------------- search control ---
HPO$seed        <- hpo_int("QUASAR_SEARCH_SEED", 123L)
HPO$n_configs   <- max(8L, hpo_int("QUASAR_SEARCH_CONFIGS", 96L))
HPO$stage_steps <- hpo_int_vec("QUASAR_STAGE_STEPS", c(HPO$n_steps, HPO$n_steps))
HPO$stage_keep  <- hpo_int_vec("QUASAR_STAGE_KEEP", c(8L, 1L))
HPO$final_seeds <- unique(hpo_int_vec("QUASAR_FINAL_SEEDS",
                                     c(HPO$seed, HPO$seed + 1000L, HPO$seed + 2000L)))
HPO$n_stages    <- length(HPO$stage_steps)
if (length(HPO$stage_keep) != HPO$n_stages)
  HPO$stage_keep <- rep_len(HPO$stage_keep, HPO$n_stages)

# ------------------------------------------------------ cluster / plumbing ---
HPO$worker_id  <- hpo_int("SLURM_ARRAY_TASK_ID", 1L)
HPO$job_id     <- hpo_chr("SLURM_ARRAY_JOB_ID", hpo_chr("SLURM_JOB_ID", "local"))
HPO$barrier_minutes  <- hpo_num("QUASAR_BARRIER_MINUTES", 720)
HPO$stale_minutes    <- hpo_num("QUASAR_STALE_MINUTES", 240)
HPO$coordinator_stale_minutes <- hpo_num("QUASAR_COORDINATOR_STALE_MINUTES", 15)
HPO$poll_seconds     <- hpo_num("QUASAR_POLL_SECONDS", 20)
HPO$force            <- hpo_chr("QUASAR_FORCE", "0") != "0"

HPO$metric_names <- c("rmse_celltype", "pearson_celltype", "spearman_celltype",
                      "ccc_celltype", "rmse_sample", "rmse_overall",
                      "mae_overall", "r2_overall")
HPO$primary_rmse    <- "rmse_celltype"
HPO$primary_pearson <- "pearson_celltype"

# --------------------------------------------------------- figure defaults ---
HPO$fig_dpi        <- hpo_int("QUASAR_FIG_DPI", 300L)
HPO$fig_formats    <- hpo_chr_vec("QUASAR_FIG_FORMATS", c("png", "tiff", "pdf"))
HPO$col_source     <- "#8C8C8C"   # baseline / source-only
HPO$col_primary    <- "#2E6F9E"   # domain adapted
HPO$col_accent     <- "#D1495B"   # trend / highlight
HPO$col_gold       <- "#E9B44C"   # selected configuration
HPO$col_second     <- "#5B8C5A"

hpo_log <- function(fmt, ...) {
  cat(sprintf("[%s w%02d] %s\n", format(Sys.time(), "%H:%M:%S"),
              HPO$worker_id, sprintf(fmt, ...)))
  flush(stdout())
}

hpo_make_dirs <- function() {
  for (d in c(HPO$output_dir, HPO$cache_dir, HPO$run_dir, HPO$state_dir,
              HPO$lock_dir, HPO$table_dir, HPO$plot_dir,
              file.path(HPO$table_dir, "figure_data"))) {
    dir.create(d, recursive = TRUE, showWarnings = FALSE)
  }
  invisible(TRUE)
}

hpo_load_workflow <- function() {
  if (isTRUE(HPO$.workflow_loaded)) return(invisible(TRUE))
  suppressPackageStartupMessages({
    library(torch); library(Matrix); library(matrixStats)
  })
  files <- list.files(HPO$workflow_dir, pattern = "[.]R$", full.names = TRUE)
  if (!length(files)) stop("No QUASAR workflow R files found in ", HPO$workflow_dir)
  invisible(lapply(files, function(f) sys.source(f, envir = globalenv())))
  if (nzchar(HPO$method_file)) {
    if (!file.exists(HPO$method_file)) stop("Method file not found: ", HPO$method_file)
    sys.source(HPO$method_file, envir = globalenv())
  }
  required <- c("quasar_perform_deconv", "quasar_build_pb", "normalize_bulks", "dtd_run")
  missing <- required[!vapply(required, exists, logical(1), mode = "function")]
  if (length(missing)) stop("Missing required functions: ", paste(missing, collapse = ", "))
  HPO$.workflow_loaded <- TRUE
  invisible(TRUE)
}

hpo_save <- function(object, path) {
  tmp <- sprintf("%s.tmp%d", path, Sys.getpid())
  saveRDS(object, tmp, compress = FALSE)
  if (!file.rename(tmp, path)) { unlink(tmp); stop("Could not move ", tmp, " into place") }
  invisible(path)
}

hpo_write_csv <- function(x, name, subdir = NULL) {
  dir <- if (is.null(subdir)) HPO$table_dir else file.path(HPO$table_dir, subdir)
  dir.create(dir, recursive = TRUE, showWarnings = FALSE)
  path <- file.path(dir, name)
  write.csv(x, path, row.names = FALSE)
  invisible(path)
}

# ============================================================================ #
#  Locking / coordination                                                      #
# ============================================================================ #
hpo_lock_path <- function(name) file.path(HPO$lock_dir, name)

hpo_try_lock <- function(name) {
  path <- hpo_lock_path(name)
  created <- suppressWarnings(dir.create(path, recursive = TRUE))
  if (created) {
    writeLines(c(sprintf("worker=%d", HPO$worker_id),
                 sprintf("job=%s", HPO$job_id),
                 sprintf("host=%s", Sys.info()[["nodename"]]),
                 sprintf("pid=%d", Sys.getpid()),
                 format(Sys.time())), file.path(path, "owner"))
  }
  created
}
hpo_unlock <- function(name) unlink(hpo_lock_path(name), recursive = TRUE, force = TRUE)

hpo_lock_age_minutes <- function(name) {
  info <- file.info(hpo_lock_path(name))
  if (is.na(info$mtime[1])) return(NA_real_)
  as.numeric(difftime(Sys.time(), info$mtime[1], units = "mins"))
}
hpo_reclaim_if_stale <- function(name, stale_minutes = HPO$stale_minutes) {
  age <- hpo_lock_age_minutes(name)
  if (!is.na(age) && age > stale_minutes) {
    hpo_log("reclaiming stale lock %s (%.0f min old)", name, age)
    hpo_unlock(name); return(TRUE)
  }
  FALSE
}
hpo_wait_until <- function(condition, what, timeout_minutes = HPO$barrier_minutes) {
  if (isTRUE(condition())) return(TRUE)
  hpo_log("waiting for %s", what)
  deadline <- Sys.time() + timeout_minutes * 60
  repeat {
    Sys.sleep(HPO$poll_seconds)
    if (isTRUE(condition())) { hpo_log("done waiting for %s", what); return(TRUE) }
    if (Sys.time() > deadline) {
      hpo_log("TIMEOUT after %.0f min waiting for %s", timeout_minutes, what); return(FALSE)
    }
  }
}

# ============================================================================ #
#  Configuration grid                                                          #
# ============================================================================ #
# Balanced randomised grid: every level of every factor appears (almost) the
# same number of times across the screening configurations, so the marginal
# effect plots are not confounded by unequal level counts.
hpo_balanced_draw <- function(levels, n) {
  pool <- rep(levels, ceiling(n / length(levels)))
  sample(pool, n, replace = FALSE)
}

hpo_configurations <- function() {
  if (!is.null(HPO$.configurations)) return(HPO$.configurations)
  set.seed(HPO$seed + 1L)

  n <- HPO$n_configs
  candidates <- data.frame(
    batch_size    = hpo_balanced_draw(HPO$search_space$batch_size, n),
    learning_rate = hpo_balanced_draw(HPO$search_space$learning_rate, n),
    preprocessing = hpo_balanced_draw(HPO$search_space$preprocessing, n),
    architecture  = hpo_balanced_draw(HPO$search_space$architecture, n),
    lambda_basis  = hpo_balanced_draw(HPO$search_space$lambda_basis, n),
    lambda_rank   = hpo_balanced_draw(HPO$search_space$lambda_rank, n),
    warmup_steps  = hpo_balanced_draw(HPO$search_space$warmup_steps, n),
    lambda_rec    = hpo_balanced_draw(HPO$search_space$lambda_rec, n),
    stringsAsFactors = FALSE
  )
  # A configuration with all three weights at zero is a baseline, not a
  # domain-adaptation candidate; nudge the smallest one to its next level.
  all_zero <- with(candidates, lambda_basis == 0 & lambda_rank == 0 & lambda_rec == 0)
  if (any(all_zero)) {
    candidates$lambda_rec[all_zero] <- HPO$search_space$lambda_rec[2]
  }
  candidates$config_id   <- sprintf("c%03d", seq_len(n))
  candidates$is_baseline <- FALSE

  # Source-only baselines: one per preprocessing x architecture cell, so that
  # "does domain adaptation help" can be answered within every combination.
  baseline_grid <- expand.grid(preprocessing = HPO$search_space$preprocessing,
                               architecture  = HPO$search_space$architecture,
                               stringsAsFactors = FALSE)
  baselines <- data.frame(
    batch_size    = hpo_int("QUASAR_BASELINE_BATCH", 64L),
    learning_rate = hpo_num("QUASAR_BASELINE_LR", 1e-4),
    preprocessing = baseline_grid$preprocessing,
    architecture  = baseline_grid$architecture,
    lambda_basis  = 0, lambda_rank = 0,
    warmup_steps  = HPO$n_steps - 1L,   # unused when every weight is zero
    lambda_rec    = 0,
    stringsAsFactors = FALSE
  )
  baselines$config_id   <- sprintf("base_%s_%s", baselines$preprocessing,
                                   baselines$architecture)
  baselines$is_baseline <- TRUE

  configurations <- rbind(baselines, candidates)
  configurations <- configurations[, c("config_id", "is_baseline", HPO$parameter_names)]
  rownames(configurations) <- NULL
  HPO$.configurations <- configurations
  configurations
}

hpo_baseline_ids <- function() {
  cfg <- hpo_configurations(); cfg$config_id[cfg$is_baseline]
}

hpo_config <- function(config_id) {
  cfg <- hpo_configurations()
  row <- cfg[cfg$config_id == config_id, , drop = FALSE]
  if (!nrow(row)) stop("Unknown configuration id: ", config_id)
  row
}

hpo_train_args <- function(config) {
  prep <- HPO$preprocessing[[config$preprocessing]]
  list(
    batch_size              = as.integer(config$batch_size),
    lr                      = as.numeric(config$learning_rate),
    warmup_steps            = as.integer(config$warmup_steps),
    shuffle_buffer          = HPO$shuffle_buffer,
    predictor_hidden_dim    = HPO$predictor_hidden,
    basis_dim               = HPO$basis_dim,
    basis_hidden_dim        = HPO$basis_hidden_dim,
    basis_ridge             = HPO$basis_ridge,
    tau_basis               = HPO$tau_basis,
    tau_rank                = HPO$tau_rank,
    lambda_rec              = as.numeric(config$lambda_rec),
    lambda_basis            = as.numeric(config$lambda_basis),
    lambda_rank             = as.numeric(config$lambda_rank),
    reg_anneal_fraction     = HPO$reg_anneal_frac,
    nll_weight              = HPO$nll_weight,
    evidence_shift          = HPO$evidence_shift,
    normalization_per_batch = prep$normalization_per_batch,
    norm_log_base           = HPO$norm_log_base,
    log_every               = min(HPO$n_steps, HPO$log_every)
  )
}

# ============================================================================ #
#  Metrics                                                                     #
# ============================================================================ #
hpo_safe_cor <- function(x, y, method) {
  if (length(x) < 3L) return(NA_real_)
  if (!any(is.finite(x)) || !any(is.finite(y))) return(NA_real_)
  if (stats::sd(x) == 0 || stats::sd(y) == 0) return(NA_real_)
  suppressWarnings(stats::cor(x, y, method = method, use = "complete.obs"))
}

hpo_ccc <- function(x, y) {
  if (length(x) < 3L) return(NA_real_)
  vx <- var(x); vy <- var(y)
  if (!is.finite(vx) || !is.finite(vy)) return(NA_real_)
  2 * cov(x, y) / (vx + vy + (mean(x) - mean(y))^2)
}

hpo_finite_mean <- function(x) if (any(is.finite(x))) mean(x[is.finite(x)]) else NA_real_

#' prediction / truth: samples x celltypes matrices with dimnames
hpo_metrics <- function(prediction, truth, samples = NULL, selection = NULL) {
  prediction <- as.matrix(prediction)
  truth      <- as.matrix(truth)
  common <- intersect(colnames(prediction), colnames(truth))
  if (length(common) < 2L) stop("Fewer than two shared cell types")
  rows <- intersect(rownames(prediction), rownames(truth))
  if (!is.null(samples)) rows <- intersect(rows, samples)
  if (!length(rows)) stop("No shared samples between prediction and ground truth")

  P <- prediction[rows, common, drop = FALSE]
  Y <- truth[rows, common, drop = FALSE]
  D <- P - Y

  rmse_ct  <- sqrt(colMeans(D^2))
  mae_ct   <- colMeans(abs(D))
  bias_ct  <- colMeans(D)
  pear_ct  <- vapply(common, function(ct) hpo_safe_cor(P[, ct], Y[, ct], "pearson"),  numeric(1))
  spear_ct <- vapply(common, function(ct) hpo_safe_cor(P[, ct], Y[, ct], "spearman"), numeric(1))
  ccc_ct   <- vapply(common, function(ct) hpo_ccc(P[, ct], Y[, ct]),                  numeric(1))
  mean_true <- colMeans(Y)

  rmse_sample <- sqrt(rowMeans(D^2))
  ss_res <- sum(D^2); ss_tot <- sum((Y - mean(Y))^2)

  selected <- if (is.null(selection)) common else intersect(selection, common)
  if (!length(selected)) selected <- common

  summary <- c(
    rmse_celltype     = hpo_finite_mean(rmse_ct[selected]),
    pearson_celltype  = hpo_finite_mean(pear_ct[selected]),
    spearman_celltype = hpo_finite_mean(spear_ct[selected]),
    ccc_celltype      = hpo_finite_mean(ccc_ct[selected]),
    rmse_sample       = hpo_finite_mean(rmse_sample),
    rmse_overall      = sqrt(mean(D^2)),
    mae_overall       = mean(abs(D)),
    r2_overall        = if (ss_tot > 0) 1 - ss_res / ss_tot else NA_real_
  )

  per_celltype <- data.frame(
    cell_type      = common,
    mean_true      = as.numeric(mean_true),
    mean_predicted = as.numeric(colMeans(P)),
    rmse           = as.numeric(rmse_ct),
    mae            = as.numeric(mae_ct),
    bias           = as.numeric(bias_ct),
    pearson        = as.numeric(pear_ct),
    spearman       = as.numeric(spear_ct),
    ccc            = as.numeric(ccc_ct),
    in_selection   = common %in% selected,
    stringsAsFactors = FALSE
  )

  list(summary = summary, per_celltype = per_celltype,
       per_sample_rmse = rmse_sample, samples = rows,
       celltypes = common, selection_celltypes = selected)
}

# ============================================================================ #
#  Data preparation                                                            #
# ============================================================================ #
hpo_prepared_file <- function(preprocessing) {
  file.path(HPO$cache_dir,
            sprintf("prepared_%s_%s.rds", HPO$run_version, preprocessing))
}
hpo_prepare_done <- function() {
  file.exists(HPO$setup_file) &&
    all(vapply(names(HPO$preprocessing),
               function(p) file.exists(hpo_prepared_file(p)), logical(1)))
}

hpo_read_pseudobulk <- function(path, prefix) {
  if (!file.exists(path)) stop("Pseudobulk file not found: ", path)
  obj <- readRDS(path)
  if (!is.list(obj) || !all(c("bulk_expression_profiles", "ground_truth_proportions") %in% names(obj)))
    stop(basename(path), " is not a pseudobulk list")
  expression <- as.matrix(obj$bulk_expression_profiles)
  truth      <- as.matrix(obj$ground_truth_proportions)
  if (nrow(truth) != ncol(expression) && ncol(truth) == ncol(expression)) truth <- t(truth)
  if (nrow(truth) != ncol(expression)) stop(basename(path), ": sample counts differ")
  if (is.null(colnames(expression)))
    colnames(expression) <- paste0("sample_", seq_len(ncol(expression)))
  if (!is.null(rownames(truth)) && setequal(rownames(truth), colnames(expression)))
    truth <- truth[colnames(expression), , drop = FALSE]
  if (is.null(colnames(truth))) colnames(truth) <- paste0("celltype_", seq_len(ncol(truth)))
  ids <- paste0(prefix, seq_len(ncol(expression)))
  colnames(expression) <- ids
  rownames(truth) <- ids
  mass <- rowSums(truth); mass[mass == 0] <- 1
  truth <- truth / mass
  list(bulk_expression_profiles = expression,
       ground_truth_proportions = truth,
       global_signature_matrix  = obj$global_signature_matrix)
}

hpo_subsample <- function(pb, n_max, seed) {
  if (n_max < 1L || n_max >= ncol(pb$bulk_expression_profiles)) return(pb)
  set.seed(seed)
  keep <- sort(sample.int(ncol(pb$bulk_expression_profiles), n_max))
  pb$bulk_expression_profiles <- pb$bulk_expression_profiles[, keep, drop = FALSE]
  pb$ground_truth_proportions <- pb$ground_truth_proportions[keep, , drop = FALSE]
  pb
}

#' Stratified validation / held-out split over the target pseudobulks.
hpo_make_split <- function(y, fraction, seed) {
  n <- nrow(y)
  if (n < 6L) stop("At least six target samples are required")
  fraction <- min(max(fraction, 0.2), 0.8)
  dominant <- max.col(y, ties.method = "first")
  dominant_mass <- apply(y, 1, max)
  cuts <- unique(as.numeric(quantile(dominant_mass, probs = seq(0, 1, length.out = 4), na.rm = TRUE)))
  mass_bin <- if (length(cuts) > 1L)
    cut(dominant_mass, breaks = cuts, include.lowest = TRUE, labels = FALSE) else rep(1L, n)
  strata <- interaction(dominant, mass_bin, drop = TRUE)
  target_n <- min(n - 3L, max(3L, round(n * fraction)))
  set.seed(seed)
  validation <- integer()
  for (level in levels(strata)) {
    members <- which(strata == level)
    take <- if (length(members) == 1L) 0L
            else min(length(members) - 1L, max(1L, round(length(members) * fraction)))
    if (take > 0L) validation <- c(validation, sample(members, take))
  }
  validation <- sort(unique(validation))
  if (length(validation) < target_n)
    validation <- sort(c(validation,
                         sample(setdiff(seq_len(n), validation), target_n - length(validation))))
  if (length(validation) > target_n) validation <- sort(sample(validation, target_n))
  test <- setdiff(seq_len(n), validation)
  list(validation = validation, test = test,
       validation_samples = rownames(y)[validation],
       test_samples = rownames(y)[test], strata = as.character(strata))
}

hpo_step_prepare <- function() {
  if (hpo_prepare_done() && !HPO$force) {
    hpo_log("prepare: already done, skipping"); return(invisible(TRUE))
  }
  hpo_load_workflow()
  hpo_log("prepare: source = %s", basename(HPO$train_bulk_file))
  hpo_log("prepare: target = %s", basename(HPO$test_bulk_file))

  source_pb <- hpo_read_pseudobulk(HPO$train_bulk_file, "train_")
  target_pb <- hpo_read_pseudobulk(HPO$test_bulk_file,  "test_")

  shared_ct <- intersect(colnames(source_pb$ground_truth_proportions),
                         colnames(target_pb$ground_truth_proportions))
  if (length(HPO$excluded_celltypes))
    shared_ct <- setdiff(shared_ct, HPO$excluded_celltypes)
  if (length(shared_ct) < 2L) stop("Fewer than two shared cell types between source and target")

  renorm <- function(pb) {
    gt <- pb$ground_truth_proportions[, shared_ct, drop = FALSE]
    mass <- rowSums(gt); mass[mass == 0] <- 1
    pb$ground_truth_proportions <- gt / mass
    if (!is.null(pb$global_signature_matrix))
      pb$global_signature_matrix <-
        as.matrix(pb$global_signature_matrix)[, shared_ct, drop = FALSE]
    pb
  }
  source_pb <- renorm(source_pb); target_pb <- renorm(target_pb)

  source_pb <- hpo_subsample(source_pb, HPO$max_source_samples, HPO$seed + 11L)
  target_pb <- hpo_subsample(target_pb, HPO$max_target_samples, HPO$seed + 12L)

  hpo_log("prepare: %d source bulks, %d target bulks, %d cell types",
          ncol(source_pb$bulk_expression_profiles),
          ncol(target_pb$bulk_expression_profiles), length(shared_ct))

  target_expression <- target_pb$bulk_expression_profiles
  ground_truth      <- target_pb$ground_truth_proportions

  prepared_meta <- list()
  for (p in names(HPO$preprocessing)) {
    path <- hpo_prepared_file(p)
    if (file.exists(path) && !HPO$force) {
      hpo_log("prepare: %s already cached", p)
      prepared_meta[[p]] <- readRDS(path)$meta
      next
    }
    spec <- HPO$preprocessing[[p]]
    hpo_log("prepare: building '%s' (%s + %s)", p,
            spec$matrix_normalization, spec$normalization_per_batch)

    prep <- quasar_build_pb(target_expression, source_pb, NULL, shared_ct,
                            HPO$top_n, HPO$top_perc, TRUE)
    norm_out <- normalize_bulks(prep$pb$bulk_expression_profiles, prep$bulk_e,
                                HPO$top_n, HPO$top_perc,
                                spec$matrix_normalization, HPO$var_cutoff)
    prepared_pb <- prep$pb
    prepared_pb$bulk_expression_profiles <- norm_out$pseudobulk_norm
    prepared_target <- norm_out$target_norm

    if (!setequal(rownames(ground_truth), colnames(prepared_target)))
      stop("Prepared target samples do not match the ground truth")

    meta <- list(preprocessing = p,
                 matrix_normalization = spec$matrix_normalization,
                 normalization_per_batch = spec$normalization_per_batch,
                 n_genes = nrow(prepared_target),
                 genes = rownames(prepared_target),
                 n_source = ncol(prepared_pb$bulk_expression_profiles),
                 n_target = ncol(prepared_target))
    hpo_save(list(prepared_target = prepared_target,
                  prepared_pb = prepared_pb, meta = meta), path)
    prepared_meta[[p]] <- meta
    hpo_log("prepare: %s -> %d genes", p, meta$n_genes)
    rm(prep, norm_out, prepared_pb, prepared_target); invisible(gc())
  }

  ground_truth <- ground_truth[sort(rownames(ground_truth)), , drop = FALSE]
  split <- hpo_make_split(ground_truth, HPO$validation_frac, HPO$seed + 9000L)

  selection_celltypes <- HPO$selection_celltypes_override
  if (!length(selection_celltypes)) selection_celltypes <- shared_ct

  setup <- list(
    created_at = Sys.time(),
    train_bulk_file = HPO$train_bulk_file, test_bulk_file = HPO$test_bulk_file,
    workflow_dir = HPO$workflow_dir, method_file = HPO$method_file,
    ground_truth = ground_truth, source_truth = source_pb$ground_truth_proportions,
    split = split, celltypes = shared_ct, selection_celltypes = selection_celltypes,
    configurations = hpo_configurations(), search_space = HPO$search_space,
    preprocessing = HPO$preprocessing, architectures = HPO$architectures,
    prepared_meta = prepared_meta,
    stage_steps = HPO$stage_steps, stage_keep = HPO$stage_keep,
    final_seeds = HPO$final_seeds,
    settings = as.list(HPO)[setdiff(ls(HPO),
                 c(".configurations", ".workflow_loaded", ".prepared"))]
  )
  hpo_save(setup, HPO$setup_file)

  hpo_write_csv(hpo_configurations(), "configurations.csv")
  hpo_write_csv(data.frame(parameter = rep(names(HPO$search_space),
                                           lengths(HPO$search_space)),
                           level = unlist(lapply(HPO$search_space, as.character),
                                          use.names = FALSE)),
                "search_space.csv")
  hpo_write_csv(data.frame(
    split = c(rep("validation", length(split$validation_samples)),
              rep("heldout",    length(split$test_samples))),
    sample_id = c(split$validation_samples, split$test_samples)),
    "target_split.csv")
  hpo_write_csv(data.frame(sample_id = rownames(ground_truth),
                           as.data.frame(ground_truth), check.names = FALSE),
                "target_ground_truth.csv")
  hpo_write_csv(do.call(rbind, lapply(prepared_meta, function(m)
    data.frame(preprocessing = m$preprocessing,
               matrix_normalization = m$matrix_normalization,
               normalization_per_batch = m$normalization_per_batch,
               n_genes = m$n_genes, n_source = m$n_source, n_target = m$n_target))),
    "prepared_datasets.csv")

  hpo_log("prepare: finished | %d validation / %d held-out target bulks",
          length(split$validation), length(split$test))
  invisible(TRUE)
}

hpo_setup <- function() {
  if (is.null(HPO$.setup)) {
    if (!file.exists(HPO$setup_file)) stop("setup missing; run the prepare step first")
    HPO$.setup <- readRDS(HPO$setup_file)
  }
  HPO$.setup
}

hpo_prepared <- function(preprocessing) {
  if (!is.null(HPO$.prepared) && identical(HPO$.prepared$meta$preprocessing, preprocessing))
    return(HPO$.prepared)
  HPO$.prepared <- NULL; invisible(gc())
  path <- hpo_prepared_file(preprocessing)
  if (!file.exists(path)) stop("Prepared data missing for ", preprocessing)
  hpo_log("loading prepared data (%s)", preprocessing)
  HPO$.prepared <- readRDS(path)
  HPO$.prepared
}

# ============================================================================ #
#  Run bookkeeping                                                             #
# ============================================================================ #
hpo_promoted_file <- function(stage)
  file.path(HPO$state_dir, sprintf("stage%02d_promoted.txt", as.integer(stage)))

hpo_promoted <- function(stage) {
  stage <- as.integer(stage)
  if (stage <= 1L) return(hpo_configurations()$config_id)
  path <- hpo_promoted_file(stage - 1L)
  if (!file.exists(path)) stop("Missing promotion list: ", path)
  ids <- trimws(readLines(path, warn = FALSE)); ids[nzchar(ids)]
}

hpo_stage_seeds <- function(stage)
  if (as.integer(stage) == HPO$n_stages) HPO$final_seeds else HPO$seed

hpo_manifest <- function(stage) {
  stage <- as.integer(stage)
  ids <- hpo_promoted(stage)
  grid <- expand.grid(seed = hpo_stage_seeds(stage), config_id = ids,
                      stringsAsFactors = FALSE)
  cfg <- hpo_configurations()
  manifest <- data.frame(
    config_id = grid$config_id, seed = as.integer(grid$seed),
    stage = stage, n_steps = as.integer(HPO$stage_steps[[stage]]),
    preprocessing = cfg$preprocessing[match(grid$config_id, cfg$config_id)],
    stringsAsFactors = FALSE)
  # group by preprocessing so a worker reloads the big prepared matrices rarely
  manifest[order(manifest$preprocessing, manifest$config_id, manifest$seed), , drop = FALSE]
}

hpo_run_key <- function(stage, config_id, seed)
  sprintf("stage%02d_%s_seed%d", as.integer(stage), config_id, as.integer(seed))
hpo_run_file <- function(stage, config_id, seed)
  file.path(HPO$run_dir, paste0(hpo_run_key(stage, config_id, seed), ".rds"))

hpo_run_success <- function(path, n_steps = NULL) {
  if (!file.exists(path)) return(FALSE)
  record <- tryCatch(readRDS(path), error = function(e) NULL)
  ok <- !is.null(record) && identical(record$status, "ok") &&
    identical(record$run_version, HPO$run_version)
  if (ok && !is.null(n_steps)) ok <- identical(as.integer(record$n_steps), as.integer(n_steps))
  ok
}

hpo_read_runs <- function(stage = NULL) {
  pattern <- if (is.null(stage)) "^stage[0-9]+_.*[.]rds$"
             else sprintf("^stage%02d_.*[.]rds$", as.integer(stage))
  files <- sort(list.files(HPO$run_dir, pattern = pattern, full.names = TRUE))
  records <- lapply(files, function(f) tryCatch(readRDS(f), error = function(e) NULL))
  names(records) <- tools::file_path_sans_ext(basename(files))
  Filter(Negate(is.null), records)
}

# ============================================================================ #
#  Fitting                                                                     #
# ============================================================================ #
hpo_evaluate <- function(prediction, samples, truth, selection)
  hpo_metrics(prediction, truth, samples = samples, selection = selection)

hpo_fit_job <- function(job) {
  hpo_load_workflow()
  suppressWarnings(try(torch::torch_set_num_threads(HPO$torch_threads), silent = TRUE))
  setup  <- hpo_setup()
  config <- hpo_config(job$config_id)
  data   <- hpo_prepared(config$preprocessing)
  train_args <- hpo_train_args(config)
  arch <- HPO$architectures[config$architecture]

  fit_once <- function() {
    started <- Sys.time()
    fitted <- quasar_perform_deconv(
      data$prepared_target, data$prepared_pb,
      n_steps = as.integer(job$n_steps), verbose = HPO$train_verbose,
      seed = as.integer(job$seed), architectures = arch,
      n_ensemble = 1L, uncertainty = FALSE, ci = 0.95,
      retrain_fraction = 0, reg_lambda = HPO$reg_lambda,
      n_sim = 1000L, train_args = train_args)
    elapsed <- as.numeric(difftime(Sys.time(), started, units = "secs"))
    prediction <- fitted$cell_proportions
    histories <- tryCatch({
      h <- fitted$model[[1]]$loss_histories
      idx <- seq(1L, length(h[[1]]), by = HPO$history_thin)
      lapply(h, function(x) as.numeric(x[idx]))
    }, error = function(e) NULL)
    rm(fitted); invisible(gc())
    list(prediction = prediction, elapsed_seconds = elapsed, histories = histories)
  }

  attempt <- tryCatch({
    fit <- fit_once()
    list(status = "ok", error = NULL, prediction = fit$prediction,
         elapsed_seconds = fit$elapsed_seconds, histories = fit$histories,
         validation = hpo_evaluate(fit$prediction, setup$split$validation_samples,
                                   setup$ground_truth, setup$selection_celltypes),
         test = hpo_evaluate(fit$prediction, setup$split$test_samples,
                             setup$ground_truth, setup$selection_celltypes))
  }, error = function(e) {
    list(status = "error", error = conditionMessage(e), prediction = NULL,
         elapsed_seconds = NA_real_, histories = NULL,
         validation = NULL, test = NULL)
  })

  record <- c(list(run_version = HPO$run_version, config_id = job$config_id,
                   is_baseline = isTRUE(config$is_baseline),
                   stage = as.integer(job$stage), n_steps = as.integer(job$n_steps),
                   seed = as.integer(job$seed), hyperparameters = config,
                   train_args = train_args, architecture = config$architecture,
                   hidden_dims = arch[[1]][[1]], worker = HPO$worker_id,
                   host = Sys.info()[["nodename"]], slurm_job = HPO$job_id,
                   finished_at = Sys.time()), attempt)
  hpo_save(record, hpo_run_file(job$stage, job$config_id, job$seed))

  if (record$status == "ok") {
    hpo_log("  %s: val RMSE %.5f | val r %.4f | test RMSE %.5f | %.1f s",
            hpo_run_key(job$stage, job$config_id, job$seed),
            record$validation$summary[[HPO$primary_rmse]],
            record$validation$summary[[HPO$primary_pearson]],
            record$test$summary[[HPO$primary_rmse]], record$elapsed_seconds)
  } else {
    hpo_log("  %s FAILED: %s", hpo_run_key(job$stage, job$config_id, job$seed),
            substr(record$error, 1, 200))
  }
  invisible(record)
}

hpo_claim_next <- function(manifest) {
  for (i in seq_len(nrow(manifest))) {
    job <- manifest[i, ]
    run_file <- hpo_run_file(job$stage, job$config_id, job$seed)
    if (hpo_run_success(run_file, job$n_steps)) next
    lock <- hpo_run_key(job$stage, job$config_id, job$seed)
    if (!hpo_try_lock(lock)) {
      if (!hpo_reclaim_if_stale(lock)) next
      if (!hpo_try_lock(lock)) next
    }
    if (hpo_run_success(run_file, job$n_steps)) { hpo_unlock(lock); next }
    return(list(job = job, lock = lock))
  }
  NULL
}

hpo_stage_progress <- function(manifest)
  sum(vapply(seq_len(nrow(manifest)), function(i)
    hpo_run_success(hpo_run_file(manifest$stage[i], manifest$config_id[i],
                                 manifest$seed[i]), manifest$n_steps[i]), logical(1)))
hpo_stage_complete <- function(manifest) hpo_stage_progress(manifest) == nrow(manifest)

hpo_step_stage <- function(stage) {
  manifest <- hpo_manifest(stage)
  hpo_log("stage %d: %d jobs (%d steps each)", stage, nrow(manifest),
          HPO$stage_steps[[stage]])
  if (hpo_stage_complete(manifest)) {
    hpo_log("stage %d: all runs present, skipping", stage); return(invisible(TRUE))
  }
  repeat {
    claim <- hpo_claim_next(manifest)
    if (is.null(claim)) break
    on.exit(hpo_unlock(claim$lock), add = FALSE)
    hpo_log("stage %d: taking %s (%d/%d done)", stage,
            hpo_run_key(stage, claim$job$config_id, claim$job$seed),
            hpo_stage_progress(manifest), nrow(manifest))
    hpo_fit_job(claim$job)
    hpo_unlock(claim$lock); on.exit()
  }
  invisible(TRUE)
}

# ============================================================================ #
#  Tables                                                                      #
# ============================================================================ #
hpo_run_table <- function(records) {
  if (!length(records)) return(data.frame())
  cfg <- hpo_configurations()
  rows <- lapply(records, function(r) {
    ok <- identical(r$status, "ok")
    v <- if (ok) r$validation$summary else setNames(rep(NA_real_, length(HPO$metric_names)), HPO$metric_names)
    t <- if (ok && !is.null(r$test)) r$test$summary else setNames(rep(NA_real_, length(HPO$metric_names)), HPO$metric_names)
    params <- cfg[match(r$config_id, cfg$config_id), HPO$parameter_names, drop = FALSE]
    base <- data.frame(config_id = r$config_id, is_baseline = isTRUE(r$is_baseline),
                       stage = r$stage, n_steps = r$n_steps, seed = r$seed,
                       status = r$status,
                       error = if (is.null(r$error)) "" else r$error,
                       elapsed_seconds = if (ok) r$elapsed_seconds else NA_real_,
                       stringsAsFactors = FALSE)
    metrics <- as.data.frame(as.list(c(setNames(v, paste0("val_", names(v))),
                                       setNames(t, paste0("test_", names(t))))))
    cbind(base, params, metrics)
  })
  out <- do.call(rbind, rows); rownames(out) <- NULL
  out$val_rmse <- out[[paste0("val_", HPO$primary_rmse)]]
  out$val_pearson <- out[[paste0("val_", HPO$primary_pearson)]]
  out$test_rmse <- out[[paste0("test_", HPO$primary_rmse)]]
  out$test_pearson <- out[[paste0("test_", HPO$primary_pearson)]]
  out
}

hpo_summarise_stage <- function(run_table) {
  ok <- run_table[run_table$status == "ok" &
                    is.finite(run_table$val_rmse) &
                    is.finite(run_table$val_pearson), , drop = FALSE]
  if (!nrow(ok)) stop("Every configuration failed in this stage")
  cfg <- hpo_configurations()
  summary <- do.call(rbind, lapply(unique(ok$config_id), function(id) {
    rows <- ok[ok$config_id == id, , drop = FALSE]
    agg <- function(col) mean(rows[[col]], na.rm = TRUE)
    data.frame(config_id = id, is_baseline = rows$is_baseline[[1]],
               n_repeats = nrow(rows),
               val_rmse = agg("val_rmse"), val_rmse_sd = stats::sd(rows$val_rmse),
               val_pearson = agg("val_pearson"),
               val_pearson_sd = stats::sd(rows$val_pearson),
               val_spearman = agg("val_spearman_celltype"),
               val_ccc = agg("val_ccc_celltype"),
               val_rmse_sample = agg("val_rmse_sample"),
               val_r2 = agg("val_r2_overall"),
               test_rmse = agg("test_rmse"), test_pearson = agg("test_pearson"),
               test_ccc = agg("test_ccc_celltype"), test_r2 = agg("test_r2_overall"),
               elapsed_seconds = sum(rows$elapsed_seconds, na.rm = TRUE),
               stringsAsFactors = FALSE)
  }))
  candidates <- !summary$is_baseline
  summary$selection_score <- NA_real_
  if (any(candidates)) {
    sub <- summary[candidates, , drop = FALSE]
    summary$selection_score[candidates] <-
      (rank(sub$val_rmse, ties.method = "average") +
         rank(-sub$val_pearson, ties.method = "average")) / (2 * nrow(sub))
  }
  summary <- merge(summary, cfg[, c("config_id", HPO$parameter_names)],
                   by = "config_id", sort = FALSE)
  summary[order(summary$is_baseline, summary$selection_score,
                summary$val_rmse, -summary$val_pearson), , drop = FALSE]
}

hpo_step_select <- function(stage) {
  stage <- as.integer(stage)
  promoted_file <- hpo_promoted_file(stage)
  if (file.exists(promoted_file) && !HPO$force) {
    hpo_log("select %d: already done, skipping", stage)
    return(invisible(readLines(promoted_file, warn = FALSE)))
  }
  records <- hpo_read_runs(stage)
  if (!length(records)) stop("No run records found for stage ", stage)
  run_table <- hpo_run_table(records)
  expected <- nrow(hpo_manifest(stage))
  n_failed <- sum(run_table$status != "ok")
  hpo_log("select %d: %d/%d runs (%d ok, %d failed)", stage, nrow(run_table),
          expected, sum(run_table$status == "ok"), n_failed)
  if (n_failed) {
    failed <- run_table[run_table$status != "ok", , drop = FALSE]
    for (i in seq_len(nrow(failed)))
      hpo_log("  failed: %s seed %d - %s", failed$config_id[i], failed$seed[i],
              substr(failed$error[i], 1, 160))
  }
  summary <- hpo_summarise_stage(run_table)
  hpo_write_csv(summary, sprintf("stage%02d_summary.csv", stage))
  candidates <- summary[!summary$is_baseline, , drop = FALSE]
  keep <- min(HPO$stage_keep[[stage]], nrow(candidates))
  promoted <- unique(c(hpo_baseline_ids(), head(candidates$config_id, keep)))
  cat(sprintf("\nTop configurations on the validation half (stage %d):\n", stage))
  print(head(summary[, c("config_id", "n_repeats", "val_rmse", "val_pearson",
                         "selection_score")], min(12L, nrow(summary))),
        row.names = FALSE, digits = 5)
  tmp <- sprintf("%s.tmp%d", promoted_file, Sys.getpid())
  writeLines(promoted, tmp)
  if (!file.rename(tmp, promoted_file)) { unlink(tmp); stop("Could not create ", promoted_file) }
  hpo_log("select %d: promoted %s", stage, paste(promoted, collapse = ", "))
  invisible(promoted)
}

# ============================================================================ #
#  Figures                                                                     #
# ============================================================================ #
hpo_theme <- function(mar = c(4.2, 4.4, 2.6, 1.2), ...) {
  par(bty = "n", las = 1, mar = mar, mgp = c(2.7, 0.65, 0), tcl = -0.28,
      cex.axis = 0.85, cex.lab = 1.0, cex.main = 1.05, font.main = 1,
      col.axis = "grey20", col.lab = "grey10", fg = "grey35", ...)
}
hpo_grid <- function(h = TRUE) {
  if (h) abline(h = axTicks(2), col = "grey92", lwd = 0.8)
}
hpo_alpha <- function(col, alpha) {
  rgb <- grDevices::col2rgb(col) / 255
  grDevices::rgb(rgb[1], rgb[2], rgb[3], alpha = alpha)
}

#' Render one figure into every requested format and dump its source data.
hpo_figure <- function(name, draw, width = 9, height = 6, data = NULL, caption = "") {
  stem <- file.path(HPO$plot_dir, name)
  produced <- character()
  for (fmt in HPO$fig_formats) {
    ok <- tryCatch({
      switch(fmt,
        png  = grDevices::png(paste0(stem, ".png"),
                              width = width * HPO$fig_dpi, height = height * HPO$fig_dpi,
                              res = HPO$fig_dpi, type = "cairo", bg = "white"),
        tiff = grDevices::tiff(paste0(stem, ".tiff"),
                               width = width * HPO$fig_dpi, height = height * HPO$fig_dpi,
                               res = HPO$fig_dpi, compression = "lzw",
                               type = "cairo", bg = "white"),
        pdf  = grDevices::pdf(paste0(stem, ".pdf"), width = width, height = height,
                              useDingbats = FALSE),
        stop("Unknown figure format: ", fmt))
      on.exit(try(grDevices::dev.off(), silent = TRUE), add = FALSE)
      draw()
      grDevices::dev.off(); on.exit()
      TRUE
    }, error = function(e) {
      try(while (grDevices::dev.cur() > 1L) grDevices::dev.off(), silent = TRUE)
      hpo_log("figure %s (%s) failed: %s", name, fmt, conditionMessage(e)); FALSE
    })
    if (ok) produced <- c(produced, paste0(stem, ".", fmt))
  }
  if (!is.null(data)) {
    hpo_write_csv(data, paste0(name, ".csv"), subdir = "figure_data")
    HPO$.figure_data[[name]] <- data
  }
  HPO$.figure_meta[[name]] <- list(files = produced, caption = caption)
  invisible(produced)
}

#' Boxplot + jittered points + median trend for one discrete hyperparameter.
hpo_factor_panel <- function(df, parameter, metric, ylab, main = NULL,
                             baseline = NA_real_, lower_is_better = TRUE,
                             xlab_override = NULL) {
  levels_all <- HPO$search_space[[parameter]]
  x <- factor(as.character(df[[parameter]]), levels = as.character(levels_all))
  y <- df[[metric]]
  keep <- !is.na(x) & is.finite(y)
  x <- droplevels(x[keep]); y <- y[keep]
  if (!length(y)) { plot.new(); title(main = main); return(invisible(NULL)) }

  labels <- levels(x)
  if (parameter == "preprocessing")
    labels <- vapply(levels(x), function(l) HPO$preprocessing[[l]]$label, character(1))
  if (parameter == "architecture")
    labels <- unname(HPO$architecture_labels[levels(x)])
  if (parameter == "learning_rate")
    labels <- formatC(as.numeric(levels(x)), format = "g", digits = 2)

  ylim <- range(c(y, baseline), na.rm = TRUE, finite = TRUE)
  pad <- diff(ylim) * 0.08; if (!is.finite(pad) || pad == 0) pad <- abs(ylim[1]) * 0.05 + 1e-6
  ylim <- ylim + c(-pad, pad)

  plot(NULL, xlim = c(0.5, nlevels(x) + 0.5), ylim = ylim, axes = FALSE,
       xlab = "", ylab = "")
  hpo_grid()
  boxplot(y ~ x, add = TRUE, outline = FALSE, border = "grey45",
          col = hpo_alpha(HPO$col_primary, 0.14), lwd = 1.1, boxwex = 0.55,
          axes = FALSE, xlab = "", ylab = "")
  axis(2, col = "grey40")
  axis(1, at = seq_along(levels(x)), labels = labels, col = "grey40",
       las = if (max(nchar(labels)) > 6) 2 else 1,
       cex.axis = if (max(nchar(labels)) > 10) 0.7 else 0.85)
  set.seed(7)
  points(jitter(as.integer(x), amount = 0.16), y, pch = 21, cex = 0.75,
         col = hpo_alpha(HPO$col_primary, 0.85), bg = hpo_alpha(HPO$col_primary, 0.35))
  med <- tapply(y, x, median, na.rm = TRUE)
  lines(seq_along(med), med, col = HPO$col_accent, lwd = 2.2)
  points(seq_along(med), med, pch = 18, cex = 1.25, col = HPO$col_accent)
  if (is.finite(baseline)) {
    abline(h = baseline, lty = 2, lwd = 1.4, col = HPO$col_source)
    mtext("source-only baseline", side = 4, line = 0.2, at = baseline,
          cex = 0.6, col = HPO$col_source, las = 0)
  }
  best <- if (lower_is_better) which.min(med) else which.max(med)
  if (length(best) == 1L)
    points(best, med[best], pch = 23, cex = 1.7, lwd = 1.4,
           col = "grey20", bg = HPO$col_gold)
  title(xlab = if (is.null(xlab_override)) HPO$parameter_plain[[parameter]] else xlab_override,
        ylab = ylab, main = main)
  box(bty = "l", col = "grey40")
  invisible(list(median = med, n = table(x)))
}

hpo_factor_effect_table <- function(df, metric_rmse = "val_rmse",
                                    metric_pearson = "val_pearson") {
  out <- lapply(HPO$parameter_names, function(p) {
    x <- factor(as.character(df[[p]]), levels = as.character(HPO$search_space[[p]]))
    keep <- !is.na(x)
    d <- data.frame(parameter = p, level = as.character(x[keep]),
                    rmse = df[[metric_rmse]][keep],
                    pearson = df[[metric_pearson]][keep], stringsAsFactors = FALSE)
    agg <- do.call(rbind, lapply(split(d, d$level), function(g)
      data.frame(parameter = p, level = g$level[1], n = nrow(g),
                 mean_rmse = mean(g$rmse, na.rm = TRUE),
                 median_rmse = median(g$rmse, na.rm = TRUE),
                 sd_rmse = stats::sd(g$rmse),
                 mean_pearson = mean(g$pearson, na.rm = TRUE),
                 median_pearson = median(g$pearson, na.rm = TRUE),
                 best_rmse = min(g$rmse, na.rm = TRUE), stringsAsFactors = FALSE)))
    agg[order(suppressWarnings(as.numeric(agg$level)), agg$level), , drop = FALSE]
  })
  out <- do.call(rbind, out); rownames(out) <- NULL; out
}

hpo_eta_squared <- function(y, g) {
  keep <- is.finite(y) & !is.na(g)
  y <- y[keep]; g <- factor(as.character(g[keep]))
  if (length(unique(g)) < 2L || length(y) < 3L) return(NA_real_)
  grand <- mean(y); ss_tot <- sum((y - grand)^2)
  if (!is.finite(ss_tot) || ss_tot <= 0) return(NA_real_)
  ss_between <- sum(vapply(split(y, g), function(v) length(v) * (mean(v) - grand)^2, numeric(1)))
  ss_between / ss_tot
}

hpo_importance_table <- function(df) {
  do.call(rbind, lapply(HPO$parameter_names, function(p) {
    numeric_param <- p %in% HPO$numeric_parameters
    xv <- if (numeric_param) as.numeric(df[[p]]) else NA
    data.frame(
      parameter = p, label = HPO$parameter_plain[[p]],
      n_levels = length(unique(df[[p]])),
      eta2_rmse = hpo_eta_squared(df$val_rmse, df[[p]]),
      eta2_pearson = hpo_eta_squared(df$val_pearson, df[[p]]),
      spearman_rmse = if (numeric_param) hpo_safe_cor(xv, df$val_rmse, "spearman") else NA_real_,
      spearman_pearson = if (numeric_param) hpo_safe_cor(xv, df$val_pearson, "spearman") else NA_real_,
      range_median_rmse = {
        m <- tapply(df$val_rmse, factor(as.character(df[[p]])), median, na.rm = TRUE)
        if (length(m) > 1L) diff(range(m, na.rm = TRUE)) else NA_real_
      },
      stringsAsFactors = FALSE)
  }))
}

hpo_interaction_matrix <- function(df, row_param, col_param, metric = "val_rmse") {
  rows <- as.character(HPO$search_space[[row_param]])
  cols <- as.character(HPO$search_space[[col_param]])
  m <- matrix(NA_real_, length(rows), length(cols), dimnames = list(rows, cols))
  for (i in seq_along(rows)) for (j in seq_along(cols)) {
    sel <- as.character(df[[row_param]]) == rows[i] &
           as.character(df[[col_param]]) == cols[j]
    if (any(sel, na.rm = TRUE)) m[i, j] <- mean(df[[metric]][sel], na.rm = TRUE)
  }
  m
}

hpo_heatmap <- function(m, main, row_lab, col_lab, row_names = rownames(m),
                        col_names = colnames(m), digits = 4) {
  ramp <- grDevices::colorRampPalette(c("#1B5E7E", "#7FB2C8", "#F3F0E7", "#E3A6A1", "#B33A3A"))
  finite <- m[is.finite(m)]
  if (!length(finite)) { plot.new(); title(main = main); return(invisible(NULL)) }
  lo <- min(finite); hi <- max(finite)
  if (hi - lo <= 0) { lo <- lo - 1e-9; hi <- hi + 1e-9 }
  breaks <- seq(lo, hi, length.out = 51)
  image(x = seq_len(ncol(m)), y = seq_len(nrow(m)), z = t(m[nrow(m):1, , drop = FALSE]),
        col = ramp(50), breaks = breaks, axes = FALSE, xlab = "", ylab = "")
  axis(1, at = seq_len(ncol(m)), labels = col_names, col = "grey40", cex.axis = 0.75,
       las = if (max(nchar(col_names)) > 8) 2 else 1)
  axis(2, at = seq_len(nrow(m)), labels = rev(row_names), col = "grey40", cex.axis = 0.75)
  for (i in seq_len(nrow(m))) for (j in seq_len(ncol(m))) {
    v <- m[nrow(m) - i + 1L, j]
    if (is.finite(v))
      text(j, i, formatC(v, format = "f", digits = digits), cex = 0.62, col = "grey15")
  }
  title(main = main, xlab = col_lab, ylab = row_lab)
  invisible(NULL)
}

hpo_colour_bar <- function(values, label) {
  ramp <- grDevices::colorRampPalette(c("#1B5E7E", "#7FB2C8", "#F3F0E7", "#E3A6A1", "#B33A3A"))
  finite <- values[is.finite(values)]
  if (!length(finite)) { plot.new(); return(invisible(NULL)) }
  rng <- range(finite)
  if (diff(rng) <= 0) rng <- rng + c(-1e-9, 1e-9)
  par(mar = c(4.2, 1.0, 2.6, 3.4))
  image(1, seq(rng[1], rng[2], length.out = 50), matrix(seq(rng[1], rng[2], length.out = 50), 1),
        col = ramp(50), axes = FALSE, xlab = "", ylab = "")
  axis(4, col = "grey40", cex.axis = 0.7)
  mtext(label, side = 3, line = 0.4, cex = 0.7, col = "grey20")
}

# ============================================================================ #
#  Analysis                                                                    #
# ============================================================================ #
hpo_step_analyze <- function() {
  if (file.exists(HPO$result_file) && !HPO$force) {
    hpo_log("analyze: results already exist, skipping")
    return(invisible(readRDS(HPO$result_file)))
  }
  hpo_make_dirs()
  setup <- hpo_setup()
  ground_truth <- setup$ground_truth
  split <- setup$split
  selection <- setup$selection_celltypes

  HPO$.figure_data <- list(); HPO$.figure_meta <- list()

  records <- hpo_read_runs()
  if (!length(records)) stop("No run records found in ", HPO$run_dir)
  run_table <- hpo_run_table(records)
  stages_present <- sort(unique(run_table$stage))
  final_stage <- max(stages_present)
  screening_stage <- min(stages_present)

  stage_summaries <- lapply(stages_present, function(s)
    hpo_summarise_stage(run_table[run_table$stage == s, , drop = FALSE]))
  names(stage_summaries) <- paste0("stage", stages_present)

  hpo_log("analyze: %d runs across %d stage(s); final stage %d",
          nrow(run_table), length(stages_present), final_stage)

  # ---- ensembles over seeds -------------------------------------------------
  ensemble <- function(config_id, stage) {
    keep <- Filter(function(r) identical(r$config_id, config_id) &&
                     r$stage == stage && identical(r$status, "ok"), records)
    if (!length(keep)) return(NULL)
    predictions <- lapply(keep, function(r) as.matrix(r$prediction))
    list(prediction = Reduce(`+`, predictions) / length(predictions),
         seeds = vapply(keep, function(r) r$seed, integer(1)), n = length(predictions))
  }

  final_summary <- stage_summaries[[paste0("stage", final_stage)]]
  candidates <- final_summary[!final_summary$is_baseline, , drop = FALSE]
  if (!nrow(candidates)) stop("No successful non-baseline configuration in the final stage")

  candidate_ensembles <- setNames(lapply(candidates$config_id,
                                         function(id) ensemble(id, final_stage)),
                                  candidates$config_id)
  candidate_ensembles <- Filter(Negate(is.null), candidate_ensembles)
  candidate_validation <- lapply(candidate_ensembles, function(x)
    hpo_evaluate(x$prediction, split$validation_samples, ground_truth, selection))

  ensemble_summary <- do.call(rbind, lapply(names(candidate_validation), function(id) {
    m <- candidate_validation[[id]]$summary
    data.frame(config_id = id, n_seeds = candidate_ensembles[[id]]$n,
               as.data.frame(as.list(setNames(m, paste0("val_", names(m))))),
               stringsAsFactors = FALSE)
  }))
  ensemble_summary$selection_score <-
    (rank(ensemble_summary$val_rmse_celltype, ties.method = "average") +
       rank(-ensemble_summary$val_pearson_celltype, ties.method = "average")) /
    (2 * nrow(ensemble_summary))
  ensemble_summary <- ensemble_summary[order(ensemble_summary$selection_score,
                                             ensemble_summary$val_rmse_celltype), , drop = FALSE]

  best_id <- ensemble_summary$config_id[[1]]
  best_config <- hpo_config(best_id)
  best_ens <- candidate_ensembles[[best_id]]
  best_validation <- candidate_validation[[best_id]]
  best_test <- hpo_evaluate(best_ens$prediction, split$test_samples, ground_truth, selection)

  # ---- baselines ------------------------------------------------------------
  baseline_ids <- hpo_baseline_ids()
  baseline_fits <- list()
  for (id in baseline_ids) {
    ens <- NULL
    for (s in rev(stages_present)) { ens <- ensemble(id, s); if (!is.null(ens)) break }
    if (is.null(ens)) next
    baseline_fits[[id]] <- list(
      ensemble = ens,
      validation = hpo_evaluate(ens$prediction, split$validation_samples, ground_truth, selection),
      test = hpo_evaluate(ens$prediction, split$test_samples, ground_truth, selection))
  }
  if (!length(baseline_fits)) stop("No source-only baseline completed")
  baseline_table <- do.call(rbind, lapply(names(baseline_fits), function(id) {
    cfgb <- hpo_config(id)
    data.frame(config_id = id, preprocessing = cfgb$preprocessing,
               architecture = cfgb$architecture, n_seeds = baseline_fits[[id]]$ensemble$n,
               val_rmse = baseline_fits[[id]]$validation$summary[[HPO$primary_rmse]],
               val_pearson = baseline_fits[[id]]$validation$summary[[HPO$primary_pearson]],
               test_rmse = baseline_fits[[id]]$test$summary[[HPO$primary_rmse]],
               test_pearson = baseline_fits[[id]]$test$summary[[HPO$primary_pearson]],
               stringsAsFactors = FALSE)
  }))
  baseline_table <- baseline_table[order(baseline_table$val_rmse), , drop = FALSE]
  best_baseline_id <- baseline_table$config_id[[1]]
  baseline_validation <- baseline_fits[[best_baseline_id]]$validation
  baseline_test <- baseline_fits[[best_baseline_id]]$test
  baseline_ens <- baseline_fits[[best_baseline_id]]$ensemble
  baseline_rmse_ref <- baseline_validation$summary[[HPO$primary_rmse]]

  # ---- screening frame ------------------------------------------------------
  screening <- stage_summaries[[paste0("stage", screening_stage)]]
  screening_candidates <- screening[!screening$is_baseline, , drop = FALSE]

  factor_effects <- hpo_factor_effect_table(screening_candidates)
  importance <- hpo_importance_table(screening_candidates)
  importance <- importance[order(-importance$eta2_rmse), , drop = FALSE]

  # ======================================================================== #
  #  Tables                                                                  #
  # ======================================================================== #
  hpo_write_csv(run_table, "all_runs.csv")
  hpo_write_csv(do.call(rbind, Map(function(x, s) transform(x, stage = s),
                                   stage_summaries, stages_present)),
                "stage_summaries.csv")
  hpo_write_csv(ensemble_summary, "final_ensemble_validation.csv")
  hpo_write_csv(factor_effects, "hyperparameter_marginal_effects.csv")
  hpo_write_csv(importance, "hyperparameter_importance.csv")
  hpo_write_csv(baseline_table, "baseline_summary.csv")

  per_ct <- rbind(
    transform(baseline_validation$per_celltype, model = "baseline", split = "validation"),
    transform(baseline_test$per_celltype,       model = "baseline", split = "heldout"),
    transform(best_validation$per_celltype,     model = "selected", split = "validation"),
    transform(best_test$per_celltype,           model = "selected", split = "heldout"))
  hpo_write_csv(per_ct, "per_celltype_metrics.csv")

  interaction_lr_bs <- hpo_interaction_matrix(screening_candidates, "learning_rate", "batch_size")
  interaction_pp_ar <- hpo_interaction_matrix(screening_candidates, "preprocessing", "architecture")
  hpo_write_csv(data.frame(learning_rate = rownames(interaction_lr_bs),
                           as.data.frame(interaction_lr_bs), check.names = FALSE),
                "interaction_learning_rate_batch_size.csv")
  hpo_write_csv(data.frame(preprocessing = rownames(interaction_pp_ar),
                           as.data.frame(interaction_pp_ar), check.names = FALSE),
                "interaction_preprocessing_architecture.csv")

  write_predictions <- function(pred, name) {
    df <- data.frame(sample_id = rownames(pred), as.data.frame(pred), check.names = FALSE)
    hpo_write_csv(df, name, subdir = "predictions")
  }
  write_predictions(best_ens$prediction, "predicted_proportions_selected.csv")
  write_predictions(baseline_ens$prediction, "predicted_proportions_baseline.csv")

  comparison <- data.frame(
    model = c(sprintf("source-only baseline (%s)", best_baseline_id),
              sprintf("selected (%s)", best_id)),
    val_rmse = c(baseline_validation$summary[[HPO$primary_rmse]],
                 best_validation$summary[[HPO$primary_rmse]]),
    val_pearson = c(baseline_validation$summary[[HPO$primary_pearson]],
                    best_validation$summary[[HPO$primary_pearson]]),
    test_rmse = c(baseline_test$summary[[HPO$primary_rmse]],
                  best_test$summary[[HPO$primary_rmse]]),
    test_pearson = c(baseline_test$summary[[HPO$primary_pearson]],
                     best_test$summary[[HPO$primary_pearson]]),
    test_ccc = c(baseline_test$summary[["ccc_celltype"]], best_test$summary[["ccc_celltype"]]),
    test_r2 = c(baseline_test$summary[["r2_overall"]], best_test$summary[["r2_overall"]]),
    stringsAsFactors = FALSE)
  hpo_write_csv(comparison, "final_comparison.csv")
  hpo_write_csv(cbind(best_config, n_seeds = best_ens$n), "best_hyperparameters.csv")

  best_train_args <- hpo_train_args(best_config)
  snippet <- file.path(HPO$output_dir, sprintf("best_train_args_%s.R", HPO$run_version))
  writeLines(c(
    sprintf("# selected configuration: %s (run %s)", best_id, HPO$run_version),
    sprintf("architectures <- list(%s = list(c(%s), c(%s)))", best_config$architecture,
            paste(HPO$architectures[[best_config$architecture]][[1]], collapse = ", "),
            paste(HPO$architectures[[best_config$architecture]][[2]], collapse = ", ")),
    sprintf("matrix_normalization <- \"%s\"",
            HPO$preprocessing[[best_config$preprocessing]]$matrix_normalization),
    paste0("train_args <- ", paste(deparse(best_train_args), collapse = "\n"))), snippet)

  # ======================================================================== #
  #  Figures                                                                 #
  # ======================================================================== #
  metric_pairs <- list(
    list(metric = "val_rmse", ylab = "Validation RMSE (mean over cell types)", lower = TRUE),
    list(metric = "val_pearson", ylab = "Validation Pearson r (mean over cell types)", lower = FALSE))

  single_factor_figure <- function(parameter, index, caption) {
    hpo_figure(sprintf("%02d_effect_%s", index, parameter), function() {
      par(oma = c(0, 0, 2.4, 0))
      layout(matrix(1:2, nrow = 1))
      for (mp in metric_pairs) {
        hpo_theme()
        hpo_factor_panel(screening_candidates, parameter, mp$metric, mp$ylab,
                         main = NULL,
                         baseline = if (mp$metric == "val_rmse")
                           baseline_rmse_ref else
                           baseline_validation$summary[[HPO$primary_pearson]],
                         lower_is_better = mp$lower)
      }
      layout(1)
      mtext(sprintf("Effect of %s  (n = %d screening configurations)",
                    HPO$parameter_plain[[parameter]], nrow(screening_candidates)),
            outer = TRUE, line = -1.6, cex = 1.0, col = "grey15")
    }, width = 10, height = 4.8,
    data = factor_effects[factor_effects$parameter == parameter, , drop = FALSE],
    caption = caption)
  }

  single_factor_figure("learning_rate", 1,
    "Validation error and correlation as a function of the Adam learning rate. Diamond marks the best-performing level; dashed line is the source-only baseline.")
  single_factor_figure("batch_size", 2,
    "Effect of mini-batch size. Note that the basis decomposer is tied to the batch size, so this also changes the LAFBA reconstruction problem.")
  single_factor_figure("preprocessing", 3,
    "Head-to-head comparison of CPM + log1p/min-max against raw counts + log1p/z-score.")
  single_factor_figure("architecture", 4,
    "Four-layer encoder with a 64-unit versus a 128-unit bottleneck.")
  single_factor_figure("warmup_steps", 5,
    "Number of source-only warm-up steps before target pseudo-labels enter the ranking loss.")

  # lambda panel (three weights side by side, both metrics stacked)
  hpo_figure("06_effect_lambda_weights", function() {
    par(oma = c(0, 0, 2.4, 0))
    layout(matrix(1:6, nrow = 2, byrow = TRUE))
    for (mp in metric_pairs) {
      for (p in c("lambda_rec", "lambda_basis", "lambda_rank")) {
        hpo_theme(mar = c(4.6, 4.4, 2.2, 1.2))
        hpo_factor_panel(screening_candidates, p, mp$metric,
                         if (p == "lambda_rec") mp$ylab else "",
                         main = HPO$parameter_plain[[p]],
                         baseline = if (mp$metric == "val_rmse") baseline_rmse_ref
                                    else baseline_validation$summary[[HPO$primary_pearson]],
                         lower_is_better = mp$lower)
      }
    }
    layout(1)
    mtext("LAFBA loss weights: zero switches the corresponding term off",
          outer = TRUE, line = -1.4, cex = 1.0, col = "grey15")
  }, width = 12, height = 7.5,
  data = factor_effects[factor_effects$parameter %in%
                          c("lambda_rec", "lambda_basis", "lambda_rank"), , drop = FALSE],
  caption = "Marginal effect of the three domain-adaptation loss weights. The leftmost level (0) removes that term entirely, so the gap between 0 and the remaining levels is the isolated contribution of each loss.")

  # importance
  hpo_figure("07_hyperparameter_importance", function() {
    hpo_theme(mar = c(4.2, 10.5, 3.0, 2.0))
    imp <- importance[order(importance$eta2_rmse), , drop = FALSE]
    vals <- imp$eta2_rmse; vals[!is.finite(vals)] <- 0
    bp <- barplot(vals, horiz = TRUE, col = hpo_alpha(HPO$col_primary, 0.85),
                  border = NA, xlab = expression("Variance in validation RMSE explained (" * eta^2 * ")"),
                  names.arg = imp$label, las = 1, xlim = c(0, max(vals) * 1.18))
    text(vals, bp, labels = sprintf(" %.3f", vals), pos = 4, cex = 0.72, col = "grey25")
    abline(v = 0, col = "grey40")
    title(main = "Which hyperparameters actually matter?")
    mtext("one-way variance decomposition over the screening grid",
          side = 3, line = 0.1, cex = 0.72, col = "grey40")
  }, width = 8.5, height = 5.6, data = importance,
  caption = "Fraction of the between-configuration variance in validation RMSE attributable to each hyperparameter. Large values identify the knobs worth tuning; near-zero values identify knobs that can be fixed.")

  # interactions
  hpo_figure("08_interactions", function() {
    layout(matrix(c(1, 2, 3, 4), nrow = 1), widths = c(1, 0.22, 1, 0.22))
    hpo_theme(mar = c(4.6, 5.6, 3.0, 1.0))
    hpo_heatmap(interaction_lr_bs, "Learning rate x batch size",
                "Learning rate", "Batch size",
                row_names = formatC(as.numeric(rownames(interaction_lr_bs)),
                                    format = "g", digits = 2))
    hpo_colour_bar(interaction_lr_bs, "val RMSE")
    hpo_theme(mar = c(4.6, 9.5, 3.0, 1.0))
    hpo_heatmap(interaction_pp_ar, "Preprocessing x architecture",
                "Preprocessing", "Architecture",
                row_names = vapply(rownames(interaction_pp_ar),
                                   function(l) HPO$preprocessing[[l]]$label, character(1)),
                col_names = unname(HPO$architecture_labels[colnames(interaction_pp_ar)]))
    hpo_colour_bar(interaction_pp_ar, "val RMSE")
    layout(1)
  }, width = 12, height = 5.4,
  data = data.frame(row = rownames(interaction_lr_bs), as.data.frame(interaction_lr_bs),
                    check.names = FALSE),
  caption = "Mean validation RMSE for every cell of two two-way slices of the grid. Cells with no sampled configuration are blank.")

  # validation vs held-out
  hpo_figure("09_validation_vs_heldout", function() {
    hpo_theme(mar = c(4.4, 4.6, 3.2, 1.4))
    d <- screening_candidates
    ok <- is.finite(d$val_rmse) & is.finite(d$test_rmse)
    d <- d[ok, , drop = FALSE]
    rng <- range(c(d$val_rmse, d$test_rmse), finite = TRUE)
    plot(NULL, xlim = rng, ylim = rng, axes = FALSE,
         xlab = "Validation RMSE", ylab = "Held-out RMSE")
    hpo_grid()
    abline(0, 1, lty = 2, col = "grey55")
    points(d$val_rmse, d$test_rmse, pch = 21, cex = 1.0,
           col = hpo_alpha(HPO$col_primary, 0.9), bg = hpo_alpha(HPO$col_primary, 0.35))
    axis(1, col = "grey40"); axis(2, col = "grey40")
    box(bty = "l", col = "grey40")
    fit <- try(stats::lm(test_rmse ~ val_rmse, data = d), silent = TRUE)
    if (!inherits(fit, "try-error")) abline(fit, col = HPO$col_accent, lwd = 2)
    points(baseline_validation$summary[[HPO$primary_rmse]],
           baseline_test$summary[[HPO$primary_rmse]], pch = 8, cex = 1.8, lwd = 2, col = "grey25")
    points(best_validation$summary[[HPO$primary_rmse]],
           best_test$summary[[HPO$primary_rmse]], pch = 23, cex = 2.0, lwd = 1.4,
           col = "grey20", bg = HPO$col_gold)
    rho <- hpo_safe_cor(d$val_rmse, d$test_rmse, "spearman")
    legend("topleft", bty = "n", cex = 0.8,
           legend = c(sprintf("Spearman rho = %.3f", rho), "identity", "linear fit",
                      "source-only baseline", "selected ensemble"),
           pch = c(NA, NA, NA, 8, 23), lty = c(NA, 2, 1, NA, NA),
           col = c(NA, "grey55", HPO$col_accent, "grey25", "grey20"),
           pt.bg = c(NA, NA, NA, NA, HPO$col_gold))
    title(main = "Does validation ranking transfer to held-out data?")
  }, width = 7.2, height = 6.2,
  data = screening_candidates[, c("config_id", "val_rmse", "val_pearson",
                                  "test_rmse", "test_pearson")],
  caption = "Each point is one screening configuration. Points close to the identity line and a high rank correlation indicate that selecting on the validation half does not overfit the held-out half.")

  # search progress
  progress_df <- {
    d <- screening_candidates[order(screening_candidates$config_id), , drop = FALSE]
    d <- d[is.finite(d$val_rmse), , drop = FALSE]
    data.frame(evaluated = seq_len(nrow(d)), config_id = d$config_id,
               val_rmse = d$val_rmse, best_so_far = cummin(d$val_rmse),
               stringsAsFactors = FALSE)
  }
  hpo_figure("10_search_progress", function() {
    hpo_theme(mar = c(4.4, 4.6, 3.2, 1.4))
    plot(NULL, xlim = range(progress_df$evaluated), axes = FALSE,
         xlab = "Configurations evaluated", ylab = "Validation RMSE",
         ylim = range(c(progress_df$val_rmse, baseline_rmse_ref), finite = TRUE))
    hpo_grid()
    points(progress_df$evaluated, progress_df$val_rmse, pch = 21,
           col = hpo_alpha(HPO$col_primary, 0.7), bg = hpo_alpha(HPO$col_primary, 0.25))
    lines(progress_df$evaluated, progress_df$best_so_far, col = HPO$col_accent, lwd = 2.4)
    abline(h = baseline_rmse_ref, lty = 2, col = HPO$col_source, lwd = 1.5)
    axis(1, col = "grey40"); axis(2, col = "grey40")
    box(bty = "l", col = "grey40")
    legend("topright", bty = "n", cex = 0.8,
           legend = c("individual configuration", "best so far", "source-only baseline"),
           pch = c(21, NA, NA), lty = c(NA, 1, 2), lwd = c(NA, 2.4, 1.5),
           col = c(hpo_alpha(HPO$col_primary, 0.8), HPO$col_accent, HPO$col_source),
           pt.bg = c(hpo_alpha(HPO$col_primary, 0.25), NA, NA))
    title(main = "Search progress")
  }, width = 8, height = 5.2, data = progress_df,
  caption = "Validation RMSE of every screening configuration in evaluation order, with the running minimum. A curve that flattens early suggests the grid is large enough.")

  # per cell type comparison
  ct_compare <- merge(
    baseline_test$per_celltype[, c("cell_type", "mean_true", "rmse", "pearson", "ccc")],
    best_test$per_celltype[, c("cell_type", "rmse", "pearson", "ccc")],
    by = "cell_type", suffixes = c("_baseline", "_selected"))
  ct_compare <- ct_compare[order(-ct_compare$mean_true), , drop = FALSE]
  hpo_figure("11_celltype_comparison", function() {
    par(oma = c(0, 0, 2.2, 0))
    layout(matrix(1:2, nrow = 1))
    for (metric in c("rmse", "pearson")) {
      hpo_theme(mar = c(10.0, 4.6, 3.0, 1.0))
      m <- rbind(baseline = ct_compare[[paste0(metric, "_baseline")]],
                 selected = ct_compare[[paste0(metric, "_selected")]])
      colnames(m) <- ct_compare$cell_type
      bp <- barplot(m, beside = TRUE, las = 2, border = NA,
                    col = c(HPO$col_source, HPO$col_primary),
                    ylab = if (metric == "rmse") "Held-out RMSE" else "Held-out Pearson r",
                    cex.names = 0.72, ylim = c(min(0, min(m, na.rm = TRUE)) * 1.1,
                                               max(m, na.rm = TRUE) * 1.18))
      abline(h = 0, col = "grey40")
      legend("topright", bty = "n", cex = 0.78, fill = c(HPO$col_source, HPO$col_primary),
             border = NA, legend = c("source-only baseline", "selected configuration"))
      title(main = if (metric == "rmse") "Per-cell-type error" else "Per-cell-type correlation")
    }
    layout(1)
    mtext("cell types ordered by mean true abundance in the held-out target bulks",
          outer = TRUE, line = -1.4, cex = 0.8, col = "grey35")
  }, width = 12, height = 6.4, data = ct_compare,
  caption = "Held-out performance for each cell type, baseline versus selected configuration. Cell types are ordered by abundance so that gains on rare populations are visible on the right.")

  # predicted vs true scatter for the selected model
  hpo_figure("12_predicted_vs_true", function() {
    cts <- best_test$celltypes
    ncol_grid <- ceiling(sqrt(length(cts)))
    nrow_grid <- ceiling(length(cts) / ncol_grid)
    par(mfrow = c(nrow_grid, ncol_grid))
    P <- best_ens$prediction[split$test_samples, , drop = FALSE]
    Y <- ground_truth[split$test_samples, , drop = FALSE]
    B <- baseline_ens$prediction[split$test_samples, , drop = FALSE]
    for (ct in cts) {
      hpo_theme(mar = c(3.6, 3.8, 2.4, 0.8))
      lim <- range(c(Y[, ct], P[, ct], B[, ct]), finite = TRUE)
      plot(Y[, ct], B[, ct], xlim = lim, ylim = lim, pch = 16, cex = 0.35, axes = FALSE,
           col = hpo_alpha(HPO$col_source, 0.30), xlab = "true", ylab = "predicted")
      points(Y[, ct], P[, ct], pch = 16, cex = 0.35, col = hpo_alpha(HPO$col_primary, 0.40))
      axis(1, col = "grey40"); axis(2, col = "grey40")
      abline(0, 1, lty = 2, col = "grey45")
      r_sel <- best_test$per_celltype$pearson[best_test$per_celltype$cell_type == ct]
      r_base <- baseline_test$per_celltype$pearson[baseline_test$per_celltype$cell_type == ct]
      title(main = sprintf("%s\nr = %.3f (base %.3f)", ct, r_sel, r_base), cex.main = 0.82)
    }
    par(mfrow = c(1, 1))
  }, width = 11, height = 9,
  data = {
    P <- best_ens$prediction[split$test_samples, , drop = FALSE]
    Y <- ground_truth[split$test_samples, , drop = FALSE]
    data.frame(sample_id = rep(rownames(Y), ncol(Y)),
               cell_type = rep(colnames(Y), each = nrow(Y)),
               true = as.vector(Y), predicted_selected = as.vector(P),
               predicted_baseline = as.vector(baseline_ens$prediction[split$test_samples,
                                                                     colnames(Y), drop = FALSE]),
               stringsAsFactors = FALSE)
  },
  caption = "Predicted against true proportions on the held-out target bulks, one panel per cell type. Grey points are the source-only baseline, blue points the selected configuration.")

  # seed stability
  final_runs <- run_table[run_table$stage == final_stage & run_table$status == "ok", , drop = FALSE]
  if (nrow(final_runs) && length(unique(final_runs$seed)) > 1L) {
    hpo_figure("13_seed_stability", function() {
      hpo_theme(mar = c(7.5, 4.8, 3.0, 1.2))
      ids <- unique(final_runs$config_id)
      plot(NULL, xlim = c(0.5, length(ids) + 0.5),
           ylim = range(final_runs$val_rmse, finite = TRUE), axes = FALSE,
           xlab = "", ylab = "Validation RMSE")
      hpo_grid()
      axis(1, at = seq_along(ids), labels = ids, las = 2, col = "grey40", cex.axis = 0.75)
      axis(2, col = "grey40"); box(bty = "l", col = "grey40")
      for (i in seq_along(ids)) {
        v <- final_runs$val_rmse[final_runs$config_id == ids[[i]]]
        points(rep(i, length(v)), v, pch = 21, cex = 1.0,
               col = hpo_alpha(HPO$col_primary, 0.9), bg = hpo_alpha(HPO$col_primary, 0.35))
        segments(i - 0.22, mean(v), i + 0.22, mean(v), lwd = 2.4, col = HPO$col_accent)
      }
      abline(h = baseline_rmse_ref, lty = 2, col = HPO$col_source)
      title(main = sprintf("Final stage: spread over %d random seeds",
                           length(unique(final_runs$seed))))
    }, width = 8.5, height = 5.6,
    data = final_runs[, c("config_id", "seed", "val_rmse", "val_pearson",
                          "test_rmse", "test_pearson")],
    caption = "Run-to-run variability of the promoted configurations. A spread comparable to the gap between configurations means the ranking is seed-limited.")
  }

  # top configurations
  top_df <- head(final_summary[!final_summary$is_baseline, , drop = FALSE], 15)
  if (nrow(top_df) >= 2L) {
    hpo_figure("14_top_configurations", function() {
      hpo_theme(mar = c(4.4, 6.2, 3.0, 8.0))
      d <- top_df[rev(seq_len(nrow(top_df))), , drop = FALSE]
      y <- seq_len(nrow(d))
      xr <- range(c(d$val_rmse, d$test_rmse, baseline_rmse_ref), finite = TRUE)
      plot(NULL, xlim = xr, ylim = c(0.5, nrow(d) + 0.5), axes = FALSE,
           xlab = "RMSE (mean over cell types)", ylab = "")
      axis(1, col = "grey40")
      axis(2, at = y, labels = d$config_id, las = 1, col = "grey40", cex.axis = 0.75)
      segments(d$val_rmse, y, d$test_rmse, y, col = "grey75", lwd = 1.4)
      points(d$val_rmse, y, pch = 21, cex = 1.1, col = HPO$col_primary,
             bg = hpo_alpha(HPO$col_primary, 0.55))
      points(d$test_rmse, y, pch = 22, cex = 1.1, col = HPO$col_second,
             bg = hpo_alpha(HPO$col_second, 0.55))
      abline(v = baseline_rmse_ref, lty = 2, col = HPO$col_source)
      labels <- sprintf("lr %s | bs %s | %s | %s",
                        formatC(d$learning_rate, format = "g", digits = 2),
                        d$batch_size, d$preprocessing, d$architecture)
      text(par("usr")[2], y, labels, pos = 4, xpd = NA, cex = 0.62, col = "grey30")
      legend("topright", bty = "n", cex = 0.75, inset = c(0, -0.02),
             legend = c("validation", "held-out", "baseline"),
             pch = c(21, 22, NA), lty = c(NA, NA, 2),
             col = c(HPO$col_primary, HPO$col_second, HPO$col_source))
      title(main = "Best configurations of the final stage")
    }, width = 11, height = 6.4, data = top_df,
    caption = "Validation and held-out RMSE for the strongest configurations, annotated with their key settings.")
  }

  # loss curves for the selected configuration
  best_record <- Filter(function(r) identical(r$config_id, best_id) &&
                          identical(r$status, "ok") && !is.null(r$histories), records)
  if (length(best_record)) {
    hist_best <- best_record[[1]]$histories
    base_record <- Filter(function(r) identical(r$config_id, best_baseline_id) &&
                            identical(r$status, "ok") && !is.null(r$histories), records)
    hist_base <- if (length(base_record)) base_record[[1]]$histories else NULL
    steps <- seq_along(hist_best[[1]]) * HPO$history_thin
    panels <- c("total_loss", "nll_loss", "evidential_reg", "rec_loss",
                "basis_angle_loss", "rank_loss", "basis_gap", "a0_mean")
    panels <- panels[panels %in% names(hist_best)]
    hpo_figure("15_training_dynamics", function() {
      par(oma = c(0, 0, 2.2, 0), mfrow = c(2, ceiling(length(panels) / 2)))
      for (p in panels) {
        hpo_theme(mar = c(3.8, 4.2, 2.4, 0.8))
        y <- hist_best[[p]]
        yb <- if (!is.null(hist_base) && p %in% names(hist_base)) hist_base[[p]] else NULL
        ylim <- range(c(y, yb), finite = TRUE)
        plot(steps, y, type = "l", lwd = 1.6, col = HPO$col_primary, axes = FALSE,
             xlab = "training step", ylab = "", ylim = ylim)
        if (!is.null(yb)) lines(steps[seq_along(yb)], yb, lwd = 1.4,
                                col = hpo_alpha(HPO$col_source, 0.9), lty = 1)
        axis(1, col = "grey40"); axis(2, col = "grey40")
        wu <- best_config$warmup_steps
        if (p %in% c("rank_loss", "total_loss") && wu < max(steps))
          abline(v = wu, lty = 3, col = HPO$col_accent)
        title(main = p, cex.main = 0.9)
      }
      par(mfrow = c(1, 1))
      mtext("selected configuration (blue) vs source-only baseline (grey); dotted line = warm-up end",
            outer = TRUE, line = -1.4, cex = 0.8, col = "grey35")
    }, width = 12, height = 6.6,
    data = data.frame(step = steps, as.data.frame(hist_best[panels]), check.names = FALSE),
    caption = "Training dynamics of the selected configuration. Divergence, stalling, or a discontinuity at the end of warm-up are visible here.")
  }

  # ======================================================================== #
  #  Results object                                                          #
  # ======================================================================== #
  figure_index <- do.call(rbind, lapply(names(HPO$.figure_meta), function(n)
    data.frame(figure = n, caption = HPO$.figure_meta[[n]]$caption,
               files = paste(basename(HPO$.figure_meta[[n]]$files), collapse = "; "),
               stringsAsFactors = FALSE)))
  hpo_write_csv(figure_index, "figure_index.csv")
  hpo_save(list(figure_data = HPO$.figure_data, figure_meta = HPO$.figure_meta),
           file.path(HPO$plot_dir, sprintf("figures_%s.rds", HPO$run_version)))

  results <- list(
    created_at = Sys.time(), run_version = HPO$run_version,
    strategy = list(
      type = "balanced randomised grid over 8 hyperparameters, staged with multi-seed ensembling",
      n_screening_configs = HPO$n_configs, stage_steps = HPO$stage_steps,
      stage_keep = HPO$stage_keep, screening_seed = HPO$seed,
      final_seeds = HPO$final_seeds,
      selection_rule = "equal rank weight on lower RMSE and higher Pearson over the validation half of the target bulks",
      transductive_target_features = TRUE, heldout_labels_used_for_selection = FALSE),
    inputs = setup[c("train_bulk_file", "test_bulk_file", "celltypes",
                     "selection_celltypes", "prepared_meta")],
    settings = setup$settings, split = split, search_space = HPO$search_space,
    configurations = hpo_configurations(), run_table = run_table,
    run_details = records, stage_summaries = stage_summaries,
    final_ensemble_validation = ensemble_summary,
    factor_effects = factor_effects, importance = importance,
    interactions = list(learning_rate_batch_size = interaction_lr_bs,
                        preprocessing_architecture = interaction_pp_ar),
    baselines = baseline_fits, baseline_table = baseline_table,
    baseline = list(config_id = best_baseline_id, seeds = baseline_ens$seeds,
                    prediction = baseline_ens$prediction,
                    validation = baseline_validation, test = baseline_test),
    best = list(config_id = best_id, hyperparameters = best_config,
                train_args = best_train_args, seeds = best_ens$seeds,
                prediction = best_ens$prediction, validation = best_validation,
                test = best_test),
    comparison = comparison, per_celltype = per_ct,
    figures = HPO$.figure_meta, figure_data = HPO$.figure_data)
  hpo_save(results, HPO$result_file)

  # ---- console report -------------------------------------------------------
  cat("\n==================== BEST CONFIGURATION ====================\n")
  print(best_config, row.names = FALSE)
  cat("\nEnsembled over seeds:", paste(best_ens$seeds, collapse = ", "), "\n")
  cat("\n==================== SELECTED vs BASELINE ==================\n")
  print(comparison, row.names = FALSE, digits = 5)
  d_rmse <- comparison$test_rmse[2] - comparison$test_rmse[1]
  d_pear <- comparison$test_pearson[2] - comparison$test_pearson[1]
  cat(sprintf("\nHeld-out change: RMSE %+.6f (%+.1f%%), Pearson %+.6f\n",
              d_rmse, 100 * d_rmse / comparison$test_rmse[1], d_pear))
  cat(if (d_rmse < 0 && d_pear > 0)
        "Domain adaptation improves both held-out metrics. Adopt the selected parameters.\n"
      else if (d_rmse < 0 || d_pear > 0)
        "Mixed held-out result: one metric improves, one does not. Inspect figure 11 before adopting.\n"
      else
        "The selected configuration does not beat the source-only baseline. Keep the baseline or widen the grid.\n")
  cat("\nHyperparameter importance (eta^2 on validation RMSE):\n")
  print(importance[, c("label", "eta2_rmse", "eta2_pearson")], row.names = FALSE, digits = 3)
  cat("\nResults: ", HPO$result_file, "\nSnippet: ", snippet,
      "\nTables:  ", HPO$table_dir, "\nPlots:   ", HPO$plot_dir, "\n", sep = "")
  invisible(results)
}

# ============================================================================ #
#  Pipeline                                                                    #
# ============================================================================ #
hpo_once <- function(name, is_done, run, wait_for_result = TRUE, attempts = 3L) {
  for (attempt in seq_len(attempts)) {
    if (is_done()) return(TRUE)
    if (hpo_try_lock(name)) {
      on.exit(hpo_unlock(name), add = FALSE)
      if (!is_done()) run()
      if (!is_done()) stop(name, " finished without producing its completion marker")
      hpo_unlock(name); on.exit(); return(TRUE)
    }
    if (hpo_reclaim_if_stale(name, HPO$coordinator_stale_minutes)) next
    if (!wait_for_result) return(FALSE)
    hpo_log("waiting for %s (another worker is running it)", name)
    deadline <- Sys.time() + HPO$barrier_minutes * 60
    repeat {
      Sys.sleep(HPO$poll_seconds)
      if (is_done()) { hpo_log("done waiting for %s", name); return(TRUE) }
      if (!dir.exists(hpo_lock_path(name))) {
        hpo_log("%s: owner exited without output, retrying (%d/%d)", name, attempt, attempts); break
      }
      if (hpo_reclaim_if_stale(name, HPO$coordinator_stale_minutes)) {
        hpo_log("%s: reclaimed dead owner, retrying (%d/%d)", name, attempt, attempts); break
      }
      if (Sys.time() > deadline) {
        hpo_log("TIMEOUT after %.0f min waiting for %s", HPO$barrier_minutes, name); return(FALSE)
      }
    }
  }
  is_done()
}

hpo_pipeline <- function() {
  hpo_make_dirs()
  hpo_log("pipeline start | job %s | %d stage(s) | %d configurations + %d baselines",
          HPO$job_id, HPO$n_stages, HPO$n_configs, length(hpo_baseline_ids()))
  if (!hpo_once("prepare", hpo_prepare_done, hpo_step_prepare))
    stop("Preparation did not finish within the barrier timeout")
  for (stage in seq_len(HPO$n_stages)) {
    promoted_file <- hpo_promoted_file(stage)
    if (file.exists(promoted_file) && !HPO$force) {
      hpo_log("stage %d: selection already recorded, skipping", stage); next
    }
    manifest <- hpo_manifest(stage)
    hpo_step_stage(stage)
    if (!hpo_wait_until(function() hpo_stage_complete(manifest),
                        sprintf("stage %d to finish (%d jobs)", stage, nrow(manifest))))
      hpo_log("stage %d: proceeding with %d/%d runs after timeout", stage,
              hpo_stage_progress(manifest), nrow(manifest))
    hpo_once(sprintf("select%02d", stage), function() file.exists(promoted_file),
             function() hpo_step_select(stage))
    if (!file.exists(promoted_file))
      stop("Stage ", stage, " selection did not produce ", promoted_file)
  }
  hpo_once("analyze", function() file.exists(HPO$result_file), hpo_step_analyze,
           wait_for_result = FALSE)
  hpo_log("pipeline finished")
  invisible(TRUE)
}

hpo_status <- function() {
  cat("run:     ", HPO$run_version, "\n", sep = "")
  cat("output:  ", HPO$output_dir, "\n", sep = "")
  cat("prepare: ", if (hpo_prepare_done()) "done" else "pending", "\n", sep = "")
  for (stage in seq_len(HPO$n_stages)) {
    promoted <- file.exists(hpo_promoted_file(stage))
    manifest <- tryCatch(hpo_manifest(stage), error = function(e) NULL)
    if (is.null(manifest)) { cat(sprintf("stage %d: waiting for the previous stage\n", stage)); next }
    cat(sprintf("stage %d: %d/%d runs | %d steps | selection %s\n", stage,
                hpo_stage_progress(manifest), nrow(manifest), HPO$stage_steps[[stage]],
                if (promoted) "done" else "pending"))
  }
  cat("analyze: ", if (file.exists(HPO$result_file)) "done" else "pending", "\n", sep = "")
  locks <- list.dirs(HPO$lock_dir, recursive = FALSE)
  if (length(locks)) {
    cat("active locks:\n")
    for (l in locks) cat(sprintf("  %-45s %.0f min\n", basename(l),
                                 hpo_lock_age_minutes(basename(l))))
  }
  runs <- hpo_read_runs()
  if (length(runs)) {
    tb <- hpo_run_table(runs)
    failed <- tb[tb$status != "ok", , drop = FALSE]
    if (nrow(failed)) cat(sprintf("failed runs: %d\n", nrow(failed)))
  }
  invisible(TRUE)
}

if (sys.nframe() == 0L) {
  args <- commandArgs(trailingOnly = TRUE)
  command <- if (length(args)) args[[1]] else "pipeline"
  switch(command,
    pipeline = hpo_pipeline(),
    prepare  = { hpo_make_dirs(); hpo_step_prepare() },
    stage    = { hpo_make_dirs(); hpo_step_stage(as.integer(args[[2]])) },
    select   = { hpo_make_dirs(); hpo_step_select(as.integer(args[[2]])) },
    analyze  = { hpo_make_dirs(); hpo_step_analyze() },
    status   = hpo_status(),
    configs  = print(hpo_configurations(), row.names = FALSE),
    `reset-locks` = {
      locks <- list.dirs(HPO$lock_dir, recursive = FALSE)
      unlink(locks, recursive = TRUE, force = TRUE)
      cat("removed", length(locks), "lock(s)\n")
    },
    stop("Unknown command: ", command,
         "\nuse one of: pipeline, prepare, stage <n>, select <n>, analyze, status, configs, reset-locks"))
}