rm(list = ls())

options(warn = 1)

hpo_chr <- function(name, default) {
    value <- Sys.getenv(name, unset = "")
    if (nzchar(value)) 
        value
    else default
}

hpo_int <- function(name, default) as.integer(hpo_chr(name, as.character(default)))

hpo_num <- function(name, default) as.numeric(hpo_chr(name, as.character(default)))

hpo_parts <- function(name) {
    value <- Sys.getenv(name, unset = "")
    if (!nzchar(value)) 
        return(NULL)
    trimws(strsplit(value, ",", fixed = TRUE)[[1]])
}

hpo_int_vec <- function(name, default) {
    parts <- hpo_parts(name)
    if (is.null(parts)) 
        as.integer(default)
    else as.integer(parts)
}

hpo_chr_vec <- function(name, default = character()) {
    parts <- hpo_parts(name)
    if (is.null(parts)) 
        default
    else parts
}

HPO <- new.env(parent = emptyenv())

HPO$project_dir <- hpo_chr("QUASAR_PROJECT_DIR", "/mnt/ceph-hdd/cold/nhr_ni_starter_26854/bulk_deconvolution")

HPO$workflow_dir <- hpo_chr("QUASAR_WORKFLOW_R", file.path(HPO$project_dir, "code/quasar_method/quasar_workflow/R"))

HPO$method_file <- hpo_chr("QUASAR_METHOD_FILE", file.path(HPO$project_dir, "code/quasar_method/quasar_workflow/data-raw/try_new_methods/1908_contr_dualmix.R"))

HPO$bulk_dir <- hpo_chr("QUASAR_BULK_DIR", file.path(HPO$project_dir, "data/data_derived/real_bulk/bulk"))

HPO$single_cell_file <- hpo_chr("QUASAR_SINGLE_CELL_FILE", file.path(HPO$project_dir, "data/data_derived/real_bulk/pbmc6k_8k_10k_combined_processed.rds"))

HPO$output_dir <- hpo_chr("QUASAR_SEARCH_OUTPUT", "/mnt/ceph-hdd/cold/nhr_ni_starter_26854/bulk_deconvolution/proportion_decon_benchmark/hyperparameter_search/output")

HPO$run_version <- hpo_chr("QUASAR_RUN_VERSION", "quasar5000_v1")

HPO$cache_dir <- file.path(HPO$output_dir, "cache")

HPO$run_dir <- file.path(HPO$output_dir, "runs", HPO$run_version)

HPO$state_dir <- file.path(HPO$output_dir, "state", HPO$run_version)

HPO$lock_dir <- file.path(HPO$output_dir, "locks", HPO$run_version)

HPO$table_dir <- file.path(HPO$output_dir, "tables", HPO$run_version)

HPO$plot_dir <- file.path(HPO$output_dir, "plots", HPO$run_version)

HPO$prepared_file <- file.path(HPO$cache_dir, paste0("prepared_data_", HPO$run_version, ".rds"))

HPO$setup_file <- file.path(HPO$cache_dir, paste0("setup_", HPO$run_version, ".rds"))

HPO$result_file <- file.path(HPO$output_dir, paste0("quasar_hyperparameter_search_results_", HPO$run_version, ".rds"))

HPO$bulk_index <- hpo_int("QUASAR_BULK_INDEX", 3L)

HPO$celltype_column <- hpo_chr("QUASAR_CELLTYPE_COLUMN", "celltype")

HPO$excluded_celltype <- hpo_chr("QUASAR_EXCLUDED_CELLTYPE", "Dendritics")

HPO$n_pseudobulks <- hpo_int("QUASAR_N_PSEUDOBULKS", 1000L)

HPO$cells_per_bulk <- hpo_int("QUASAR_CELLS_PER_BULK", 500L)

HPO$top_perc <- hpo_num("QUASAR_TOP_PERC", 0.9)

HPO$normalization <- hpo_chr("QUASAR_MATRIX_NORMALIZATION", "cpm")

HPO$norm_per_batch <- hpo_chr("QUASAR_BATCH_NORMALIZATION", "log1p-minmax")

HPO$validation_frac <- hpo_num("QUASAR_VALIDATION_FRACTION", 0.5)

HPO$selection_celltypes_override <- hpo_chr_vec("QUASAR_SELECTION_CELLTYPES")

HPO$seed <- hpo_int("QUASAR_SEARCH_SEED", 123L)

HPO$n_configs <- max(3L, hpo_int("QUASAR_SEARCH_CONFIGS", 24L))

HPO$stage_steps <- hpo_int_vec("QUASAR_STAGE_STEPS", 5000L)

HPO$stage_keep <- hpo_int_vec("QUASAR_STAGE_KEEP", 1L)

HPO$final_seeds <- unique(hpo_int_vec("QUASAR_FINAL_SEEDS", c(HPO$seed, HPO$seed + 1000L)))

HPO$n_stages <- length(HPO$stage_steps)

if (length(HPO$stage_steps) != 1L || HPO$stage_steps[[1]] != 5000L || length(HPO$stage_keep) != 1L || 
    HPO$stage_keep[[1]] != 1L) {
    stop("This search requires QUASAR_STAGE_STEPS=5000 and QUASAR_STAGE_KEEP=1")
}

HPO$batch_size <- hpo_int("QUASAR_BATCH_SIZE", 64L)

HPO$learning_rate <- hpo_num("QUASAR_LEARNING_RATE", 1e-04)

HPO$shuffle_buffer <- hpo_int("QUASAR_SHUFFLE_BUFFER", 1000L)

HPO$reg_lambda <- hpo_num("QUASAR_REG_LAMBDA", 1.5)

HPO$basis_dim <- hpo_int("QUASAR_BASIS_DIM", 30L)

HPO$basis_attention_dim <- hpo_int("QUASAR_BASIS_ATTENTION_DIM", 64L)

HPO$balance_every <- hpo_int("QUASAR_BALANCE_EVERY", 25L)

HPO$balance_ema <- hpo_num("QUASAR_BALANCE_EMA", 0.8)

HPO$torch_threads <- max(1L, hpo_int("QUASAR_TORCH_THREADS", 4L))

HPO$train_verbose <- hpo_chr("QUASAR_TRAIN_VERBOSE", "1") != "0"

HPO$log_every <- max(1L, hpo_int("QUASAR_LOG_EVERY", 250L))

HPO$architectures <- list(m512 = list(c(512, 256, 128), c(0, 0, 0)))

HPO$worker_id <- hpo_int("SLURM_ARRAY_TASK_ID", 1L)

HPO$job_id <- hpo_chr("SLURM_ARRAY_JOB_ID", hpo_chr("SLURM_JOB_ID", "local"))

HPO$barrier_minutes <- hpo_num("QUASAR_BARRIER_MINUTES", 360)

HPO$stale_minutes <- hpo_num("QUASAR_STALE_MINUTES", 240)

HPO$coordinator_stale_minutes <- hpo_num("QUASAR_COORDINATOR_STALE_MINUTES", 10)

HPO$poll_seconds <- hpo_num("QUASAR_POLL_SECONDS", 20)

HPO$force <- hpo_chr("QUASAR_FORCE", "0") != "0"

HPO$parameter_names <- c("da_strength", "max_da_grad_ratio", "warmup_fraction", "bridge_ramp_fraction", 
    "tau_basis", "tau_rank", "direct_multiplier", "rank_multiplier", "bridge_multiplier")

HPO$metric_names <- c("rmse_all", "pearson_all", "rmse_selection", "pearson_selection")

hpo_log <- function(fmt, ...) {
    cat(sprintf("[%s w%02d] %s\n", format(Sys.time(), "%H:%M:%S"), HPO$worker_id, sprintf(fmt, ...)))
    flush(stdout())
}

hpo_make_dirs <- function() {
    for (d in c(HPO$output_dir, HPO$cache_dir, HPO$run_dir, HPO$state_dir, HPO$lock_dir, HPO$table_dir, 
        HPO$plot_dir)) {
        dir.create(d, recursive = TRUE, showWarnings = FALSE)
    }
    invisible(TRUE)
}

hpo_load_workflow <- function() {
    if (isTRUE(HPO$.workflow_loaded)) 
        return(invisible(TRUE))
    suppressPackageStartupMessages({
        library(torch)
        library(Seurat)
        library(SingleCellExperiment)
    })
    files <- list.files(HPO$workflow_dir, pattern = "[.]R$", full.names = TRUE)
    if (!length(files)) 
        stop("No QUASAR workflow R files found in ", HPO$workflow_dir)
    invisible(lapply(files, function(f) sys.source(f, envir = globalenv())))
    if (!file.exists(HPO$method_file)) 
        stop("Method file not found: ", HPO$method_file)
    sys.source(HPO$method_file, envir = globalenv())
    required <- c("quasar_perform_deconv", "quasar_build_pb", "quasar_sim_bulk", "normalize_bulks", "validate_and_extract_sc_data", 
        "quasar_prop_metrics")
    missing <- required[!vapply(required, exists, logical(1), mode = "function")]
    if (length(missing)) 
        stop("Missing required functions: ", paste(missing, collapse = ", "))
    HPO$.workflow_loaded <- TRUE
    invisible(TRUE)
}

hpo_bulk_file <- function() {
    files <- sort(list.files(HPO$bulk_dir, pattern = "[.]rds$", full.names = TRUE, ignore.case = TRUE))
    if (!length(files) || HPO$bulk_index < 1L || HPO$bulk_index > length(files)) {
        stop("Invalid bulk dataset index ", HPO$bulk_index, " for ", length(files), " files in ", HPO$bulk_dir)
    }
    files[[HPO$bulk_index]]
}

hpo_save <- function(object, path) {
    tmp <- sprintf("%s.tmp%d", path, Sys.getpid())
    saveRDS(object, tmp, compress = FALSE)
    if (!file.rename(tmp, path)) {
        unlink(tmp)
        stop("Could not move ", tmp, " into place")
    }
    invisible(path)
}

hpo_lock_path <- function(name) file.path(HPO$lock_dir, name)

hpo_try_lock <- function(name) {
    path <- hpo_lock_path(name)
    created <- suppressWarnings(dir.create(path, recursive = TRUE))
    if (created) {
        writeLines(c(sprintf("worker=%d", HPO$worker_id), sprintf("job=%s", HPO$job_id), sprintf("host=%s", 
            Sys.info()[["nodename"]]), sprintf("pid=%d", Sys.getpid()), format(Sys.time())), file.path(path, 
            "owner"))
    }
    created
}

hpo_unlock <- function(name) unlink(hpo_lock_path(name), recursive = TRUE, force = TRUE)

hpo_lock_age_minutes <- function(name) {
    info <- file.info(hpo_lock_path(name))
    if (is.na(info$mtime[1])) 
        return(NA_real_)
    as.numeric(difftime(Sys.time(), info$mtime[1], units = "mins"))
}

hpo_reclaim_if_stale <- function(name, stale_minutes = HPO$stale_minutes) {
    age <- hpo_lock_age_minutes(name)
    if (!is.na(age) && age > stale_minutes) {
        hpo_log("reclaiming stale lock %s (%.0f min old)", name, age)
        hpo_unlock(name)
        return(TRUE)
    }
    FALSE
}

hpo_wait_until <- function(condition, what, timeout_minutes = HPO$barrier_minutes) {
    if (isTRUE(condition())) 
        return(TRUE)
    hpo_log("waiting for %s", what)
    deadline <- Sys.time() + timeout_minutes * 60
    repeat {
        Sys.sleep(HPO$poll_seconds)
        if (isTRUE(condition())) {
            hpo_log("done waiting for %s", what)
            return(TRUE)
        }
        if (Sys.time() > deadline) {
            hpo_log("TIMEOUT after %.0f min waiting for %s", timeout_minutes, what)
            return(FALSE)
        }
    }
}

hpo_latin_hypercube <- function(n, dimensions, seed) {
    if (n < 1L) 
        return(matrix(numeric(), 0, dimensions))
    set.seed(seed)
    out <- matrix(0, n, dimensions)
    for (j in seq_len(dimensions)) out[, j] <- (sample.int(n) - runif(n))/n
    out
}

hpo_log_scale <- function(u, lower, upper) exp(log(lower) + u * log(upper/lower))

hpo_configurations <- function() {
    if (!is.null(HPO$.configurations)) 
        return(HPO$.configurations)
    fixed <- data.frame(da_strength = c(0.05, 0.05, 0.05), max_da_grad_ratio = c(0.005, 0.005, 0.005), 
        warmup_fraction = c(0.6, 0.7, 0.6), bridge_ramp_fraction = c(0.4, 0.3, 0.4), tau_basis = c(1, 
            1, 1), tau_rank = c(1, 1, 1), direct_multiplier = c(1, 1, 0.5), rank_multiplier = c(1, 0, 
            0.25), bridge_multiplier = c(1, 1, 2))
    u <- hpo_latin_hypercube(HPO$n_configs - nrow(fixed), 9L, HPO$seed + 1L)
    random <- if (nrow(u)) 
        data.frame(da_strength = hpo_log_scale(u[, 1], 0.005, 0.2), max_da_grad_ratio = hpo_log_scale(u[, 
            2], 0.001, 0.03), warmup_fraction = 0.4 + 0.4 * u[, 3], bridge_ramp_fraction = 0.1 + 0.45 * 
            u[, 4], tau_basis = hpo_log_scale(u[, 5], 0.4, 2), tau_rank = hpo_log_scale(u[, 6], 0.4, 
            2), direct_multiplier = hpo_log_scale(u[, 7], 0.2, 2), rank_multiplier = hpo_log_scale(u[, 
            8], 0.1, 2), bridge_multiplier = hpo_log_scale(u[, 9], 0.2, 3))
    else fixed[0, ]
    configurations <- rbind(fixed, random)
    configurations$config_id <- sprintf("q%03d", seq_len(nrow(configurations)))
    configurations$is_baseline <- FALSE
    baseline <- configurations[1, , drop = FALSE]
    baseline[, HPO$parameter_names] <- NA_real_
    baseline$config_id <- "base"
    baseline$is_baseline <- TRUE
    configurations <- rbind(baseline, configurations)
    configurations <- configurations[, c("config_id", "is_baseline", HPO$parameter_names)]
    rownames(configurations) <- NULL
    HPO$.configurations <- configurations
    configurations
}

hpo_config <- function(config_id) {
    configurations <- hpo_configurations()
    row <- configurations[configurations$config_id == config_id, , drop = FALSE]
    if (!nrow(row)) 
        stop("Unknown configuration id: ", config_id)
    row
}

hpo_expand_parameters <- function(config, n_steps) {
    n_steps <- as.integer(n_steps)
    if (isTRUE(config$is_baseline)) {
        return(list(warmup_steps = n_steps, bridge_ramp_steps = 1L, tau_basis = NA_real_, tau_rank = NA_real_, 
            lambda_rec = 0, lambda_direct = 0, lambda_bridge = 0, lambda_mix_rec = 0, lambda_rank = 0, 
            max_da_grad_ratio = 0))
    }
    list(warmup_steps = min(n_steps - 1L, max(0L, as.integer(round(config$warmup_fraction * n_steps)))), 
        bridge_ramp_steps = max(1L, as.integer(round(config$bridge_ramp_fraction * n_steps))), tau_basis = config$tau_basis, 
        tau_rank = config$tau_rank, lambda_rec = 0.1 * config$da_strength, lambda_direct = config$da_strength * 
            config$direct_multiplier, lambda_bridge = 0.25 * config$da_strength * config$bridge_multiplier, 
        lambda_mix_rec = 0.025 * config$da_strength * config$bridge_multiplier, lambda_rank = config$da_strength * 
            config$rank_multiplier, max_da_grad_ratio = config$max_da_grad_ratio)
}

hpo_train_args <- function(config, n_steps) {
    expanded <- hpo_expand_parameters(config, n_steps)
    if (isTRUE(config$is_baseline)) {
        return(list(batch_size = HPO$batch_size, warmup_steps = expanded$warmup_steps, shuffle_buffer = HPO$shuffle_buffer, 
            lr = HPO$learning_rate, basis_dim = HPO$basis_dim, basis_attention_dim = HPO$basis_attention_dim, 
            lambda_rec = 0, lambda_direct = 0, lambda_bridge = 0, lambda_mix_rec = 0, lambda_rank = 0, 
            max_da_grad_ratio = 0, normalization_per_batch = HPO$norm_per_batch, log_every = min(as.integer(n_steps), 
                HPO$log_every)))
    }
    list(batch_size = HPO$batch_size, warmup_steps = expanded$warmup_steps, shuffle_buffer = HPO$shuffle_buffer, 
        lr = HPO$learning_rate, mix_lambda_range = c(0.7, 0.9), basis_dim = HPO$basis_dim, basis_attention_dim = HPO$basis_attention_dim, 
        basis_ridge = 1, tau_basis = expanded$tau_basis, tau_rank = expanded$tau_rank, lambda_rec = expanded$lambda_rec, 
        lambda_direct = expanded$lambda_direct, lambda_bridge = expanded$lambda_bridge, lambda_mix_rec = expanded$lambda_mix_rec, 
        lambda_rank = expanded$lambda_rank, bridge_ramp_steps = expanded$bridge_ramp_steps, max_da_grad_ratio = expanded$max_da_grad_ratio, 
        balance_every = HPO$balance_every, balance_ema = HPO$balance_ema, reg_anneal_fraction = 0.125, 
        normalization_per_batch = HPO$norm_per_batch, norm_log_base = "e", corr_weight = 0, evidence_shift = 1, 
        log_every = min(as.integer(n_steps), HPO$log_every))
}

hpo_stage_seeds <- function(stage) {
    if (as.integer(stage) == HPO$n_stages) 
        HPO$final_seeds
    else HPO$seed
}

hpo_promoted_file <- function(stage) {
    file.path(HPO$state_dir, sprintf("stage%02d_promoted.txt", as.integer(stage)))
}

hpo_promoted <- function(stage) {
    stage <- as.integer(stage)
    if (stage <= 1L) 
        return(hpo_configurations()$config_id)
    path <- hpo_promoted_file(stage - 1L)
    if (!file.exists(path)) 
        stop("Missing promotion list: ", path)
    ids <- trimws(readLines(path, warn = FALSE))
    ids[nzchar(ids)]
}

hpo_manifest <- function(stage) {
    stage <- as.integer(stage)
    grid <- expand.grid(seed = hpo_stage_seeds(stage), config_id = hpo_promoted(stage), stringsAsFactors = FALSE)
    data.frame(config_id = grid$config_id, seed = as.integer(grid$seed), stage = stage, n_steps = as.integer(HPO$stage_steps[[stage]]), 
        stringsAsFactors = FALSE)
}

hpo_run_key <- function(stage, config_id, seed) {
    sprintf("stage%02d_%s_seed%d", as.integer(stage), config_id, as.integer(seed))
}

hpo_run_file <- function(stage, config_id, seed) {
    file.path(HPO$run_dir, paste0(hpo_run_key(stage, config_id, seed), ".rds"))
}

hpo_run_success <- function(path) {
    if (!file.exists(path)) 
        return(FALSE)
    record <- tryCatch(readRDS(path), error = function(e) NULL)
    !is.null(record) && identical(record$status, "ok") && identical(record$run_version, HPO$run_version) && 
        identical(as.integer(record$n_steps), 5000L)
}

hpo_read_runs <- function(stage = NULL) {
    pattern <- if (is.null(stage)) 
        "^stage[0-9]+_.*[.]rds$"
    else sprintf("^stage%02d_.*[.]rds$", as.integer(stage))
    files <- sort(list.files(HPO$run_dir, pattern = pattern, full.names = TRUE))
    records <- lapply(files, function(f) tryCatch(readRDS(f), error = function(e) NULL))
    names(records) <- tools::file_path_sans_ext(basename(files))
    Filter(Negate(is.null), records)
}

hpo_finite_mean <- function(x) if (any(is.finite(x))) mean(x[is.finite(x)]) else NA_real_

hpo_evaluate <- function(prediction, indices, truth, selection) {
    prediction <- as.matrix(prediction)
    common <- intersect(colnames(prediction), colnames(truth))
    if (length(common) < 2L) 
        stop("Fewer than two common cell types in prediction and truth")
    samples <- rownames(prediction)[indices]
    metrics <- quasar_prop_metrics(estimated_proportions = prediction[samples, common, drop = FALSE], 
        ground_truth_proportions = truth[samples, common, drop = FALSE])
    rmse <- metrics$cell_type_rmse
    pearson <- metrics$pearson_celltype_cor
    selected <- intersect(selection, intersect(names(rmse), names(pearson)))
    list(summary = c(rmse_all = hpo_finite_mean(rmse), pearson_all = hpo_finite_mean(pearson), rmse_selection = hpo_finite_mean(rmse[selected]), 
        pearson_selection = hpo_finite_mean(pearson[selected])), rmse = rmse, pearson = pearson, celltypes = common, 
        selection_celltypes = selected)
}

hpo_run_table <- function(records) {
    if (!length(records)) 
        return(data.frame())
    rows <- lapply(records, function(r) {
        ok <- identical(r$status, "ok")
        v <- if (ok) 
            r$validation$summary
        else setNames(rep(NA_real_, 4), HPO$metric_names)
        t <- if (ok && !is.null(r$test)) 
            r$test$summary
        else setNames(rep(NA_real_, 4), HPO$metric_names)
        data.frame(config_id = r$config_id, is_baseline = isTRUE(r$is_baseline), stage = r$stage, n_steps = r$n_steps, 
            seed = r$seed, status = r$status, error = if (is.null(r$error)) 
                ""
            else r$error, elapsed_seconds = if (ok) 
                r$elapsed_seconds
            else NA_real_, rmse_all = unname(v[["rmse_all"]]), pearson_all = unname(v[["pearson_all"]]), 
            rmse_selection = unname(v[["rmse_selection"]]), pearson_selection = unname(v[["pearson_selection"]]), 
            test_rmse_selection = unname(t[["rmse_selection"]]), test_pearson_selection = unname(t[["pearson_selection"]]), 
            stringsAsFactors = FALSE)
    })
    out <- do.call(rbind, rows)
    rownames(out) <- NULL
    out
}

hpo_summarise_stage <- function(run_table) {
    ok <- run_table[run_table$status == "ok" & is.finite(run_table$rmse_selection) & is.finite(run_table$pearson_selection), 
        , drop = FALSE]
    if (!nrow(ok)) 
        stop("Every configuration failed in this stage")
    summary <- do.call(rbind, lapply(unique(ok$config_id), function(id) {
        rows <- ok[ok$config_id == id, , drop = FALSE]
        data.frame(config_id = id, is_baseline = rows$is_baseline[[1]], n_repeats = nrow(rows), rmse_all = mean(rows$rmse_all), 
            pearson_all = mean(rows$pearson_all), rmse_selection = mean(rows$rmse_selection), pearson_selection = mean(rows$pearson_selection), 
            test_rmse_selection = mean(rows$test_rmse_selection), test_pearson_selection = mean(rows$test_pearson_selection), 
            elapsed_seconds = sum(rows$elapsed_seconds), stringsAsFactors = FALSE)
    }))
    candidates <- !summary$is_baseline
    summary$selection_score <- NA_real_
    if (any(candidates)) {
        sub <- summary[candidates, , drop = FALSE]
        summary$selection_score[candidates] <- (rank(sub$rmse_selection, ties.method = "average") + rank(-sub$pearson_selection, 
            ties.method = "average"))/(2 * nrow(sub))
    }
    summary <- merge(summary, hpo_configurations()[, c("config_id", HPO$parameter_names)], by = "config_id", 
        sort = FALSE)
    summary[order(summary$is_baseline, summary$selection_score, summary$rmse_selection, -summary$pearson_selection), 
        , drop = FALSE]
}

hpo_prepare_done <- function() file.exists(HPO$prepared_file) && file.exists(HPO$setup_file)

hpo_make_split <- function(y, fraction, seed) {
    n <- nrow(y)
    if (n < 6L) 
        stop("At least six target samples are required for validation and testing")
    fraction <- min(max(fraction, 0.2), 0.8)
    dominant <- max.col(y, ties.method = "first")
    dominant_mass <- apply(y, 1, max)
    cuts <- unique(as.numeric(quantile(dominant_mass, probs = seq(0, 1, length.out = 4), na.rm = TRUE)))
    mass_bin <- if (length(cuts) > 1L) 
        cut(dominant_mass, breaks = cuts, include.lowest = TRUE, labels = FALSE)
    else rep(1L, n)
    strata <- interaction(dominant, mass_bin, drop = TRUE)
    target_n <- min(n - 3L, max(3L, round(n * fraction)))
    set.seed(seed)
    validation <- integer()
    for (level in levels(strata)) {
        members <- which(strata == level)
        take <- if (length(members) == 1L) 
            0L
        else min(length(members) - 1L, max(1L, round(length(members) * fraction)))
        if (take > 0L) 
            validation <- c(validation, sample(members, take))
    }
    validation <- sort(unique(validation))
    if (length(validation) < target_n) {
        validation <- sort(c(validation, sample(setdiff(seq_len(n), validation), target_n - length(validation))))
    }
    if (length(validation) > target_n) 
        validation <- sort(sample(validation, target_n))
    test <- setdiff(seq_len(n), validation)
    list(validation = validation, test = test, validation_samples = rownames(y)[validation], test_samples = rownames(y)[test], 
        strata = strata)
}

hpo_step_prepare <- function() {
    if (hpo_prepare_done() && !HPO$force) {
        hpo_log("prepare: already done, skipping")
        return(invisible(TRUE))
    }
    hpo_load_workflow()
    bulk_file <- hpo_bulk_file()
    hpo_log("prepare: bulk = %s", basename(bulk_file))
    bulk <- readRDS(bulk_file)
    sc_d <- readRDS(HPO$single_cell_file)
    if (inherits(sc_d, "Seurat") && nzchar(HPO$excluded_celltype)) {
        metadata <- sc_d[[]]
        if (!HPO$celltype_column %in% colnames(metadata)) {
            stop("Cell-type column '", HPO$celltype_column, "' missing from the Seurat metadata")
        }
        keep <- rownames(metadata)[!is.na(metadata[[HPO$celltype_column]]) & as.character(metadata[[HPO$celltype_column]]) != 
            HPO$excluded_celltype]
        sc_d <- subset(sc_d, cells = keep)
        sc_d[[HPO$celltype_column]] <- droplevels(sc_d[[HPO$celltype_column]][, 1])
        hpo_log("prepare: excluded %s, %d cells kept", HPO$excluded_celltype, length(keep))
    }
    target_expression <- as.matrix(bulk$bulk_expression_profiles)
    ground_truth <- as.matrix(bulk$ground_truth_proportions)
    if (nrow(ground_truth) != ncol(target_expression) && ncol(ground_truth) == ncol(target_expression)) {
        ground_truth <- t(ground_truth)
    }
    if (nrow(ground_truth) != ncol(target_expression)) 
        stop("Ground-truth and target sample counts differ")
    if (is.null(colnames(target_expression))) {
        colnames(target_expression) <- paste0("target_", seq_len(ncol(target_expression)))
    }
    if (!is.null(rownames(ground_truth)) && setequal(rownames(ground_truth), colnames(target_expression))) {
        ground_truth <- ground_truth[colnames(target_expression), , drop = FALSE]
    }
    if (is.null(rownames(ground_truth))) 
        rownames(ground_truth) <- colnames(target_expression)
    cache_label <- gsub("[^A-Za-z0-9]+", "_", paste0(tools::file_path_sans_ext(basename(HPO$single_cell_file)), 
        "_", HPO$excluded_celltype))
    pseudobulk_file <- file.path(HPO$cache_dir, sprintf("pseudobulk_reference_%s_n%d_c%d_s%d.rds", cache_label, 
        HPO$n_pseudobulks, HPO$cells_per_bulk, HPO$seed))
    if (inherits(sc_d, "list") && all(c("bulk_expression_profiles", "ground_truth_proportions") %in% 
        names(sc_d))) {
        hpo_log("prepare: single-cell input is already a pseudobulk reference")
        pseudobulk_reference <- sc_d
    }
    else if (file.exists(pseudobulk_file)) {
        hpo_log("prepare: reusing %s", basename(pseudobulk_file))
        pseudobulk_reference <- readRDS(pseudobulk_file)
    }
    else {
        hpo_log("prepare: simulating %d pseudobulks of %d cells", HPO$n_pseudobulks, HPO$cells_per_bulk)
        extracted <- validate_and_extract_sc_data(sc_d)
        sim_args <- list(extracted$expression, extracted$metadata, n_bulk_samples = HPO$n_pseudobulks, 
            cells_per_bulk = HPO$cells_per_bulk, cell_type_column = HPO$celltype_column, verbose = TRUE)
        seed_arg <- intersect(c("seed", "seet"), names(formals(quasar_sim_bulk)))
        if (length(seed_arg)) 
            sim_args[[seed_arg[[1]]]] <- HPO$seed
        else warning("quasar_sim_bulk has no seed argument; the pseudobulk reference is not reproducible")
        pseudobulk_reference <- do.call(quasar_sim_bulk, sim_args)
        hpo_save(pseudobulk_reference, pseudobulk_file)
    }
    hpo_log("prepare: building features and normalising")
    prep <- quasar_build_pb(target_expression, pseudobulk_reference, HPO$celltype_column, NULL, 0, HPO$top_perc, 
        TRUE)
    norm_out <- normalize_bulks(prep$pb$bulk_expression_profiles, prep$bulk_e, 0, HPO$top_perc, HPO$normalization, 
        NULL)
    prepared_pb <- prep$pb
    prepared_pb$bulk_expression_profiles <- norm_out$pseudobulk_norm
    prepared_target <- norm_out$target_norm
    if (!setequal(rownames(ground_truth), colnames(prepared_target))) {
        stop("Prepared target samples do not match the ground truth")
    }
    ground_truth <- ground_truth[colnames(prepared_target), , drop = FALSE]
    split <- hpo_make_split(ground_truth, HPO$validation_frac, HPO$seed + 9000L)
    selection_celltypes <- HPO$selection_celltypes_override
    if (!length(selection_celltypes)) {
        selection_celltypes <- setdiff(intersect(colnames(ground_truth), colnames(prepared_pb$ground_truth_proportions)), 
            c("Unknown", HPO$excluded_celltype))
    }
    if (!length(selection_celltypes)) {
        selection_celltypes <- intersect(colnames(ground_truth), colnames(prepared_pb$ground_truth_proportions))
    }
    hpo_log("prepare: %d genes x %d targets | %d validation / %d test | cell types: %s", nrow(prepared_target), 
        ncol(prepared_target), length(split$validation), length(split$test), paste(selection_celltypes, 
            collapse = ", "))
    setup <- list(created_at = Sys.time(), bulk_file = bulk_file, single_cell_file = HPO$single_cell_file, 
        method_file = HPO$method_file, ground_truth = ground_truth, split = split, selection_celltypes = selection_celltypes, 
        configurations = hpo_configurations(), stage_steps = HPO$stage_steps, stage_keep = HPO$stage_keep, 
        final_seeds = HPO$final_seeds, target_samples = colnames(prepared_target), n_genes = nrow(prepared_target), 
        settings = as.list(HPO)[setdiff(ls(HPO), c(".configurations", ".workflow_loaded", ".prepared"))])
    hpo_save(list(prepared_target = prepared_target, prepared_pb = prepared_pb), HPO$prepared_file)
    hpo_save(setup, HPO$setup_file)
    write.csv(hpo_configurations(), file.path(HPO$table_dir, "configurations.csv"), row.names = FALSE)
    hpo_log("prepare: finished")
    invisible(TRUE)
}

hpo_prepared <- function() {
    if (is.null(HPO$.prepared)) {
        if (!hpo_prepare_done()) 
            stop("Prepared data missing; run the prepare step first")
        prepared <- readRDS(HPO$prepared_file)
        setup <- readRDS(HPO$setup_file)
        HPO$.prepared <- list(prepared_target = prepared$prepared_target, prepared_pb = prepared$prepared_pb, 
            ground_truth = setup$ground_truth, split = setup$split, selection_celltypes = setup$selection_celltypes, 
            setup = setup)
    }
    HPO$.prepared
}

hpo_fit_job <- function(job) {
    hpo_load_workflow()
    suppressWarnings(try(torch::torch_set_num_threads(HPO$torch_threads), silent = TRUE))
    data <- hpo_prepared()
    config <- hpo_config(job$config_id)
    expanded <- hpo_expand_parameters(config, job$n_steps)
    train_args <- hpo_train_args(config, job$n_steps)
    fit_once <- function() {
        started <- Sys.time()
        fitted <- quasar_perform_deconv(data$prepared_target, data$prepared_pb, n_steps = as.integer(job$n_steps), 
            verbose = HPO$train_verbose, seed = as.integer(job$seed), architectures = HPO$architectures, n_ensemble = 1L, 
            uncertainty = FALSE, ci = 0.95, retrain_fraction = 0, reg_lambda = HPO$reg_lambda, n_sim = 1000L, 
            train_args = train_args)
        elapsed <- as.numeric(difftime(Sys.time(), started, units = "secs"))
        prediction <- fitted$cell_proportions
        final_history <- tryCatch(vapply(fitted$model[[1]]$loss_histories, function(x) tail(x, 1), numeric(1)), 
            error = function(e) NULL)
        rm(fitted)
        invisible(gc())
        list(prediction = prediction, elapsed_seconds = elapsed, final_history = final_history)
    }
    attempt <- tryCatch({
        fit <- if (isTRUE(config$is_baseline)) 
            suppressWarnings(fit_once())
        else fit_once()
        list(status = "ok", error = NULL, prediction = fit$prediction, elapsed_seconds = fit$elapsed_seconds, 
            final_history = fit$final_history, validation = hpo_evaluate(fit$prediction, data$split$validation, 
                data$ground_truth, data$selection_celltypes), test = NULL)
    }, error = function(e) {
        list(status = "error", error = conditionMessage(e), prediction = NULL, elapsed_seconds = NA_real_, 
            final_history = NULL, validation = NULL, test = NULL)
    })
    record <- c(list(run_version = HPO$run_version, config_id = job$config_id, is_baseline = isTRUE(config$is_baseline), stage = as.integer(job$stage), 
        n_steps = as.integer(job$n_steps), seed = as.integer(job$seed), hyperparameters = config, expanded_hyperparameters = expanded, 
        train_args = train_args, worker = HPO$worker_id, host = Sys.info()[["nodename"]], slurm_job = HPO$job_id, 
        finished_at = Sys.time()), attempt)
    hpo_save(record, hpo_run_file(job$stage, job$config_id, job$seed))
    if (record$status == "ok") {
        hpo_log("  %s: RMSE %.6f | Pearson %.6f | %.1f s", hpo_run_key(job$stage, job$config_id, job$seed), 
            record$validation$summary[["rmse_selection"]], record$validation$summary[["pearson_selection"]], 
            record$elapsed_seconds)
    }
    else {
        hpo_log("  %s FAILED: %s", hpo_run_key(job$stage, job$config_id, job$seed), substr(record$error, 
            1, 200))
    }
    invisible(record)
}

hpo_claim_next <- function(manifest) {
    for (i in seq_len(nrow(manifest))) {
        job <- manifest[i, ]
        run_file <- hpo_run_file(job$stage, job$config_id, job$seed)
        if (hpo_run_success(run_file)) 
            next
        lock <- hpo_run_key(job$stage, job$config_id, job$seed)
        if (!hpo_try_lock(lock)) {
            if (!hpo_reclaim_if_stale(lock)) 
                next
            if (!hpo_try_lock(lock)) 
                next
        }
        if (hpo_run_success(run_file)) {
            hpo_unlock(lock)
            next
        }
        return(list(job = job, lock = lock))
    }
    NULL
}

hpo_stage_complete <- function(manifest) {
    all(vapply(seq_len(nrow(manifest)), function(i) {
        hpo_run_success(hpo_run_file(manifest$stage[i], manifest$config_id[i], manifest$seed[i]))
    }, logical(1)))
}

hpo_stage_progress <- function(manifest) {
    sum(vapply(seq_len(nrow(manifest)), function(i) {
        hpo_run_success(hpo_run_file(manifest$stage[i], manifest$config_id[i], manifest$seed[i]))
    }, logical(1)))
}

hpo_step_stage <- function(stage) {
    manifest <- hpo_manifest(stage)
    hpo_log("stage %d: %d jobs (%d steps each)", stage, nrow(manifest), HPO$stage_steps[[stage]])
    if (hpo_stage_complete(manifest)) {
        hpo_log("stage %d: all runs present, skipping", stage)
        return(invisible(TRUE))
    }
    repeat {
        claim <- hpo_claim_next(manifest)
        if (is.null(claim)) 
            break
        on.exit(hpo_unlock(claim$lock), add = FALSE)
        hpo_log("stage %d: taking %s (%d/%d done)", stage, hpo_run_key(stage, claim$job$config_id, claim$job$seed), 
            hpo_stage_progress(manifest), nrow(manifest))
        hpo_fit_job(claim$job)
        hpo_unlock(claim$lock)
        on.exit()
    }
    invisible(TRUE)
}

hpo_step_select <- function(stage) {
    stage <- as.integer(stage)
    promoted_file <- hpo_promoted_file(stage)
    if (file.exists(promoted_file) && !HPO$force) {
        hpo_log("select %d: already done, skipping", stage)
        return(invisible(readLines(promoted_file, warn = FALSE)))
    }
    records <- hpo_read_runs(stage)
    if (!length(records)) 
        stop("No run records found for stage ", stage)
    run_table <- hpo_run_table(records)
    expected <- nrow(hpo_manifest(stage))
    n_failed <- sum(run_table$status != "ok")
    hpo_log("select %d: %d/%d runs (%d ok, %d failed)", stage, nrow(run_table), expected, sum(run_table$status == 
        "ok"), n_failed)
    if (n_failed) {
        failed <- run_table[run_table$status != "ok", , drop = FALSE]
        for (i in seq_len(nrow(failed))) {
            hpo_log("  failed: %s seed %d - %s", failed$config_id[i], failed$seed[i], substr(failed$error[i], 
                1, 160))
        }
    }
    summary <- hpo_summarise_stage(run_table)
    write.csv(summary, file.path(HPO$table_dir, sprintf("stage%02d_summary.csv", stage)), row.names = FALSE)
    candidates <- summary[!summary$is_baseline, , drop = FALSE]
    keep <- min(HPO$stage_keep[[stage]], nrow(candidates))
    baseline_id <- hpo_configurations()$config_id[hpo_configurations()$is_baseline]
    promoted <- unique(c(baseline_id, head(candidates$config_id, keep)))
    cat("\nTop configurations on validation (stage ", stage, "):\n", sep = "")
    print(head(summary[, c("config_id", "n_repeats", "rmse_selection", "pearson_selection", "selection_score")], 
        min(10L, nrow(summary))), row.names = FALSE, digits = 5)
    if (any(summary$is_baseline)) {
        b <- summary[summary$is_baseline, ]
        cat(sprintf("source-only baseline: RMSE %.6f | Pearson %.6f\n\n", b$rmse_selection[1], b$pearson_selection[1]))
    }
    tmp <- sprintf("%s.tmp%d", promoted_file, Sys.getpid())
    writeLines(promoted, tmp)
    if (!file.rename(tmp, promoted_file)) {
        unlink(tmp)
        stop("Could not create promotion marker: ", promoted_file)
    }
    hpo_log("select %d: promoted %s", stage, paste(promoted, collapse = ", "))
    invisible(promoted)
}

hpo_step_analyze <- function() {
    if (file.exists(HPO$result_file) && !HPO$force) {
        hpo_log("analyze: results already exist, skipping")
        return(invisible(readRDS(HPO$result_file)))
    }
    hpo_load_workflow()
    if (!file.exists(HPO$setup_file)) 
        stop("setup.rds missing; run the prepare step first")
    setup <- readRDS(HPO$setup_file)
    ground_truth <- setup$ground_truth
    split <- setup$split
    selection_celltypes <- setup$selection_celltypes
    records <- hpo_read_runs()
    if (!length(records)) 
        stop("No run records found in ", HPO$run_dir)
    run_table <- hpo_run_table(records)
    stages_present <- sort(unique(run_table$stage))
    final_stage <- max(stages_present)
    stage_summaries <- lapply(stages_present, function(s) hpo_summarise_stage(run_table[run_table$stage == 
        s, , drop = FALSE]))
    names(stage_summaries) <- paste0("stage", stages_present)
    hpo_log("analyze: %d runs across %d stage(s), final stage %d", nrow(run_table), length(stages_present), 
        final_stage)
    ensemble <- function(config_id, stage) {
        keep <- Filter(function(r) identical(r$config_id, config_id) && r$stage == stage && identical(r$status, 
            "ok"), records)
        if (!length(keep)) 
            return(NULL)
        predictions <- lapply(keep, function(r) as.matrix(r$prediction))
        list(prediction = Reduce(`+`, predictions)/length(predictions), seeds = vapply(keep, function(r) r$seed, 
            integer(1)), n = length(predictions))
    }
    final_summary <- stage_summaries[[paste0("stage", final_stage)]]
    candidates <- final_summary[!final_summary$is_baseline, , drop = FALSE]
    if (!nrow(candidates)) 
        stop("No successful non-baseline configuration in the final stage")
    candidate_ensembles <- setNames(lapply(candidates$config_id, function(id) ensemble(id, final_stage)), 
        candidates$config_id)
    candidate_ensembles <- Filter(Negate(is.null), candidate_ensembles)
    if (!length(candidate_ensembles)) 
        stop("No successful final-stage candidate ensembles")
    candidate_validation <- lapply(candidate_ensembles, function(x) hpo_evaluate(x$prediction, split$validation, 
        ground_truth, selection_celltypes))
    final_ensemble_summary <- do.call(rbind, lapply(names(candidate_validation), function(id) {
        metrics <- candidate_validation[[id]]$summary
        data.frame(config_id = id, n_seeds = candidate_ensembles[[id]]$n, rmse_all = metrics[["rmse_all"]], 
            pearson_all = metrics[["pearson_all"]], rmse_selection = metrics[["rmse_selection"]], 
            pearson_selection = metrics[["pearson_selection"]], stringsAsFactors = FALSE)
    }))
    final_ensemble_summary$selection_score <- (rank(final_ensemble_summary$rmse_selection, ties.method = "average") + 
        rank(-final_ensemble_summary$pearson_selection, ties.method = "average"))/(2 * nrow(final_ensemble_summary))
    final_ensemble_summary <- final_ensemble_summary[order(final_ensemble_summary$selection_score, 
        final_ensemble_summary$rmse_selection, -final_ensemble_summary$pearson_selection), , drop = FALSE]
    best_id <- final_ensemble_summary$config_id[[1]]
    best_config <- hpo_config(best_id)
    best_ens <- candidate_ensembles[[best_id]]
    best_validation <- candidate_validation[[best_id]]
    best_test <- hpo_evaluate(best_ens$prediction, split$test, ground_truth, selection_celltypes)
    baseline_id <- hpo_configurations()$config_id[hpo_configurations()$is_baseline]
    baseline_ens <- ensemble(baseline_id, final_stage)
    if (is.null(baseline_ens)) {
        for (s in rev(stages_present)) {
            baseline_ens <- ensemble(baseline_id, s)
            if (!is.null(baseline_ens)) 
                break
        }
    }
    if (is.null(baseline_ens)) 
        stop("The source-only baseline never completed")
    baseline_validation <- hpo_evaluate(baseline_ens$prediction, split$validation, ground_truth, selection_celltypes)
    baseline_test <- hpo_evaluate(baseline_ens$prediction, split$test, ground_truth, selection_celltypes)
    write.csv(run_table, file.path(HPO$table_dir, "all_runs.csv"), row.names = FALSE)
    write.csv(do.call(rbind, Map(function(x, s) transform(x, stage = s), stage_summaries, stages_present)), 
        file.path(HPO$table_dir, "stage_summaries.csv"), row.names = FALSE)
    write.csv(final_ensemble_summary, file.path(HPO$table_dir, "final_ensemble_validation.csv"), row.names = FALSE)
    best_expanded <- hpo_expand_parameters(best_config, HPO$stage_steps[[final_stage]])
    best_train_args <- hpo_train_args(best_config, HPO$stage_steps[[final_stage]])
    comparison <- data.frame(model = c("source-only baseline", sprintf("selected (%s)", best_id)), validation_rmse = c(baseline_validation$summary[["rmse_selection"]], 
        best_validation$summary[["rmse_selection"]]), validation_pearson = c(baseline_validation$summary[["pearson_selection"]], 
        best_validation$summary[["pearson_selection"]]), test_rmse = c(baseline_test$summary[["rmse_selection"]], 
        best_test$summary[["rmse_selection"]]), test_pearson = c(baseline_test$summary[["pearson_selection"]], 
        best_test$summary[["pearson_selection"]]), stringsAsFactors = FALSE)
    write.csv(comparison, file.path(HPO$table_dir, "final_comparison.csv"), row.names = FALSE)
    write.csv(cbind(best_config, as.data.frame(best_expanded)), file.path(HPO$table_dir, "best_hyperparameters.csv"), 
        row.names = FALSE)
    snippet <- file.path(HPO$output_dir, "best_train_args.R")
    writeLines(paste0("train_args <- ", paste(deparse(best_train_args), collapse = "\n")), snippet)
    plot_files <- character()
    open_png <- function(name, width, height) {
        path <- file.path(HPO$plot_dir, name)
        png(path, width = width, height = height, res = 150)
        plot_files <<- c(plot_files, path)
    }
    stage_colors <- grDevices::hcl.colors(max(3L, length(stages_present)), "Dark 3")[seq_along(stages_present)]
    open_png("validation_tradeoff.png", 1300, 1000)
    all_rmse <- c(unlist(lapply(stage_summaries, `[[`, "rmse_selection")), baseline_validation$summary[["rmse_selection"]])
    all_pear <- c(unlist(lapply(stage_summaries, `[[`, "pearson_selection")), baseline_validation$summary[["pearson_selection"]])
    plot(NULL, xlim = range(all_rmse, finite = TRUE), ylim = range(all_pear, finite = TRUE), xlab = "Validation mean RMSE", 
        ylab = "Validation mean Pearson", main = "QUASAR domain-adaptation search")
    for (i in seq_along(stage_summaries)) {
        s <- stage_summaries[[i]]
        s <- s[!s$is_baseline, , drop = FALSE]
        points(s$rmse_selection, s$pearson_selection, pch = 19, col = stage_colors[[i]], cex = 1.1)
    }
    points(baseline_validation$summary[["rmse_selection"]], baseline_validation$summary[["pearson_selection"]], 
        pch = 8, cex = 2, lwd = 2)
    points(best_validation$summary[["rmse_selection"]], best_validation$summary[["pearson_selection"]], 
        pch = 23, bg = "gold", cex = 2)
    legend("topright", bty = "n", legend = c(paste("stage", stages_present), "source baseline", "selected ensemble"), 
        col = c(stage_colors, "black", "black"), pch = c(rep(19, length(stages_present)), 8, 23), pt.bg = c(rep(NA, 
            length(stages_present) + 1L), "gold"))
    dev.off()
    screening <- stage_summaries[[1]]
    screening <- screening[!screening$is_baseline, , drop = FALSE]
    importance <- vapply(HPO$parameter_names, function(name) suppressWarnings(cor(screening[[name]], 
        -screening$selection_score, method = "spearman", use = "complete.obs")), numeric(1))
    importance[!is.finite(importance)] <- 0
    open_png("screening_parameter_association.png", 1400, 900)
    par(mar = c(9, 5, 4, 2))
    barplot(importance, names.arg = HPO$parameter_names, las = 2, col = ifelse(importance >= 0, "#2E86AB", 
        "#D1495B"), ylab = "Spearman association with validation quality", main = "Screening-stage parameter associations")
    abline(h = 0, lty = 2)
    dev.off()
    open_png("screening_parameter_marginals.png", 1700, 1500)
    par(mfrow = c(3, 3), mar = c(4.5, 4.5, 2.5, 1))
    for (name in HPO$parameter_names) {
        logx <- name %in% c("da_strength", "max_da_grad_ratio", "tau_basis", "tau_rank", "direct_multiplier", 
            "rank_multiplier", "bridge_multiplier")
        x <- screening[[name]]
        usable <- is.finite(x) & (!logx | x > 0)
        plot(x[usable], screening$rmse_selection[usable], log = if (logx) 
            "x"
        else "", pch = 19, col = "#2E86AB", xlab = name, ylab = "Validation RMSE", main = name)
        if (sum(usable) >= 4L) {
            fit <- suppressWarnings(try(lowess(if (logx) 
                log(x[usable])
            else x[usable], screening$rmse_selection[usable], f = 0.9), silent = TRUE))
            if (!inherits(fit, "try-error")) 
                lines(if (logx) 
                  exp(fit$x)
                else fit$x, fit$y, col = "#D1495B", lwd = 2)
        }
        abline(h = baseline_validation$summary[["rmse_selection"]], lty = 2)
        points(best_config[[name]], best_validation$summary[["rmse_selection"]], pch = 23, bg = "gold", 
            cex = 1.6)
    }
    dev.off()
    progress <- do.call(rbind, lapply(seq_along(stage_summaries), function(i) {
        s <- stage_summaries[[i]]
        s <- s[!s$is_baseline, , drop = FALSE]
        data.frame(stage = stages_present[[i]], n_configs = nrow(s), rmse = s$rmse_selection[1], pearson = s$pearson_selection[1])
    }))
    open_png("full_budget_search_summary.png", 1400, 700)
    par(mfrow = c(1, 2))
    plot(progress$stage, progress$rmse, type = "b", pch = 19, xaxt = "n", xlab = "Search stage", ylab = "Best validation RMSE")
    axis(1, at = progress$stage, labels = sprintf("%d\n(%d cfg)", progress$stage, progress$n_configs), 
        padj = 0.5)
    abline(h = baseline_validation$summary[["rmse_selection"]], lty = 2)
    plot(progress$stage, progress$pearson, type = "b", pch = 19, xaxt = "n", xlab = "Search stage", ylab = "Best validation Pearson")
    axis(1, at = progress$stage, labels = sprintf("%d\n(%d cfg)", progress$stage, progress$n_configs), 
        padj = 0.5)
    abline(h = baseline_validation$summary[["pearson_selection"]], lty = 2)
    dev.off()
    final_runs <- run_table[run_table$stage == final_stage & run_table$status == "ok", , drop = FALSE]
    if (nrow(final_runs) && length(unique(final_runs$seed)) > 1L) {
        open_png("final_stage_seed_stability.png", 1300, 800)
        ids <- unique(final_runs$config_id)
        par(mar = c(6, 5, 4, 2))
        plot(NULL, xlim = c(0.5, length(ids) + 0.5), ylim = range(final_runs$rmse_selection, finite = TRUE), 
            xaxt = "n", xlab = "", ylab = "Validation RMSE", main = sprintf("Final stage: seed spread (%d seeds)", 
                length(unique(final_runs$seed))))
        axis(1, at = seq_along(ids), labels = ids, las = 2)
        for (i in seq_along(ids)) {
            v <- final_runs$rmse_selection[final_runs$config_id == ids[[i]]]
            points(rep(i, length(v)), v, pch = 19, col = "#2E86AB")
            segments(i - 0.2, mean(v), i + 0.2, mean(v), lwd = 2)
        }
        abline(h = baseline_validation$summary[["rmse_selection"]], lty = 2)
        dev.off()
    }
    common <- intersect(names(baseline_test$rmse), names(best_test$rmse))
    open_png("heldout_celltype_comparison.png", 1600, 850)
    par(mfrow = c(1, 2), mar = c(9, 5, 4, 1))
    barplot(rbind(baseline = baseline_test$rmse[common], selected = best_test$rmse[common]), beside = TRUE, 
        las = 2, col = c("grey60", "#2E86AB"), ylab = "Held-out RMSE", main = "Cell-type RMSE")
    legend("topright", legend = c("source baseline", "selected"), fill = c("grey60", "#2E86AB"), bty = "n")
    barplot(rbind(baseline = baseline_test$pearson[common], selected = best_test$pearson[common]), beside = TRUE, 
        las = 2, col = c("grey60", "#2E86AB"), ylab = "Held-out Pearson", main = "Cell-type Pearson")
    abline(h = 0, lty = 2)
    dev.off()
    results <- list(created_at = Sys.time(), strategy = list(type = "stratified held-out full-budget search with two-seed ensembles and a self-coordinating sbatch array", 
        stage_steps = HPO$stage_steps, stage_keep = HPO$stage_keep, screening_seed = HPO$seed, final_seeds = HPO$final_seeds, 
        selection_rule = "equal rank weight for lower RMSE and higher Pearson on the validation half", 
        transductive_target_features = TRUE, test_labels_used_for_selection = FALSE), inputs = setup[c("bulk_file", 
        "single_cell_file", "method_file", "target_samples", "n_genes")], settings = setup$settings, 
        split = split, selection_celltypes = selection_celltypes, configurations = hpo_configurations(), 
        run_table = run_table, run_details = records, stage_summaries = stage_summaries, final_ensemble_validation = final_ensemble_summary, 
        parameter_association = importance, 
        baseline = list(config_id = baseline_id, seeds = baseline_ens$seeds, prediction = baseline_ens$prediction, 
            validation = baseline_validation, test = baseline_test), best = list(config_id = best_id, 
            hyperparameters = best_config, expanded_hyperparameters = best_expanded, train_args = best_train_args, 
            seeds = best_ens$seeds, prediction = best_ens$prediction, validation = best_validation, test = best_test), 
        comparison = comparison, plots = plot_files)
    hpo_save(results, HPO$result_file)
    cat("\n==================== BEST CONFIGURATION ====================\n")
    print(best_config, row.names = FALSE)
    cat("\nExpanded hyperparameters at", HPO$stage_steps[[final_stage]], "steps\n")
    print(unlist(best_expanded))
    cat("\nEnsembled over seeds:", paste(best_ens$seeds, collapse = ", "), "\n")
    cat("\n==================== SELECTED vs BASELINE ==================\n")
    print(comparison, row.names = FALSE, digits = 5)
    delta_rmse <- comparison$test_rmse[2] - comparison$test_rmse[1]
    delta_pearson <- comparison$test_pearson[2] - comparison$test_pearson[1]
    cat(sprintf("\nHeld-out change: RMSE %+.6f (%+.1f%%), Pearson %+.6f\n", delta_rmse, 100 * delta_rmse/comparison$test_rmse[1], 
        delta_pearson))
    cat(if (delta_rmse < 0 && delta_pearson > 0) {
        "Domain adaptation helps on both held-out metrics. Adopt the selected parameters.\n"
    }
    else if (delta_rmse < 0 || delta_pearson > 0) {
        "Mixed result on the held-out half: one metric improves, one does not. Check the per-cell-type plot before adopting.\n"
    }
    else {
        "The selected configuration does not beat the source-only baseline on held-out data. Keep the baseline, or widen the search ranges.\n"
    })
    cat("\nMost influential screening parameters (Spearman vs validation quality):\n")
    print(round(sort(importance, decreasing = TRUE), 3))
    cat("\nResults: ", HPO$result_file, "\nSnippet: ", snippet, "\nTables:  ", HPO$table_dir, "\nPlots:   ", 
        HPO$plot_dir, "\n", sep = "")
    invisible(results)
}

hpo_once <- function(name, is_done, run, wait_for_result = TRUE, attempts = 3L) {
    for (attempt in seq_len(attempts)) {
        if (is_done()) 
            return(TRUE)
        if (hpo_try_lock(name)) {
            on.exit(hpo_unlock(name), add = FALSE)
            if (!is_done()) 
                run()
            if (!is_done()) 
                stop(name, " finished without producing its completion marker")
            hpo_unlock(name)
            on.exit()
            return(TRUE)
        }
        if (hpo_reclaim_if_stale(name, HPO$coordinator_stale_minutes)) 
            next
        if (!wait_for_result) 
            return(FALSE)
        hpo_log("waiting for %s (another worker is running it)", name)
        deadline <- Sys.time() + HPO$barrier_minutes * 60
        repeat {
            Sys.sleep(HPO$poll_seconds)
            if (is_done()) {
                hpo_log("done waiting for %s", name)
                return(TRUE)
            }
            if (!dir.exists(hpo_lock_path(name))) {
                hpo_log("%s: owner exited without output, retrying (attempt %d/%d)", name, attempt, attempts)
                break
            }
            if (hpo_reclaim_if_stale(name, HPO$coordinator_stale_minutes)) {
                hpo_log("%s: reclaimed dead owner, retrying (attempt %d/%d)", name, attempt, attempts)
                break
            }
            if (Sys.time() > deadline) {
                hpo_log("TIMEOUT after %.0f min waiting for %s", HPO$barrier_minutes, name)
                return(FALSE)
            }
        }
    }
    is_done()
}

hpo_pipeline <- function() {
    hpo_make_dirs()
    hpo_log("pipeline start | job %s | %d stage(s) | %d configurations + baseline", HPO$job_id, HPO$n_stages, 
        HPO$n_configs)
    if (!hpo_once("prepare", hpo_prepare_done, hpo_step_prepare)) {
        stop("Preparation did not finish within the barrier timeout")
    }
    for (stage in seq_len(HPO$n_stages)) {
        promoted_file <- hpo_promoted_file(stage)
        if (file.exists(promoted_file) && !HPO$force) {
            hpo_log("stage %d: selection already recorded, skipping stage", stage)
            next
        }
        manifest <- hpo_manifest(stage)
        hpo_step_stage(stage)
        if (!hpo_wait_until(function() hpo_stage_complete(manifest), sprintf("stage %d to finish (%d jobs)", 
            stage, nrow(manifest)))) {
            hpo_log("stage %d: proceeding with %d/%d runs after timeout", stage, hpo_stage_progress(manifest), 
                nrow(manifest))
        }
        hpo_once(sprintf("select%02d", stage), function() file.exists(promoted_file), function() hpo_step_select(stage))
        if (!file.exists(promoted_file)) {
            stop("Stage ", stage, " selection did not produce ", promoted_file)
        }
    }
    hpo_once("analyze", function() file.exists(HPO$result_file), hpo_step_analyze, wait_for_result = FALSE)
    hpo_log("pipeline finished")
    invisible(TRUE)
}

hpo_status <- function() {
    cat("output:  ", HPO$output_dir, "\n", sep = "")
    cat("prepare: ", if (hpo_prepare_done()) 
        "done"
    else "pending", "\n", sep = "")
    for (stage in seq_len(HPO$n_stages)) {
        promoted <- file.exists(hpo_promoted_file(stage))
        manifest <- tryCatch(hpo_manifest(stage), error = function(e) NULL)
        if (is.null(manifest)) {
            cat(sprintf("stage %d: waiting for the previous stage\n", stage))
            next
        }
        cat(sprintf("stage %d: %d/%d runs | %d steps | selection %s\n", stage, hpo_stage_progress(manifest), 
            nrow(manifest), HPO$stage_steps[[stage]], if (promoted) 
                "done"
            else "pending"))
    }
    cat("analyze: ", if (file.exists(HPO$result_file)) 
        "done"
    else "pending", "\n", sep = "")
    locks <- list.dirs(HPO$lock_dir, recursive = FALSE)
    if (length(locks)) {
        cat("active locks:\n")
        for (l in locks) cat(sprintf("  %-40s %.0f min\n", basename(l), hpo_lock_age_minutes(basename(l))))
    }
    runs <- hpo_read_runs()
    if (length(runs)) {
        table_now <- hpo_run_table(runs)
        failed <- table_now[table_now$status != "ok", , drop = FALSE]
        if (nrow(failed)) 
            cat(sprintf("failed runs: %d\n", nrow(failed)))
    }
    invisible(TRUE)
}

if (sys.nframe() == 0L) {
    args <- commandArgs(trailingOnly = TRUE)
    command <- if (length(args)) 
        args[[1]]
    else "pipeline"
    switch(command, pipeline = hpo_pipeline(), prepare = {
        hpo_make_dirs()
        hpo_step_prepare()
    }, stage = {
        hpo_make_dirs()
        hpo_step_stage(as.integer(args[[2]]))
    }, select = {
        hpo_make_dirs()
        hpo_step_select(as.integer(args[[2]]))
    }, analyze = {
        hpo_make_dirs()
        hpo_step_analyze()
    }, status = hpo_status(), configs = print(hpo_configurations(), row.names = FALSE), `reset-locks` = {
        locks <- list.dirs(HPO$lock_dir, recursive = FALSE)
        unlink(locks, recursive = TRUE, force = TRUE)
        cat("removed", length(locks), "lock(s)\n")
    }, stop("Unknown command: ", command, "\nuse one of: pipeline, prepare, stage <n>, select <n>, analyze, status, configs, reset-locks"))
}
