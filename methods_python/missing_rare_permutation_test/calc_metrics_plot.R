#!/usr/bin/env Rscript


suppressPackageStartupMessages({
  library(ggplot2)
  library(dplyr)
  library(tidyr)
  library(patchwork)
})

script_directory <- function() {
  frames <- sys.frames()
  sources <- as.character(unlist(lapply(frames, function(x) x$ofile), use.names = FALSE))
  sources <- sources[basename(sources) == "calc_metrics_plot.R"]
  if (length(sources)) return(dirname(normalizePath(tail(sources, 1))))
  arg <- grep("^--file=", commandArgs(), value = TRUE)
  if (length(arg)) return(dirname(normalizePath(sub("^--file=", "", arg[1]))))
  candidates <- c("methods_python/missing_rare_permutation_test", ".")
  for (p in candidates) {
    if (file.exists(file.path(p, "bench_helpers.R"))) return(normalizePath(p))
  }
  stop("Source calc_metrics_plot.R or run it with Rscript.")
}

SCRIPT_DIR <- script_directory()
# v2 benchmark (regenerated with the fixed quasar_sim_bulk). Copy/sync
#   HPC output/missing_rare_permutation_v2             -> PRED_ROOT
#   HPC .../covid_immune_atlas/missing_rare_permutation_v2 -> BENCH_DATA_ROOT
# (only base/*.rds and rare/rds/*.rds are needed for the ground truth).
# Every baseline comes from the benchmark itself (benchmark "baseline"):
#   baseline_test : base train -> unchanged base test set; 0% point of noise and
#                   shift, complete-reference counterpart of missing
#   baseline_rare : base train -> rarity test set without a forced rare type
PRED_ROOT <- Sys.getenv("BENCH_PRED_ROOT", file.path(SCRIPT_DIR, "output_v2"))
BENCH_DATA_ROOT <- Sys.getenv("BENCH_DATA_ROOT", file.path(SCRIPT_DIR, "data_v2"))
BENCHMARK_NAMES <- c("baseline", "missing", "noise", "rare", "shift")
QUASAR_R_DIR <- Sys.getenv("QUASAR_R_DIR",
                           "/home/sergej/Schreibtisch/program/quasar/R")
EPSILON <- 1e-12
RMSE_TICK_STEP <- 0.01
EXPORT_ROOT <- file.path(SCRIPT_DIR, "output")
FIG_WIDTH <- 12
FIG_HEIGHT <- 16 # Missingness, two noise designs, and rarity; two metric columns.
SHIFT_FIG_HEIGHT <- 12 # Weak, medium and strong cell-state shift; two metric columns.
FIG_DPI <- 300

quasar_files <- list.files(QUASAR_R_DIR, pattern = "\\.[Rr]$", full.names = TRUE)
if (!length(quasar_files)) stop("No Quasar R sources found in: ", QUASAR_R_DIR)
suppressPackageStartupMessages(invisible(lapply(quasar_files, source)))
if (!exists("quasar_prop_metrics", mode = "function")) {
  stop("quasar_prop_metrics() was not found after sourcing Quasar.")
}

# quasar_prop_metrics() appends the mean across cell types to every metric
# vector as element "mean"; this returns it (and fails if it is missing).
quasar_metric_mean <- function(values) {
  if (!"mean" %in% names(values)) {
    stop("quasar_prop_metrics() returned no 'mean' element. Update/reload Quasar.")
  }
  unname(values[["mean"]])
}

METHOD_COLS <- c(
  "QUASAR"         = "#332288",
  "BayesPrism"     = "#4477AA",
  "DISSECT"        = "#66CCEE",
  "MuSiC"          = "#228833",
  "OmicsTweezer"   = "#CCBB44",
  "Scaden"         = "#EE6677",
  "TAPE"           = "#AA3377",
  "TAPE (overall)"   = "#AA3377",
  "TAPE (per sample)" = "#D081A8",
  "MEAD"           = "#44AA99",
  "RNA-Sieve"       = "#882255"
)

# Redundant visual cues help distinguish methods where curves overlap.
METHOD_SHAPES <- setNames(c(16, 17, 15, 18, 3, 7, 8, 8, 0, 4, 1), names(METHOD_COLS))
METHOD_LINETYPES <- setNames(
  c("solid", "solid", "dashed", "dashed", "dotted", "longdash",
    "solid", "solid", "twodash", "dotdash", "solid"), names(METHOD_COLS))
SD_RIBBON_ALPHA <- 0.22
SD_RIBBON_ALPHA_BY_METHOD <- setNames(rep(SD_RIBBON_ALPHA, length(METHOD_COLS)), names(METHOD_COLS))
# The two TAPE bands overlap broadly; keep them pale behind the narrower bands.
PALE_SD_METHODS <- c("TAPE", "TAPE (overall)", "TAPE (per sample)")
SD_RIBBON_ALPHA_BY_METHOD[PALE_SD_METHODS] <- 0.06
SD_RIBBON_ALPHA_BY_METHOD["OmicsTweezer"] <- 0.32

METHOD_SPEC <- list(
  "QUASAR" = list(dirs = "quasar", suffix = "_quasar_mean\\.tsv$"),
  "BayesPrism" = list(dirs = "bayesprism", suffix = "_bayesprism\\.tsv$"),
  "DISSECT" = list(dirs = "dissect", suffix = "_dissect_fractions\\.tsv$"),
  "MuSiC" = list(dirs = "music", suffix = "_music\\.tsv$"), # excludes _music_nnls.tsv
  "OmicsTweezer" = list(dirs = "omicstweezer", suffix = "_omicstweezer_proportions\\.tsv$"),
  "Scaden" = list(dirs = "scaden", suffix = "_scaden_predictions\\.txt$"),
  "TAPE (overall)" = list(dirs = "tape_overall", suffix = "_overall_adapted_proportions\\.tsv$"),
  "TAPE (per sample)" = list(dirs = c("tape_high_resolution", "tape_persample"),
                          suffix = "_(high_resolution|per_sample)_adapted_proportions\\.tsv$"),
  "MEAD" = list(dirs = "mead", suffix = "_mead_mean\\.tsv$"),
  "RNA-Sieve" = list(dirs = c("rna_sieve", "rnasieve"), suffix = "_rnasieve_proportions\\.tsv$")
)

# Prediction of `method` for the baseline task `dataset` (benchmark "baseline").
baseline_prediction_path <- function(method, dataset = "baseline_test") {
  spec <- METHOD_SPEC[[method]]
  files <- unique(unlist(lapply(spec$dirs, function(d) {
    list.files(file.path(PRED_ROOT, "baseline", d, "predictions"),
               pattern = spec$suffix, recursive = TRUE, full.names = TRUE)
  }), use.names = FALSE))
  hits <- files[sub(spec$suffix, "", basename(files)) == dataset]
  if (length(hits) != 1L) stop("Expected one baseline prediction (", dataset, ") for ",
    method, "; found ", length(hits), " under ", file.path(PRED_ROOT, "baseline"))
  hits[1]
}

full_metrics_cache <- new.env(parent = emptyenv())
evaluate_full_reference <- function(method, run, G) {
  key <- method
  if (exists(key, envir = full_metrics_cache, inherits = FALSE)) {
    return(get(key, envir = full_metrics_cache, inherits = FALSE))
  }
  answer <- tryCatch({
    path <- baseline_prediction_path(method, "baseline_test")
    P <- read_proportions(path)
    colnames(P) <- ct_key(colnames(P))
    if (!setequal(rownames(P), rownames(G)) || !setequal(colnames(P), colnames(G))) {
      stop("Complete-reference prediction/truth sample IDs or cell types differ")
    }
    P <- P[rownames(G), colnames(G), drop = FALSE]
    if (any(rowSums(P) <= EPSILON)) stop("Zero-sum complete-reference prediction rows")
    P <- P / rowSums(P)
    mets <- suppressMessages(quasar_prop_metrics(P, G, epsilon = EPSILON))
    pearson <- mets$pearson_celltype_cor[colnames(G)]
    pearson[apply(P, 2, sd) < EPSILON | apply(G, 2, sd) < EPSILON] <- NA_real_
    # Same definition and full set of cell types as missing-reference RMSE.
    list(rmse = quasar_metric_mean(mets$cell_type_rmse), pearson = pearson,
         path = path, issue = NA_character_)
  }, error = function(e) list(rmse = NA_real_, pearson = numeric(),
                             path = NA_character_, issue = conditionMessage(e)))
  assign(key, answer, envir = full_metrics_cache)
  answer
}

ct_key <- function(x) {
  gsub("^_+|_+$", "", gsub("[^a-z0-9]+", "_", tolower(trimws(x))))
}
finite_mean <- function(x) {
  x <- x[is.finite(x)]
  if (length(x)) mean(x) else NA_real_
}
finite_sd <- function(x) {
  x <- x[is.finite(x)]
  if (length(x) > 1L) sd(x) else NA_real_
}

paired_pearson_loss <- function(missing, complete) {
  shared <- intersect(names(missing), names(complete))
  shared <- shared[is.finite(missing[shared]) & is.finite(complete[shared])]
  # Average differences over the SAME valid remaining types in both fits.
  # Neither the omitted type nor jittered constant-vector correlations enter.
  list(loss = finite_mean(complete[shared] - missing[shared]),
       complete = finite_mean(complete[shared]), missing = finite_mean(missing[shared]),
       n_celltypes = length(shared))
}

# One run per condition. `series` is the noise type (noise) or the shift
# strength (shift); `x` is the affected-gene percentage or the rarity level.
parse_dataset <- function(dataset, benchmark) {
  pattern <- switch(benchmark,
    baseline = "^baseline_(test|rare)$",
    missing = "^minus_(.+)$",
    noise = "^noise_(uniform|binary)_genes([0-9]+)$",
    rare = "^rare([0-9.]+)pct$",
    shift = "^shift_(weak|medium|strong)_genes([0-9]+)$")
  z <- regmatches(dataset, regexec(pattern, dataset))[[1]]
  if (!length(z)) stop("Unrecognised dataset name: ", dataset)
  data.frame(
    benchmark = benchmark, dataset = dataset, run = 1L, condition = dataset,
    missing_celltype = if (benchmark == "missing") z[2] else NA_character_,
    series = if (benchmark %in% c("noise", "shift")) z[2] else
      if (benchmark == "baseline") z[2] else NA_character_,
    x = switch(benchmark, missing = NA_real_, baseline = 0,
               noise = , shift = as.numeric(z[3]), rare = as.numeric(z[2])),
    stringsAsFactors = FALSE
  )
}

discover_predictions <- function() {
  rows <- list()
  for (benchmark in BENCHMARK_NAMES) {
    for (method in names(METHOD_SPEC)) {
      spec <- METHOD_SPEC[[method]]
      files <- unique(unlist(lapply(spec$dirs, function(d) {
        list.files(file.path(PRED_ROOT, benchmark, d, "predictions"),
                   pattern = spec$suffix, recursive = TRUE, full.names = TRUE)
      }), use.names = FALSE))
      if (!length(files)) next
      rows[[length(rows) + 1L]] <- data.frame(
        benchmark = benchmark, method = method, path = files,
        dataset = sub(spec$suffix, "", basename(files)), stringsAsFactors = FALSE)
    }
  }
  bind_rows(data.frame(benchmark = character(), method = character(),
                       path = character(), dataset = character()), bind_rows(rows))
}

read_proportions <- function(path) {
  rare_celltype <- NULL
  if (tolower(tools::file_ext(path)) == "rds") {
    obj <- readRDS(path)
    if (is.list(obj) && !is.data.frame(obj)) {
      rare_celltype <- obj$rare_celltype
      field <- intersect(c("ground_truth_proportions", "cell_proportions"), names(obj))
      if (!length(field)) stop("RDS has no ground-truth proportions: ", path)
      obj <- obj[[field[1]]]
    }
    mat <- as.matrix(obj)
  } else {
    tab <- read.delim(path, check.names = FALSE, stringsAsFactors = FALSE)
    if (ncol(tab) < 2L) stop("Empty or incomplete proportion table")
    mat <- as.matrix(tab[, -1, drop = FALSE])
    rownames(mat) <- as.character(tab[[1]])
  }
  if (!is.numeric(mat) || !nrow(mat) || !ncol(mat) || any(!is.finite(mat))) {
    stop("Proportions must be a nonempty, finite numeric matrix")
  }
  if (is.null(rownames(mat)) || is.null(colnames(mat)) ||
      anyDuplicated(rownames(mat)) || anyDuplicated(ct_key(colnames(mat)))) {
    stop("Missing or duplicate sample/cell-type names")
  }
  if (any(mat < -EPSILON)) stop("Negative proportions")
  mat[mat < 0] <- 0
  if (!is.null(rare_celltype)) attr(mat, "rare_celltype") <- rare_celltype
  mat
}

select_rare_entries <- function(P, G, rare_celltype, level) {
  samples <- rownames(G)
  if (is.null(rare_celltype) || is.null(names(rare_celltype)) ||
      anyDuplicated(names(rare_celltype)) || !setequal(names(rare_celltype), samples)) {
    stop("Rarity truth requires rare_celltype metadata named by every sample ID")
  }
  types <- ct_key(as.character(rare_celltype[samples]))
  if (anyNA(types) || any(!types %in% colnames(G))) {
    stop("Unknown or missing designated rare cell type in metadata")
  }
  index <- cbind(seq_along(samples), match(types, colnames(G)))
  truth <- G[index]
  if (any(truth <= 0) || any(abs(truth - level) > 1e-8)) {
    stop("Designated rare-type truth disagrees with the dataset's rarity level")
  }
  predicted <- P[index]
  data.frame(sample = samples, rare_celltype = types, truth = truth,
             predicted = predicted, error = predicted - truth,
             absolute_error = abs(predicted - truth))
}

# Noise, shift and missing never change the proportions of the base test set,
# so their truth is the base test set itself.
truth_path <- function(meta) {
  path <- switch(meta$benchmark,
    baseline = file.path(BENCH_DATA_ROOT, "base", paste0(meta$dataset, ".rds")),
    rare = file.path(BENCH_DATA_ROOT, "rare", "rds", paste0(meta$dataset, ".rds")),
    file.path(BENCH_DATA_ROOT, "base", "baseline_test.rds"))
  if (!file.exists(path)) stop("Missing ground truth: ", path, " (check BENCH_DATA_ROOT)")
  path
}

truth_cache <- new.env(parent = emptyenv())
evaluate_prediction <- function(row) {
  meta <- parse_dataset(row$dataset, row$benchmark)
  gt_file <- truth_path(meta)
  if (!exists(gt_file, envir = truth_cache, inherits = FALSE)) {
    assign(gt_file, read_proportions(gt_file), envir = truth_cache)
  }
  G <- get(gt_file, envir = truth_cache, inherits = FALSE)
  rare_celltype <- attr(G, "rare_celltype")
  P <- read_proportions(row$path)
  labels <- setNames(colnames(G), ct_key(colnames(G)))
  colnames(G) <- ct_key(colnames(G))
  colnames(P) <- ct_key(colnames(P))

  if (!setequal(rownames(P), rownames(G))) stop("Prediction/truth sample IDs differ or prediction is incomplete")
  P <- P[rownames(G), , drop = FALSE]
  absent <- setdiff(colnames(G), colnames(P))
  extra <- setdiff(colnames(P), colnames(G))
  allowed <- if (meta$benchmark == "missing") ct_key(meta$missing_celltype) else character()
  if (length(extra) || length(setdiff(absent, allowed))) {
    stop("Unexpected cell-type mismatch; missing: ", paste(absent, collapse = ", "),
         "; extra: ", paste(extra, collapse = ", "))
  }
  if (meta$benchmark == "missing" && !allowed %in% colnames(G)) {
    stop("Omitted reference cell type is not in the test truth")
  }
  if (length(absent)) {
    P <- cbind(P, matrix(0, nrow(P), length(absent), dimnames = list(rownames(P), absent)))
  }
  P <- P[, colnames(G), drop = FALSE]
  if (nrow(G) < 2L || any(rowSums(G) <= EPSILON) || any(rowSums(P) <= EPSILON)) {
    stop("Insufficient samples or zero-sum proportion rows")
  }

  G <- G / rowSums(G)
  P <- P / rowSums(P)
  meta$method <- row$method
  if (meta$benchmark == "rare") {
    # Exactly one entry per sample: the type designated rare in this mixture.
    selected <- select_rare_entries(P, G, rare_celltype, meta$x / 100)
    rare_P <- matrix(selected$predicted, ncol = 1,
                     dimnames = list(selected$sample, "designated_rare_type"))
    rare_G <- matrix(selected$truth, ncol = 1, dimnames = dimnames(rare_P))
    # Quasar supplies RMSE across the selected entries. Its jittered Pearson
    # is not used: the selected truth is constant within each rarity level.
    mets <- suppressMessages(quasar_prop_metrics(rare_P, rare_G, epsilon = EPSILON))
    # Overall RMSE across all cell types: comparable with the rarity baseline.
    overall <- suppressMessages(quasar_prop_metrics(P, G, epsilon = EPSILON))
    return(list(
      run = cbind(meta, n_samples = nrow(G), n_celltypes = length(unique(selected$rare_celltype)),
                  n_pearson_celltypes = 0L,
                  rmse = unname(mets$cell_type_rmse[[1]]), pearson = NA_real_,
                  overall_rmse = quasar_metric_mean(overall$cell_type_rmse),
                  rare_mae = mean(selected$absolute_error),
                  full_rmse = NA_real_, delta_rmse = NA_real_,
                  pearson_loss = NA_real_, paired_full_pearson = NA_real_,
                  paired_missing_pearson = NA_real_, n_paired_pearson_celltypes = 0L,
                  full_prediction_path = NA_character_, baseline_issue = NA_character_,
                  truth_path = gt_file, prediction_path = row$path),
      celltypes = NULL,
      rare_samples = cbind(meta[rep(1L, nrow(selected)), , drop = FALSE], selected)
    ))
  }
  mets <- suppressMessages(quasar_prop_metrics(P, G, epsilon = EPSILON))

  constant <- apply(P, 2, sd) < EPSILON | apply(G, 2, sd) < EPSILON
  pearson <- mets$pearson_celltype_cor[colnames(G)]
  pearson[constant] <- NA_real_
  celltypes <- data.frame(celltype = unname(labels[colnames(G)]),
    rmse = unname(mets$cell_type_rmse[colnames(G)]), pearson = unname(pearson))
  if (meta$benchmark == "missing") meta$missing_celltype <- unname(labels[allowed])
  rmse <- quasar_metric_mean(mets$cell_type_rmse)
  baseline <- if (meta$benchmark == "missing") evaluate_full_reference(row$method, meta$run, G) else
    list(rmse = NA_real_, pearson = numeric(), path = NA_character_, issue = NA_character_)
  comparison <- paired_pearson_loss(pearson[setdiff(colnames(G), allowed)], baseline$pearson)
  list(
    run = cbind(meta, n_samples = nrow(G), n_celltypes = ncol(G),
                n_pearson_celltypes = sum(is.finite(pearson)),
                rmse = rmse, pearson = finite_mean(pearson), overall_rmse = rmse,
                rare_mae = NA_real_, full_rmse = baseline$rmse,
                delta_rmse = rmse - baseline$rmse,
                pearson_loss = comparison$loss, paired_full_pearson = comparison$complete,
                paired_missing_pearson = comparison$missing,
                n_paired_pearson_celltypes = comparison$n_celltypes,
                full_prediction_path = baseline$path, baseline_issue = baseline$issue,
                truth_path = gt_file, prediction_path = row$path),
    celltypes = cbind(meta[rep(1L, nrow(celltypes)), , drop = FALSE], celltypes)
  )
}

prediction_files <- discover_predictions()
duplicate <- duplicated(prediction_files[c("benchmark", "method", "dataset")]) |
  duplicated(prediction_files[c("benchmark", "method", "dataset")], fromLast = TRUE)
run_rows <- celltype_rows <- rare_sample_rows <- skipped_rows <- list()
for (i in seq_len(nrow(prediction_files))) {
  row <- prediction_files[i, ]
  ans <- tryCatch({
    if (duplicate[i]) stop("Duplicate predictions for this method/dataset; keep only one output")
    evaluate_prediction(row)
  }, error = function(e) e)
  if (inherits(ans, "error")) {
    skipped_rows[[length(skipped_rows) + 1L]] <- cbind(row, reason = conditionMessage(ans))
  } else {
    run_rows[[length(run_rows) + 1L]] <- ans$run
    celltype_rows[[length(celltype_rows) + 1L]] <- ans$celltypes
    rare_sample_rows[[length(rare_sample_rows) + 1L]] <- ans$rare_samples
  }
  if (i %% 100L == 0L) message("Checked ", i, "/", nrow(prediction_files), " prediction files")
}
metrics_runs <- bind_rows(run_rows)
metrics_celltypes <- bind_rows(celltype_rows)
# Auditable sample-level predictions used only for the rarity metrics.
metrics_rare_samples <- bind_rows(rare_sample_rows)
skipped_results <- bind_rows(skipped_rows)
baseline_issues <- if (nrow(metrics_runs)) {
  metrics_runs %>% filter(benchmark == "missing", !is.na(baseline_issue)) %>%
    distinct(method, run, baseline_issue)
} else tibble()

# The unchanged base test set (baseline_test) is the 0% point of every noise
# and shift series; baseline_rare is the reference for overall RMSE in rarity.
baseline_points <- function(runs, benchmark, series) {
  base <- filter(runs, .data$benchmark == "baseline", .data$dataset == "baseline_test")
  if (!nrow(base)) return(base)
  bind_rows(lapply(series, function(s) mutate(base, benchmark = .env$benchmark,
                                               series = s, x = 0, condition = "baseline")))
}
rare_baseline <- if (nrow(metrics_runs)) {
  metrics_runs %>% filter(benchmark == "baseline", dataset == "baseline_rare") %>%
    transmute(method = factor(method, levels = names(METHOD_COLS)), value = overall_rmse)
} else tibble(method = factor(), value = numeric())

metrics_summary <- tibble()
if (nrow(metrics_runs)) {
  plot_runs <- bind_rows(
    filter(metrics_runs, benchmark != "baseline"),
    baseline_points(metrics_runs, "noise", c("uniform", "binary")),
    baseline_points(metrics_runs, "shift", c("weak", "medium", "strong"))
  )
  metrics_summary <- plot_runs %>%
    pivot_longer(c(rmse, pearson, overall_rmse, rare_mae, delta_rmse, pearson_loss),
                 names_to = "metric", values_to = "value") %>%
    filter((benchmark == "rare" & metric %in% c("rmse", "rare_mae", "overall_rmse")) |
             (benchmark == "missing" & metric %in% c("delta_rmse", "pearson_loss")) |
             (benchmark %in% c("noise", "shift") & metric %in% c("rmse", "pearson"))) %>%
    mutate(metric = if_else(benchmark == "rare" & metric == "rmse", "rare_rmse", metric)) %>%
    group_by(benchmark, condition, missing_celltype, series, x, method, metric) %>%
    summarise(n_runs = n(), n_valid = sum(is.finite(value)),
              mean = finite_mean(value), sd = finite_sd(value), .groups = "drop") %>%
    mutate(metric = factor(metric,
             c("rmse", "pearson", "overall_rmse", "rare_rmse", "rare_mae", "delta_rmse", "pearson_loss"),
             c("RMSE", "Pearson", "Overall RMSE", "Rare-type RMSE", "Rare-type MAE", "Delta RMSE", "Pearson loss")),
           method = factor(method, levels = names(METHOD_COLS)),
           lower = mean - sd, upper = mean + sd)
}


rmse_upper <- if (nrow(metrics_summary)) {
  max(c(RMSE_TICK_STEP, metrics_summary$upper[metrics_summary$metric %in% c("RMSE", "Rare-type RMSE", "Rare-type MAE")],
        metrics_summary$mean[metrics_summary$metric %in% c("RMSE", "Rare-type RMSE", "Rare-type MAE")]), na.rm = TRUE)
} else RMSE_TICK_STEP
rmse_upper <- ceiling(rmse_upper / RMSE_TICK_STEP) * RMSE_TICK_STEP
pearson_lower <- if (nrow(metrics_summary)) {
  min(c(0, metrics_summary$lower[metrics_summary$metric == "Pearson"]), na.rm = TRUE)
} else 0

pearson_lower <- max(-1, floor(pearson_lower * 10) / 10)

plotted_methods <- if (nrow(metrics_summary)) {
  unique(as.character(metrics_summary$method[is.finite(metrics_summary$mean)]))
} else character()
visible_methods <- names(METHOD_COLS)[names(METHOD_COLS) %in% plotted_methods]
plot_palette <- METHOD_COLS[visible_methods]

SHIFT_TITLES <- c(weak = "Cell-state shift, weak (a = -0.25 / +0.25)",
                  medium = "Cell-state shift, medium (a = -0.5 / +0.5 / +1)",
                  strong = "Cell-state shift, strong (a = -1 / -0.5 / +1 / +2)")

plot_panel <- function(benchmark, metric, series = NULL) {
  title <- switch(benchmark, missing = "Missing cell type", noise = "Noise", rare = "Rarity",
                  shift = SHIFT_TITLES[[series]])
  if (benchmark == "noise") {
    title <- switch(series, uniform = "Random noise (0.9-1.1)",
                    binary = "Random noise (0.8 or 1.2)")
  }
  if (benchmark == "missing" && metric %in% c("Pearson loss", "Delta RMSE")) {
    title <- "Missing cell type (difference)"
  }
  df <- if (nrow(metrics_summary)) {
    filter(metrics_summary, .data$benchmark == .env$benchmark,
           as.character(.data$metric) == .env$metric)
  } else tibble()
  if (benchmark %in% c("noise", "shift") && nrow(df)) {
    df <- filter(df, .data$series == .env$series)
  }
  ref <- if (benchmark == "rare" && metric == "Overall RMSE") {
    filter(rare_baseline, as.character(method) %in% visible_methods, is.finite(value)) %>%
      mutate(method = as.character(method))
  } else tibble(method = character(), value = numeric())
  if (!nrow(df)) {
    return(ggplot() + annotate("text", x = 0, y = 0, label = "No evaluable results yet") +
      labs(title = title, y = metric) + theme_bw(base_size = 12) +
      theme(plot.title = element_text(hjust = 0.5)))
  }
  if (!any(is.finite(df$mean))) {
    empty_label <- if (metric %in% c("Pearson loss", "Delta RMSE"))
      "No paired baseline results yet\nCheck baseline_issues" else "No evaluable results yet"
    return(ggplot() + annotate("text", x = 0, y = 0, label = empty_label) +
      labs(title = title, y = metric) + theme_void(base_size = 12))
  }
  if (benchmark == "missing") {
    labels <- sort(unique(df$missing_celltype))
    df$x <- match(df$missing_celltype, labels)
  }
  # Explicit NA rows keep unfinished conditions from being bridged by lines.
  # crossing() expands all levels of a factor, including absent methods.
  df$method <- as.character(df$method)
  grid <- distinct(df, condition, x) %>% tidyr::crossing(method = unique(df$method))
  df <- left_join(grid, df, by = c("condition", "x", "method")) %>% arrange(method, x)
  ribbon <- df %>% group_by(method) %>% arrange(x, .by_group = TRUE) %>%
    mutate(segment = cumsum(!is.finite(sd)),
           ribbon_group = interaction(method, segment, drop = TRUE)) %>%
    filter(is.finite(sd)) %>% ungroup() %>%
    mutate(ribbon_alpha = unname(SD_RIBBON_ALPHA_BY_METHOD[method]))
  p <- ggplot(df, aes(x, mean, colour = method, group = method))
  if (nrow(ribbon)) {
    # Draw the broad, pale bands first so they cannot wash out narrower bands.
    for (pale in c(TRUE, FALSE)) {
      band <- ribbon[(ribbon$method %in% PALE_SD_METHODS) == pale, , drop = FALSE]
      if (nrow(band)) p <- p + geom_ribbon(data = band,
        aes(ymin = lower, ymax = upper, fill = method, group = ribbon_group,
            alpha = ribbon_alpha), colour = NA, show.legend = FALSE)
    }
    p <- p + scale_fill_manual(values = plot_palette, guide = "none") +
      scale_alpha_identity(guide = "none")
  }
  # Identical keys across panels allow patchwork to collect exactly one guide,
  # even when a method has only finished some of the experiments.
  p <- p + geom_line(aes(linetype = method), linewidth = 0.8, na.rm = TRUE, show.legend = TRUE) +
    geom_point(aes(shape = method), size = 2, stroke = 0.7, na.rm = TRUE, show.legend = TRUE) +
    scale_colour_manual(values = plot_palette, limits = visible_methods,
                        breaks = visible_methods, drop = FALSE) +
    scale_shape_manual(values = METHOD_SHAPES[visible_methods], limits = visible_methods,
                       breaks = visible_methods, drop = FALSE) +
    scale_linetype_manual(values = METHOD_LINETYPES[visible_methods], limits = visible_methods,
                          breaks = visible_methods, drop = FALSE) +
    labs(title = title, x = NULL, y = metric, colour = NULL, shape = NULL, linetype = NULL) +
    theme_bw(base_size = 12) +
    theme(panel.grid.major.x = element_blank(), panel.grid.minor.x = element_blank(),
          panel.grid.minor.y = element_blank(),
          panel.grid.major.y = element_line(colour = "grey90", linewidth = 0.3),
          plot.title = element_text(hjust = 0.5, size = 13),
          axis.text = element_text(colour = "black", size = 10),
          legend.position = "bottom", legend.key.width = grid::unit(1.8, "lines")) +
    guides(colour = guide_legend(nrow = 2, byrow = TRUE),
           shape = guide_legend(nrow = 2, byrow = TRUE),
           linetype = guide_legend(nrow = 2, byrow = TRUE))
  if (nrow(ref)) {
    # Rarity baseline (no forced rare type), one dashed line per method.
    p <- p + geom_hline(data = ref, aes(yintercept = value, colour = method),
                        linetype = "dashed", linewidth = 0.45, show.legend = FALSE)
  }
  # RMSE-type metrics are in proportion units; each panel gets its own upper
  # limit because a 100% strong shift is far larger than 5-20% noise.
  if (metric %in% c("RMSE", "Overall RMSE", "Rare-type RMSE", "Rare-type MAE")) {
    upper <- max(c(RMSE_TICK_STEP, df$mean, df$upper, ref$value), na.rm = TRUE)
    step <- if (upper > 0.2) 0.05 else if (upper > 0.08) 0.02 else RMSE_TICK_STEP
    upper <- ceiling(upper / step) * step
    p <- p + scale_y_continuous(
      breaks = seq(0, upper, by = step),
      minor_breaks = seq(0, upper, by = step / 2),
      labels = scales::label_number(accuracy = RMSE_TICK_STEP),
      expand = expansion(mult = c(0, 0.025))) +
      coord_cartesian(ylim = c(0, upper))
  } else if (metric %in% c("Delta RMSE", "Pearson loss")) {
    step <- if (metric == "Delta RMSE") RMSE_TICK_STEP else 0.05
    bounds <- range(c(0, df$mean, df$lower, df$upper), na.rm = TRUE)
    bounds <- c(floor(bounds[1] / step), ceiling(bounds[2] / step)) * step
    if (diff(bounds) == 0) bounds <- bounds + c(-1, 1) * step
    p <- p + geom_hline(yintercept = 0, linetype = "dashed", colour = "grey35", linewidth = 0.5) +
      scale_y_continuous(breaks = seq(bounds[1], bounds[2], by = step),
        labels = scales::label_number(accuracy = 0.01),
        expand = expansion(mult = 0.04)) +
      coord_cartesian(ylim = bounds) + labs(y = if (metric == "Delta RMSE")
        "RMSE difference (missing - complete)" else "Pearson loss (complete - missing)")
  } else {
    p <- p + scale_y_continuous(breaks = seq(-1, 1, by = 0.1),
      minor_breaks = seq(-1, 1, by = 0.05), labels = scales::label_number(accuracy = 0.1),
      expand = expansion(mult = c(0, 0.025))) +
      coord_cartesian(ylim = c(pearson_lower, 1))
  }
  if (benchmark == "missing") {
    p <- p + scale_x_continuous(breaks = seq_along(labels), labels = function(x) {
      vapply(labels[x], function(s) paste(strwrap(s, width = 16), collapse = "\n"), character(1))
    }) + labs(x = "Cell type absent from reference") +
      theme(axis.text.x = element_text(angle = 40, hjust = 1))
  } else if (benchmark %in% c("noise", "shift")) {
    p <- p + scale_x_continuous(breaks = sort(unique(df$x)),
      labels = function(x) paste0(x, "%")) +
      labs(x = "Affected genes (0% = unchanged baseline)") +
      theme(axis.text.x = if (benchmark == "shift") element_text(angle = 45, hjust = 1) else element_text())
  } else {
    p <- p + scale_x_log10(breaks = sort(unique(df$x)), labels = function(x) paste0(x, "%")) +
      labs(x = "Rare cell-type proportion (log scale)") +
      theme(axis.text.x = element_text(angle = 45, hjust = 1))
  }
  p
}

# Rarity uses designated rare-type errors; Pearson is undefined for its fixed truth.
panels <- list(
  missing_pearson_loss = plot_panel("missing", "Pearson loss"),
  missing_delta_rmse = plot_panel("missing", "Delta RMSE"),
  noise_uniform_pearson = plot_panel("noise", "Pearson", "uniform"),
  noise_uniform_rmse = plot_panel("noise", "RMSE", "uniform"),
  noise_binary_pearson = plot_panel("noise", "Pearson", "binary"),
  noise_binary_rmse = plot_panel("noise", "RMSE", "binary"),
  rare_mae = plot_panel("rare", "Rare-type MAE"),
  rare_overall_rmse = plot_panel("rare", "Overall RMSE")
)
# Rows: paired missingness differences, uniform noise, binary noise, rarity.
p_grid <- (wrap_plots(panels, ncol = 2, nrow = 4, guides = "collect") +
  plot_annotation(tag_levels = "A")) &
  theme(legend.position = "bottom", plot.tag.position = "topleft",
        plot.tag = element_text(face = "bold", size = 14, hjust = 0))

# Cell-state shift: one row per strength, 0% = unchanged base test set.
shift_panels <- list(
  shift_weak_pearson = plot_panel("shift", "Pearson", "weak"),
  shift_weak_rmse = plot_panel("shift", "RMSE", "weak"),
  shift_medium_pearson = plot_panel("shift", "Pearson", "medium"),
  shift_medium_rmse = plot_panel("shift", "RMSE", "medium"),
  shift_strong_pearson = plot_panel("shift", "Pearson", "strong"),
  shift_strong_rmse = plot_panel("shift", "RMSE", "strong")
)
p_shift <- (wrap_plots(shift_panels, ncol = 2, nrow = 3, guides = "collect") +
  plot_annotation(tag_levels = "A")) &
  theme(legend.position = "bottom", plot.tag.position = "topleft",
        plot.tag = element_text(face = "bold", size = 14, hjust = 0))
plots <- list(grid = p_grid, shift = p_shift)

message("Evaluated ", nrow(metrics_runs), "/", nrow(prediction_files), " prediction files.")
if (nrow(metrics_runs)) {
  print(tibble::as_tibble(dplyr::count(metrics_runs, benchmark, method, name = "runs")), n = Inf)
}
if (nrow(skipped_results)) {
  message("Skipped ", nrow(skipped_results), " files; details are in skipped_results.")
  print(dplyr::count(skipped_results, benchmark, name = "skipped"))
  message("First issue: ", skipped_results$reason[1])
}
if (nrow(baseline_issues)) {
  message("Some missingness comparisons lack a usable complete-reference baseline; see baseline_issues.")
  print(tibble::as_tibble(baseline_issues), n = Inf)
}
message("Missingness RMSE includes the omitted type as zero prediction. ",
        "Delta RMSE = missing-reference RMSE - complete-reference (baseline_test) RMSE, paired by method. ",
        "Both use the base test truth and the full set of cell types. ",
        "Pearson loss = complete - missing on the same remaining types with defined correlations. ",
        "Positive differences indicate worse performance. ",
        "Absolute missingness scores remain available in metrics_runs.")
message("One run per condition: no SD ribbons are drawn.")
message("Noise and cell-state shift are plotted against the affected-gene percentage; ",
        "0% is the unchanged base test set (baseline_test).")
message("Rarity uses one designated rare-type prediction per sample (mean absolute error), plus the ",
        "overall RMSE across all cell types; dashed lines = rarity baseline without a forced rare type.")

new_export_directory <- function(root, date = Sys.Date()) {
  dir.create(root, recursive = TRUE, showWarnings = FALSE)
  if (!dir.exists(root)) stop("Cannot create export root: ", root)
  base <- file.path(root, paste0("plots_", format(date, "%Y-%m-%d")))
  number <- 0L
  repeat {
    candidate <- if (number == 0L) base else paste0(base, "_", number)
    # Creating the directory reserves it, even if two runs finish together.
    if (dir.create(candidate, showWarnings = FALSE)) return(candidate)
    if (!file.exists(candidate)) stop("Cannot create export directory: ", candidate)
    number <- number + 1L
  }
}

export_grid_plot <- function(plot, root = EXPORT_ROOT, name = "grid_plot",
                             height = FIG_HEIGHT, directory = new_export_directory(root)) {
  paths <- setNames(file.path(directory, paste0(name, ".", c("rds", "pdf", "tiff", "png"))),
                    c("rds", "pdf", "tiff", "png"))
  saveRDS(plot, paths[["rds"]])
  pdf_device <- if (capabilities("cairo")) grDevices::cairo_pdf else grDevices::pdf
  ggplot2::ggsave(paths[["pdf"]], plot = plot, device = pdf_device,
                  width = FIG_WIDTH, height = height, units = "in", bg = "white")
  tiff_device <- if (requireNamespace("ragg", quietly = TRUE)) ragg::agg_tiff else grDevices::tiff
  png_device <- if (requireNamespace("ragg", quietly = TRUE)) ragg::agg_png else grDevices::png
  ggplot2::ggsave(paths[["tiff"]], plot = plot, device = tiff_device,
                  width = FIG_WIDTH, height = height, units = "in", dpi = FIG_DPI,
                  compression = "lzw", bg = "white")
  ggplot2::ggsave(paths[["png"]], plot = plot, device = png_device,
                  width = FIG_WIDTH, height = height, units = "in", dpi = FIG_DPI,
                  bg = "white")
  if (any(!file.exists(paths) | file.size(paths) <= 0)) stop("Some plot exports failed in: ", directory)
  message(name, " exported to: ", directory)
  list(directory = directory, files = paths)
}

export_result <- export_grid_plot(p_grid)
export_dir <- export_result$directory
shift_export <- export_grid_plot(p_shift, name = "shift_plot", height = SHIFT_FIG_HEIGHT,
                                 directory = export_dir)
export_files <- c(export_result$files, setNames(shift_export$files, paste0("shift_", names(shift_export$files))))
# Headless Rscript runs export above without opening an implicit Rplots.pdf.
if (interactive()) { print(p_grid); print(p_shift) }
