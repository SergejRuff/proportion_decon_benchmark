#!/usr/bin/env Rscript
# =============================================================================
# QUASAR evidential configuration sweep, dense lambda edition
# -----------------------------------------------------------------------------
# Crosses five factors:
#
#   head_type     mean_evidence | softplus | adaptive_softplus | exp
#   supervision   dirichlet_nll | mse
#   regularizer   evidential | kl_uniform | log_evidence | none
#   reg_schedule  fraction | warmup | linear_normalized | constant
#   reg_lambda    0, 1e-4, 1e-3, 1e-2, 1e-1, 1, 1.5, 2.0 ... 10.0 by 0.5, 12, 15
#
# The lambda axis is now shared by all three penalties and spans five orders of
# magnitude, which is what makes a single grid usable even though the evidential
# term is O(Phi), the KL is O(log Gamma(a0)) and the log-evidence term is
# O(log a0): the range is wide enough to cover the scale difference. Set
# QUASAR_REG_NORMALIZE=1 to instead rescale each penalty to the running
# magnitude of the fit term, in which case lambda means the same thing
# everywhere and the useful range collapses to roughly 0.01 to 10.
#
# reg_lambda = 0 is mathematically identical to regularizer = "none", so all
# (penalty, 0) cells collapse onto one "none" configuration rather than
# training the same model three times.
#
# Every configuration is trained for N_EPOCHS epochs (default 80).
#
# REQUIRES the fixed QUASAR implementation (0809_quasar.R) with:
#   kl_target_removal default TRUE, exp_clamp default 4, NULL-resolved
#   lr / adam_eps / supervision_scale, reg_normalize, and per-member
#   final_pcc / final_a0 / collapsed diagnostics.
#
# CALIBRATION IS MEASURED EMPIRICALLY, NOT WITH A GAUSSIAN PICP CURVE.
# For each nominal level in NOMINAL (0.95, 0.90, 0.80) the quantiles of the
# posterior draws are taken directly and two numbers are recorded:
#
#   coverage  = fraction of true proportions falling inside [lower, upper]
#   width     = mean (upper - lower)
#
# for both the epistemic interval (CI, ensemble + bootstrap spread) and the
# predictive interval (PI, CI + Dirichlet aleatoric noise). The draw sets are
# computed ONCE per test set and re-quantiled at every nominal level.
#
# COLLAPSE. A configuration whose members end training with a near-zero
# correlation predicts something close to constant; wide intervals around a
# constant will happily "cover" 95% of the truth while being useless. Such
# configurations are trained, evaluated and stored, but are excluded from every
# ranking unless QUASAR_DROP_COLLAPSED=0, and are reported separately.
#
# Modes
#   Rscript quasar_edl_grid.R list         print the grid and a time estimate
#   Rscript quasar_edl_grid.R run          run this task's share of the grid
#   Rscript quasar_edl_grid.R <i>          run configuration i only
#   Rscript quasar_edl_grid.R aggregate    collect, rank, plot
#
# Under SLURM the array task id selects a round-robin share of the grid, so the
# array size need not match the grid size. Finished configurations are skipped,
# so the sweep is resumable.
# =============================================================================

rm(list = ls())
options(stringsAsFactors = FALSE)

suppressPackageStartupMessages({
  library(Matrix)
  library(ggplot2)
})

PROJ <- "/mnt/ceph-hdd/cold/nhr_ni_starter_26854/bulk_deconvolution"

quasar_files <- list.files(
  file.path(PROJ, "code/quasar_method/quasar_workflow/R"),
  full.names = TRUE
)
invisible(lapply(quasar_files, source))

source(file.path(PROJ,
  "code/quasar_method/quasar_workflow/data-raw/try_new_methods/0809_quasar.R"))

needed <- c("quasar_train", "quasar_predict", "normalize_bulks",
            "quasar_prop_metrics", "quasar_collect_members",
            "quasar_sample_compositions", "quasar_align_genes")
for (fn in needed)
  if (!exists(fn, mode = "function"))
    stop("The sourced QUASAR workflow does not define `", fn, "()`.")

HAS_DIAGNOSTICS <- exists("quasar_member_diagnostics", mode = "function")
if (!HAS_DIAGNOSTICS)
  message("Note: quasar_member_diagnostics() is unavailable; collapse flags ",
          "will be derived from the training history instead.")

set.seed(0)


# =============================================================================
# 1. Settings
# =============================================================================

env_chr <- function(key, default) {
  v <- Sys.getenv(key, unset = NA_character_)
  if (is.na(v) || !nzchar(v)) default else v
}
env_num <- function(key, default) {
  v <- suppressWarnings(as.numeric(env_chr(key, NA_character_)))
  if (is.na(v)) default else v
}
env_int <- function(key, default) as.integer(env_num(key, default))
env_lgl <- function(key, default) {
  v <- tolower(env_chr(key, NA_character_))
  if (is.na(v)) default else v %in% c("1", "true", "yes", "y")
}
env_vec <- function(key, default) {
  v <- env_chr(key, NA_character_)
  if (is.na(v)) default else trimws(strsplit(v, ",")[[1]])
}
#' NULL when unset, so the implementation's own default applies.
env_opt_num <- function(key) {
  v <- suppressWarnings(as.numeric(env_chr(key, NA_character_)))
  if (is.na(v)) NULL else v
}

DATA_DIR <- file.path(PROJ, "data/data_derived/dengue/train_test_split")
OUT_BASE <- env_chr("QUASAR_EDL_OUTPUT", file.path(PROJ, "output/quasar_edl_grid"))

RES_DIR  <- file.path(OUT_BASE, "results")
TSV_DIR  <- file.path(OUT_BASE, "tables")
PLOT_DIR <- file.path(OUT_BASE, "plots")
LOG_DIR  <- file.path(OUT_BASE, "logs")
for (d in c(OUT_BASE, RES_DIR, TSV_DIR, PLOT_DIR, LOG_DIR))
  dir.create(d, recursive = TRUE, showWarnings = FALSE)

# --- training ----------------------------------------------------------------
N_EPOCHS         <- env_int("QUASAR_N_EPOCHS", 80L)
N_ENSEMBLE       <- env_int("QUASAR_N_ENSEMBLE", 3L)
RETRAIN_FRACTION <- env_num("QUASAR_RETRAIN_FRACTION", 0.30)
BATCH_SIZE       <- env_int("QUASAR_BATCH_SIZE", 64L)
TRAIN_SEED       <- env_int("QUASAR_TRAIN_SEED", 1L)
WARMUP_EPOCHS    <- env_int("QUASAR_WARMUP_EPOCHS", 10L)
TRAIN_VERBOSE    <- env_int("QUASAR_TRAIN_VERBOSE", 1L)

# NULL keeps the per-supervision defaults from the implementation
# (lr 1e-4 / eps 1e-7 / scale 1 for the NLL, 1e-3 / 1e-8 / K for the MSE).
LR                <- env_opt_num("QUASAR_LR")
ADAM_EPS          <- env_opt_num("QUASAR_ADAM_EPS")
SUPERVISION_SCALE <- env_opt_num("QUASAR_SUPERVISION_SCALE")

KL_TARGET_REMOVAL <- env_lgl("QUASAR_KL_TARGET_REMOVAL", TRUE)
REG_NORMALIZE     <- env_lgl("QUASAR_REG_NORMALIZE", FALSE)
EXP_CLAMP         <- env_num("QUASAR_EXP_CLAMP", 4)
COLLAPSE_PCC      <- env_num("QUASAR_COLLAPSE_PCC", 0.3)
DROP_COLLAPSED    <- env_lgl("QUASAR_DROP_COLLAPSED", TRUE)

# --- evaluation --------------------------------------------------------------
NOMINAL        <- as.numeric(env_vec("QUASAR_NOMINAL", c("0.95", "0.90", "0.80")))
COVERAGE_TOL   <- env_num("QUASAR_COVERAGE_TOL", 0.02)
EVAL_N_SAMPLES <- env_int("QUASAR_EVAL_N_SAMPLES", 300L)
EVAL_N_SIM     <- env_int("QUASAR_EVAL_N_SIM", 2000L)
EVAL_SEED      <- env_int("QUASAR_EVAL_SEED", 99L)
RARE_QUANTILE  <- env_num("QUASAR_RARE_QUANTILE", 1 / 3)
OVERWRITE      <- env_lgl("QUASAR_OVERWRITE", FALSE)

MINUTES_PER_CONFIG <- env_num("QUASAR_MINUTES_PER_CONFIG", 6)

# --- grid --------------------------------------------------------------------
# blocks = dense lambda curve + head/loss screen + schedule screen (default)
# full   = complete cross of all five factors (thousands of runs; check `list`)
GRID_MODE <- env_chr("QUASAR_GRID_MODE", "blocks")

HEADS  <- env_vec("QUASAR_HEADS",
                  c("mean_evidence", "softplus", "adaptive_softplus", "exp"))
SUPS   <- env_vec("QUASAR_SUPERVISION", c("dirichlet_nll", "mse"))
REGS   <- env_vec("QUASAR_REGULARIZERS",
                  c("evidential", "kl_uniform", "log_evidence", "none"))
SCHEDS <- env_vec("QUASAR_SCHEDULES",
                  c("fraction", "warmup", "linear_normalized", "constant"))

#' The dense lambda axis, shared by every penalty:
#'   0, 1e-4, 1e-3, 1e-2, 1e-1, 1, 1.5, then 2.0 to 10.0 in steps of 0.5,
#'   then 12 and 15.  (26 values; lambda = 0 collapses onto "none".)
LAMBDA_FULL <- sort(unique(as.numeric(env_vec(
  "QUASAR_LAMBDA_FULL",
  as.character(c(0, 1e-4, 1e-3, 1e-2, 1e-1, 1, 1.5, seq(2, 10, by = 0.5), 12, 15))
))))

#' Coarse subset used wherever the dense axis would be unaffordable (the
#' head/loss and schedule screens).
LAMBDA_COARSE <- sort(unique(as.numeric(env_vec(
  "QUASAR_LAMBDA_COARSE", c("0.1", "1", "5")))))

# Reference cell for the screening blocks.
BASE_HEAD  <- env_chr("QUASAR_BASE_HEAD", "mean_evidence")
BASE_SUP   <- env_chr("QUASAR_BASE_SUPERVISION", "dirichlet_nll")
BASE_SCHED <- env_chr("QUASAR_BASE_SCHEDULE", "fraction")

# The shifted parameterization only makes sense for the scalar evidence head;
# the per-class heads are run unshifted. Recorded per configuration so the
# choice stays visible. QUASAR_EVIDENCE_SHIFT forces one value for all heads.
EVIDENCE_SHIFT_BY_HEAD <- c(mean_evidence = 1.0, softplus = 0.0,
                            adaptive_softplus = 0.0, exp = 0.0)
EVIDENCE_SHIFT_FORCED <- env_opt_num("QUASAR_EVIDENCE_SHIFT")


log_msg <- function(fmt, ...) {
  message("[", format(Sys.time(), "%H:%M:%S"), "] ", sprintf(fmt, ...))
}


# =============================================================================
# 2. The configuration grid
# =============================================================================

cell <- function(h, s, r, sc, lam) {
  # lambda = 0 is the same model as no penalty at all: fold it onto "none".
  if (lam == 0) return(data.frame(head_type = h, supervision = s,
                                  regularizer = "none",
                                  reg_schedule = "constant", reg_lambda = 0))
  if (identical(r, "none")) return(data.frame(head_type = h, supervision = s,
                                              regularizer = "none",
                                              reg_schedule = "constant",
                                              reg_lambda = 0))
  data.frame(head_type = h, supervision = s, regularizer = r,
             reg_schedule = sc, reg_lambda = lam)
}

make_cells <- function(heads, sups, regs, scheds, lambdas) {
  out <- list()
  for (h in heads) for (s in sups) for (r in regs) {
    if (identical(r, "none")) {
      out[[length(out) + 1L]] <- cell(h, s, "none", "constant", 0)
      next
    }
    for (sc in scheds) for (lam in lambdas)
      out[[length(out) + 1L]] <- cell(h, s, r, sc, lam)
  }
  do.call(rbind, out)
}

build_grid <- function(mode = GRID_MODE) {

  if (identical(mode, "full")) {
    g <- make_cells(HEADS, SUPS, REGS, SCHEDS, LAMBDA_FULL)

  } else if (identical(mode, "blocks")) {
    # Block A - the dense lambda curve. Reference head, supervision and
    #           schedule; every penalty across the full lambda axis. This is
    #           what answers "how much regularization, and does coverage keep
    #           climbing".
    a <- make_cells(BASE_HEAD, BASE_SUP, REGS, BASE_SCHED, LAMBDA_FULL)

    # Block B - head x supervision x penalty at a coarse lambda. Answers
    #           "which head and which loss", with the annealing fixed.
    b <- make_cells(HEADS, SUPS, REGS, BASE_SCHED, LAMBDA_COARSE)

    # Block C - the annealing schedules, at the reference head and supervision.
    #           Kept separate so the schedule comparison is not confounded with
    #           the head, which is what went wrong in the previous sweep.
    other_scheds <- setdiff(SCHEDS, BASE_SCHED)
    cc <- if (length(other_scheds))
      make_cells(BASE_HEAD, BASE_SUP, setdiff(REGS, "none"),
                 other_scheds, LAMBDA_COARSE) else NULL

    g <- do.call(rbind, Filter(Negate(is.null), list(a, b, cc)))

  } else {   # custom: whatever the environment says, fully crossed
    g <- make_cells(HEADS, SUPS, REGS, SCHEDS, LAMBDA_FULL)
  }

  key <- paste(g$head_type, g$supervision, g$regularizer,
               g$reg_schedule, sprintf("%.6g", g$reg_lambda), sep = "|")
  g <- g[!duplicated(key), , drop = FALSE]
  g <- g[order(g$regularizer, g$head_type, g$supervision,
               g$reg_schedule, g$reg_lambda), , drop = FALSE]

  g$evidence_shift <- if (!is.null(EVIDENCE_SHIFT_FORCED))
    rep(EVIDENCE_SHIFT_FORCED, nrow(g))
  else unname(EVIDENCE_SHIFT_BY_HEAD[g$head_type])
  g$evidence_shift[is.na(g$evidence_shift)] <- 0

  g$config_id <- seq_len(nrow(g))
  g$tag <- sprintf("cfg%04d_h-%s_s-%s_r-%s_sch-%s_lam-%s",
                   g$config_id, g$head_type, g$supervision, g$regularizer,
                   g$reg_schedule, format(g$reg_lambda, trim = TRUE,
                                          scientific = FALSE))
  g$tag <- gsub("[^A-Za-z0-9._-]", "", g$tag)
  rownames(g) <- NULL
  g
}

GRID <- build_grid()

print_grid <- function(g = GRID) {
  n_tasks <- suppressWarnings(as.integer(Sys.getenv("SLURM_ARRAY_TASK_COUNT", "")))
  cat(sprintf("\nGrid mode: %s | %d configuration(s) | %d epochs | ensemble %d\n",
              GRID_MODE, nrow(g), N_EPOCHS, N_ENSEMBLE))
  cat(sprintf("Estimated GPU time at %.1f min/config: %.1f h total",
              MINUTES_PER_CONFIG, nrow(g) * MINUTES_PER_CONFIG / 60))
  if (!is.na(n_tasks) && n_tasks > 0)
    cat(sprintf(", %.1f h per task with %d tasks",
                nrow(g) * MINUTES_PER_CONFIG / 60 / n_tasks, n_tasks))
  cat("\n\n")
  print(g[, c("config_id", "head_type", "supervision", "regularizer",
              "reg_schedule", "reg_lambda", "evidence_shift")], row.names = FALSE)
  cat("\nFactor levels present:\n")
  for (f in c("head_type", "supervision", "regularizer", "reg_schedule"))
    cat(sprintf("  %-13s %s\n", f, paste(sort(unique(g[[f]])), collapse = ", ")))
  cat(sprintf("  %-13s %s\n", "reg_lambda",
              paste(format(sort(unique(g$reg_lambda)), trim = TRUE,
                           scientific = FALSE), collapse = ", ")))
  cat(sprintf("\nlambda axis (dense) : %d value(s)\n", length(LAMBDA_FULL)))
  cat(sprintf("lambda axis (coarse): %s\n",
              paste(LAMBDA_COARSE, collapse = ", ")))
  cat(sprintf("kl_target_removal=%s | reg_normalize=%s | exp_clamp=%g\n",
              KL_TARGET_REMOVAL, REG_NORMALIZE, EXP_CLAMP))
  invisible(g)
}


# =============================================================================
# 3. Data loading
# =============================================================================

find_dir <- function(base, candidates) {
  for (cnd in candidates) {
    p <- file.path(base, cnd)
    if (dir.exists(p) && length(list.files(p, pattern = "\\.rds$", ignore.case = TRUE)))
      return(p)
  }
  hits <- list.dirs(base, recursive = TRUE)
  hits <- hits[basename(hits) %in% basename(candidates)]
  hits <- hits[vapply(hits, function(p)
    length(list.files(p, pattern = "\\.rds$", ignore.case = TRUE)) > 0, logical(1))]
  if (length(hits)) return(hits[1])
  stop("Could not locate any of: ", paste(candidates, collapse = ", "), " under ", base)
}

get_slot <- function(obj, candidates) {
  hit <- intersect(candidates, names(obj))
  if (length(hit)) obj[[hit[1]]] else NULL
}

as_bulk <- function(x, label) {
  e <- get_slot(x, c("bulk_expression_profiles", "bulk", "expression"))
  g <- get_slot(x, c("ground_truth_proportions", "gt_prop", "gt", "proportions"))
  if (is.null(e) || is.null(g))
    stop(label, ": needs bulk_expression_profiles and ground_truth_proportions")
  e <- as.matrix(e); g <- as.matrix(g)
  if (nrow(g) != ncol(e) && ncol(g) == ncol(e)) g <- t(g)
  if (nrow(g) != ncol(e)) stop(label, ": sample counts differ")
  if (is.null(colnames(e))) colnames(e) <- paste0(label, "_s", seq_len(ncol(e)))
  rownames(g) <- colnames(e)
  m <- rowSums(g)
  if (any(m <= 0)) stop(label, ": zero-mass composition")
  list(expr = e, gt = g / m)
}

subsample_stratified <- function(gt, n_keep, seed) {
  N <- nrow(gt)
  if (N <= n_keep) return(seq_len(N))
  set.seed(seed)
  strat <- max.col(gt, ties.method = "first")
  idx <- unlist(lapply(split(seq_len(N), strat), function(ii) {
    k <- max(1L, round(n_keep * length(ii) / N))
    if (length(ii) <= k) ii else sample(ii, k)
  }), use.names = FALSE)
  if (length(idx) > n_keep) idx <- sample(idx, n_keep)
  sort(idx)
}

load_panel <- function() {
  train_dir <- find_dir(DATA_DIR, c("train", "pseudobulk/train"))
  test_dir  <- find_dir(DATA_DIR, c("test", "pseudobulk/test"))
  log_msg("train dir: %s", train_dir)
  log_msg("test  dir: %s", test_dir)

  tf <- list.files(train_dir, pattern = "\\.rds$", ignore.case = TRUE, full.names = TRUE)
  if (!length(tf)) stop("No training RDS in ", train_dir)
  log_msg("training file: %s", basename(tf[1]))
  train <- as_bulk(readRDS(tf[1]), "train")
  log_msg("train: %d genes x %d samples, %d cell types",
          nrow(train$expr), ncol(train$expr), ncol(train$gt))

  files <- sort(list.files(test_dir, pattern = "\\.rds$", ignore.case = TRUE,
                           full.names = TRUE))
  if (!length(files)) stop("No test RDS in ", test_dir)
  log_msg("test sets: %d", length(files))

  panel <- lapply(seq_along(files), function(i) {
    nm <- tools::file_path_sans_ext(basename(files[i]))
    b  <- as_bulk(readRDS(files[i]), nm)
    idx <- subsample_stratified(b$gt, EVAL_N_SAMPLES, EVAL_SEED + i)
    out <- list(name = nm,
                expr = b$expr[, idx, drop = FALSE],
                gt   = b$gt[idx, , drop = FALSE])
    rm(b); gc(verbose = FALSE)
    out
  })
  names(panel) <- vapply(panel, function(p) p$name, character(1))
  list(train = train, panel = panel)
}

build_space <- function(dat) {
  train <- dat$train
  panel <- dat$panel
  cts   <- colnames(train$gt)

  shared <- Reduce(intersect, c(list(rownames(train$expr)),
                                lapply(panel, function(p) rownames(p$expr))))
  if (length(shared) < 2L) stop("Fewer than two genes shared between train and test")
  log_msg("shared genes: %d", length(shared))

  pooled <- do.call(cbind, lapply(panel, function(p) p$expr[shared, , drop = FALSE]))
  norm <- normalize_bulks(train$expr[shared, , drop = FALSE], pooled)
  rm(pooled); gc(verbose = FALSE)
  log_msg("genes after variance filtering: %d", length(norm$genes))

  offs <- cumsum(c(0L, vapply(panel, function(p) ncol(p$expr), integer(1))))
  test_norm <- lapply(seq_along(panel), function(i)
    norm$target_norm[, (offs[i] + 1L):offs[i + 1L], drop = FALSE])
  names(test_norm) <- names(panel)

  for (i in seq_along(panel)) {
    g <- panel[[i]]$gt
    miss <- setdiff(cts, colnames(g))
    if (length(miss))
      stop("Test set ", names(panel)[i], " missing cell type(s): ",
           paste(miss, collapse = ", "))
    panel[[i]]$gt <- g[, cts, drop = FALSE]
    panel[[i]]$expr <- NULL
  }
  gc(verbose = FALSE)

  list(pseudobulk_norm = norm$pseudobulk_norm, ground_truth = train$gt,
       test_norm = test_norm, panel = panel, celltypes = cts, genes = norm$genes)
}


# =============================================================================
# 4. Empirical interval evaluation
# =============================================================================

quantile_bands <- function(draws, level) {
  lo_p <- (1 - level) / 2
  qgrab <- function(p) apply(draws, c(2, 3), stats::quantile, probs = p, names = FALSE)
  list(lower = qgrab(lo_p), upper = qgrab(1 - lo_p))
}

containment <- function(lower, upper, gt) {
  ok  <- is.finite(lower) & is.finite(upper) & is.finite(gt)
  ins <- gt >= lower & gt <= upper
  ins[!ok] <- FALSE
  list(overall = mean(ins),
       by_ct   = colMeans(ins),
       n_in    = sum(ins),
       n_total = length(ins))
}

#' Members, point estimate and both draw sets for one test matrix.
posterior_draws <- function(model, bulk, n_sim, seed) {
  set.seed(seed)
  bulk <- quasar_align_genes(model, bulk)
  mem  <- quasar_collect_members(model$members, bulk, model$celltypes)
  mem_rt <- if (length(model$members_retrained))
    quasar_collect_members(model$members_retrained, bulk, model$celltypes) else NULL
  M <- length(mem$pred)
  P <- Reduce(`+`, mem$pred) / M

  rt <- if (!is.null(mem_rt)) mem_rt$pred else NULL
  ci_draws <- quasar_sample_compositions(mem$pred, rt, mem$a0, mem$dirvar,
                                         n_sim = n_sim, aleatoric = FALSE)
  pi_draws <- quasar_sample_compositions(mem$pred, rt, mem$a0, mem$dirvar,
                                         n_sim = n_sim, aleatoric = TRUE)
  list(point = P, ci_draws = ci_draws, pi_draws = pi_draws,
       mean_a0 = mean(vapply(mem$a0, mean, numeric(1))), n_members = M)
}

evaluate_one <- function(model, bulk, gt, label) {

  post <- posterior_draws(model, bulk, EVAL_N_SIM, EVAL_SEED)
  s <- rownames(gt); k <- colnames(gt)
  P <- post$point[s, k, drop = FALSE]

  if (any(!is.finite(P)))
    stop("Non-finite predictions for ", label)

  # --- point performance (level independent) --------------------------------
  pm   <- suppressMessages(quasar_prop_metrics(P, gt))
  ab   <- colMeans(gt)
  rare <- names(ab)[ab <= stats::quantile(ab, RARE_QUANTILE)]
  err  <- P - gt

  perf <- data.frame(
    dataset      = label,
    n_samples    = nrow(gt),
    n_members    = post$n_members,
    rmse         = sqrt(mean(err^2)),
    mae          = mean(abs(err)),
    rmse_mean_ct = mean(pm$cell_type_rmse),
    pearson      = mean(pm$pearson_celltype_cor),
    spearman     = mean(pm$spearman_celltype_cor),
    nmae         = mean(pm$cell_type_nmae),
    jsd          = mean(pm$per_sample_jsd),
    rmse_rare    = sqrt(mean(err[, rare, drop = FALSE]^2)),
    pearson_rare = mean(pm$pearson_celltype_cor[rare]),
    mean_a0      = post$mean_a0,
    pred_sd      = mean(apply(P, 2, stats::sd)),
    stringsAsFactors = FALSE)

  # --- empirical coverage and width at every nominal level ------------------
  cov_rows <- list(); ct_rows <- list()
  for (q in NOMINAL) {
    for (iv in c("PI", "CI")) {
      d  <- if (iv == "PI") post$pi_draws else post$ci_draws
      bd <- quantile_bands(d, q)
      lo <- bd$lower; hi <- bd$upper
      dimnames(lo) <- dimnames(hi) <- dimnames(post$point)
      lo <- lo[s, k, drop = FALSE]; hi <- hi[s, k, drop = FALSE]

      cc    <- containment(lo, hi, gt)
      width <- hi - lo

      cov_rows[[length(cov_rows) + 1L]] <- data.frame(
        dataset        = label,
        interval       = iv,
        nominal        = q,
        coverage       = cc$overall,
        coverage_err   = cc$overall - q,
        abs_cov_err    = abs(cc$overall - q),
        n_inside       = cc$n_in,
        n_total        = cc$n_total,
        width          = mean(width, na.rm = TRUE),
        width_median   = stats::median(width, na.rm = TRUE),
        coverage_rare  = mean(cc$by_ct[rare]),
        width_rare     = mean(width[, rare, drop = FALSE], na.rm = TRUE),
        stringsAsFactors = FALSE)

      if (iv == "PI")
        ct_rows[[length(ct_rows) + 1L]] <- data.frame(
          dataset   = label, nominal = q, cell_type = k,
          abundance = as.numeric(ab),
          coverage  = as.numeric(cc$by_ct[k]),
          width     = as.numeric(colMeans(width)[k]),
          rmse      = as.numeric(pm$cell_type_rmse[k]),
          nmae      = as.numeric(pm$cell_type_nmae[k]),
          pearson   = as.numeric(pm$pearson_celltype_cor[k]),
          spearman  = as.numeric(pm$spearman_celltype_cor[k]),
          jsd       = as.numeric(pm$per_celltype_jsd[k]),
          rare      = k %in% rare,
          stringsAsFactors = FALSE, row.names = NULL)
    }
  }

  rm(post); gc(verbose = FALSE)
  list(perf     = perf,
       coverage = do.call(rbind, cov_rows),
       by_ct    = do.call(rbind, ct_rows))
}


# =============================================================================
# 5. Running one configuration
# =============================================================================

cfg_columns <- function(cfg) {
  data.frame(config_id = cfg$config_id, tag = cfg$tag,
             head_type = cfg$head_type, supervision = cfg$supervision,
             regularizer = cfg$regularizer, reg_schedule = cfg$reg_schedule,
             reg_lambda = cfg$reg_lambda, evidence_shift = cfg$evidence_shift,
             stringsAsFactors = FALSE)
}

#' Collapse flags, from the implementation when available and from the loss
#' history otherwise.
member_summary <- function(model) {
  if (HAS_DIAGNOSTICS) {
    d <- tryCatch(quasar_member_diagnostics(model), error = function(e) NULL)
    if (!is.null(d) && nrow(d)) {
      dm <- d[d$kind == "member", , drop = FALSE]
      return(list(table = d,
                  final_pcc = mean(dm$final_pcc, na.rm = TRUE),
                  final_a0  = mean(dm$final_a0,  na.rm = TRUE),
                  n_collapsed = sum(dm$collapsed, na.rm = TRUE),
                  n_members = nrow(dm)))
    }
  }
  tail_mean <- function(v, n = 50L) {
    v <- v[is.finite(v)]
    if (!length(v)) NA_real_ else mean(utils::tail(v, n))
  }
  pcc <- vapply(model$members, function(m) tail_mean(m$loss_histories$pcc), numeric(1))
  a0  <- vapply(model$members, function(m) tail_mean(m$loss_histories$a0_mean), numeric(1))
  list(table = data.frame(member = names(model$members), kind = "member",
                          final_pcc = pcc, final_a0 = a0,
                          collapsed = is.finite(pcc) & pcc < COLLAPSE_PCC,
                          stringsAsFactors = FALSE, row.names = NULL),
       final_pcc = mean(pcc, na.rm = TRUE), final_a0 = mean(a0, na.rm = TRUE),
       n_collapsed = sum(is.finite(pcc) & pcc < COLLAPSE_PCC),
       n_members = length(pcc))
}

run_config <- function(cfg, space) {

  out_file <- file.path(RES_DIR, paste0(cfg$tag, ".rds"))
  if (file.exists(out_file) && !isTRUE(OVERWRITE)) {
    log_msg("%s already done, skipping", cfg$tag)
    return(invisible(NULL))
  }

  log_msg("=== [%d/%d] %s ===", cfg$config_id, nrow(GRID), cfg$tag)
  log_msg("    head=%s sup=%s reg=%s sched=%s lambda=%g shift=%g",
          cfg$head_type, cfg$supervision, cfg$regularizer,
          cfg$reg_schedule, cfg$reg_lambda, cfg$evidence_shift)

  t0 <- Sys.time()
  model <- tryCatch(
    withCallingHandlers(
      quasar_train(
        pseudobulk   = space$pseudobulk_norm,
        ground_truth = space$ground_truth,
        n_epochs     = N_EPOCHS,
        n_ensemble   = N_ENSEMBLE,
        retrain_fraction = RETRAIN_FRACTION,
        batch_size   = BATCH_SIZE,
        lr           = LR,
        adam_eps     = ADAM_EPS,
        supervision_scale = SUPERVISION_SCALE,
        supervision  = cfg$supervision,
        regularizer  = cfg$regularizer,
        reg_schedule = cfg$reg_schedule,
        reg_lambda   = cfg$reg_lambda,
        reg_warmup_epochs = WARMUP_EPOCHS,
        kl_target_removal = KL_TARGET_REMOVAL,
        reg_normalize = REG_NORMALIZE,
        head_type    = cfg$head_type,
        exp_clamp    = EXP_CLAMP,
        evidence_shift = cfg$evidence_shift,
        collapse_pcc = COLLAPSE_PCC,
        ci           = max(NOMINAL),
        n_sim        = EVAL_N_SIM,
        seed         = TRAIN_SEED,
        verbose      = TRAIN_VERBOSE,
        keep_training_data = FALSE),
      warning = function(w) {
        log_msg("    warning: %s", conditionMessage(w))
        invokeRestart("muffleWarning")
      }),
    error = function(e) e)

  train_secs <- as.numeric(difftime(Sys.time(), t0, units = "secs"))

  if (inherits(model, "error")) {
    log_msg("    TRAINING FAILED: %s", conditionMessage(model))
    res <- list(config = cfg_columns(cfg), status = "train_failed",
                message = conditionMessage(model), train_seconds = train_secs)
    saveRDS(res, out_file)
    return(invisible(res))
  }
  log_msg("    training done in %.1f min", train_secs / 60)

  ms <- member_summary(model)
  log_msg("    final PCC %.3f | mean a0 %.1f | collapsed %d/%d",
          ms$final_pcc, ms$final_a0, ms$n_collapsed, ms$n_members)

  # Divergence guard: a run whose members all ended non-finite cannot be scored.
  last_loss <- vapply(model$members, function(m) {
    h <- m$loss_histories$total_loss
    if (length(h)) h[[length(h)]] else NA_real_
  }, numeric(1))
  if (all(!is.finite(last_loss))) {
    log_msg("    DIVERGED: every member ended on a non-finite loss")
    res <- list(config = cfg_columns(cfg), status = "diverged",
                message = "non-finite training loss", train_seconds = train_secs,
                members = ms$table)
    saveRDS(res, out_file)
    rm(model); gc(verbose = FALSE)
    return(invisible(res))
  }

  perfs <- covs <- cts <- list()
  status <- "ok"; message_txt <- ""

  for (i in seq_along(space$panel)) {
    nm <- space$panel[[i]]$name
    ev <- tryCatch(
      evaluate_one(model, space$test_norm[[i]], space$panel[[i]]$gt, nm),
      error = function(e) e)
    if (inherits(ev, "error")) {
      log_msg("    eval failed on %s: %s", nm, conditionMessage(ev))
      status <- "eval_failed"; message_txt <- conditionMessage(ev)
      next
    }
    perfs[[length(perfs) + 1L]] <- ev$perf
    covs[[length(covs) + 1L]]   <- ev$coverage
    cts[[length(cts) + 1L]]     <- ev$by_ct

    pi_top <- ev$coverage[ev$coverage$interval == "PI" &
                          abs(ev$coverage$nominal - max(NOMINAL)) < 1e-9, ]
    log_msg("    %-26s rmse %.4f  pearson %.3f  jsd %.4f  cov@%.2f %.3f (w %.4f)",
            nm, ev$perf$rmse, ev$perf$pearson, ev$perf$jsd,
            max(NOMINAL), pi_top$coverage[1], pi_top$width[1])
    rm(ev); gc(verbose = FALSE)
  }

  if (!length(perfs)) {
    res <- list(config = cfg_columns(cfg), status = "eval_failed",
                message = message_txt, train_seconds = train_secs,
                members = ms$table)
    saveRDS(res, out_file)
    rm(model); gc(verbose = FALSE)
    return(invisible(res))
  }

  cc <- cfg_columns(cfg)
  cc$collapsed   <- ms$n_collapsed > 0
  cc$n_collapsed <- ms$n_collapsed
  cc$final_pcc   <- ms$final_pcc
  cc$final_a0    <- ms$final_a0
  bind_cfg <- function(df) cbind(cc[rep(1, nrow(df)), , drop = FALSE], df,
                                 row.names = NULL)

  res <- list(
    config        = cc,
    status        = status,
    message       = message_txt,
    train_seconds = train_secs,
    members       = ms$table,
    per_dataset   = bind_cfg(do.call(rbind, perfs)),
    coverage      = bind_cfg(do.call(rbind, covs)),
    per_celltype  = bind_cfg(do.call(rbind, cts)),
    loss_tail     = vapply(model$members, function(m) {
      h <- m$loss_histories$total_loss
      if (length(h)) mean(utils::tail(h, 50)) else NA_real_
    }, numeric(1)),
    settings = list(n_epochs = N_EPOCHS, n_ensemble = N_ENSEMBLE,
                    nominal = NOMINAL, n_sim = EVAL_N_SIM,
                    eval_n_samples = EVAL_N_SAMPLES,
                    train_seed = TRAIN_SEED,
                    kl_target_removal = KL_TARGET_REMOVAL,
                    reg_normalize = REG_NORMALIZE,
                    exp_clamp = EXP_CLAMP,
                    n_genes = length(space$genes),
                    celltypes = space$celltypes,
                    train_args = model$train_args))

  saveRDS(res, out_file)
  write.table(res$coverage, file.path(TSV_DIR, paste0(cfg$tag, "_coverage.tsv")),
              sep = "\t", quote = FALSE, row.names = FALSE)
  write.table(res$per_dataset, file.path(TSV_DIR, paste0(cfg$tag, "_performance.tsv")),
              sep = "\t", quote = FALSE, row.names = FALSE)
  log_msg("wrote %s", out_file)

  rm(model); gc(verbose = FALSE)
  invisible(res)
}


# =============================================================================
# 6. Aggregation, ranking and factor effects
# =============================================================================

save_plot <- function(p, name, w = 9, h = 6) {
  ggsave(file.path(PLOT_DIR, paste0(name, ".pdf")), p, width = w, height = h,
         device = "pdf")
  tif <- file.path(PLOT_DIR, paste0(name, ".tif"))
  ok <- tryCatch({
    ggsave(tif, p, width = w, height = h, dpi = 300, device = "tiff",
           compression = "lzw"); TRUE
  }, error = function(e) FALSE)
  if (!ok) tryCatch(ggsave(tif, p, width = w, height = h, dpi = 300, device = "tiff"),
                    error = function(e) NULL)
  invisible(p)
}

group_mean <- function(df, by, cols) {
  keys <- interaction(df[by], drop = TRUE, sep = "\r")
  out <- do.call(rbind, lapply(split(df, keys), function(d) {
    head_row <- d[1, by, drop = FALSE]
    m <- lapply(cols, function(cn) mean(d[[cn]], na.rm = TRUE))
    s <- lapply(cols, function(cn) stats::sd(d[[cn]], na.rm = TRUE))
    names(m) <- cols; names(s) <- paste0(cols, "_sd")
    cbind(head_row, as.data.frame(m), as.data.frame(s),
          n_datasets = nrow(d), row.names = NULL)
  }))
  rownames(out) <- NULL
  out
}

#' Marginal mean of each metric at each level of each factor.
factor_effects <- function(df, factors, metrics) {
  out <- list()
  for (f in factors) {
    if (!f %in% names(df)) next
    lv <- df[[f]]
    if (length(unique(lv)) < 2L) next
    for (m in metrics) {
      if (!m %in% names(df)) next
      agg <- do.call(rbind, lapply(split(df[[m]], lv), function(v)
        data.frame(mean = mean(v, na.rm = TRUE),
                   sd = stats::sd(v, na.rm = TRUE),
                   n = sum(is.finite(v)))))
      out[[length(out) + 1L]] <- data.frame(
        factor = f, level = rownames(agg), metric = m,
        mean = agg$mean, sd = agg$sd, n = agg$n,
        stringsAsFactors = FALSE, row.names = NULL)
    }
  }
  do.call(rbind, out)
}

#' Share of variance in each metric attributable to each factor.
variance_explained <- function(df, factors, metrics) {
  fs <- factors[vapply(factors, function(f)
    f %in% names(df) && length(unique(df[[f]])) > 1L, logical(1))]
  if (!length(fs)) return(NULL)
  out <- list()
  for (m in metrics) {
    if (!m %in% names(df) || !any(is.finite(df[[m]]))) next
    d <- df
    for (f in fs) d[[f]] <- factor(d[[f]])
    fml <- stats::as.formula(paste(m, "~", paste(fs, collapse = " + ")))
    fit <- tryCatch(stats::aov(fml, data = d), error = function(e) NULL)
    if (is.null(fit)) next
    tb <- tryCatch(summary(fit)[[1]], error = function(e) NULL)
    if (is.null(tb)) next
    ss <- tb[["Sum Sq"]]
    out[[length(out) + 1L]] <- data.frame(
      metric = m, term = trimws(rownames(tb)), sum_sq = ss,
      pct_variance = 100 * ss / sum(ss, na.rm = TRUE),
      stringsAsFactors = FALSE, row.names = NULL)
  }
  do.call(rbind, out)
}

rank01 <- function(x, lower_is_better = TRUE) {
  v <- if (lower_is_better) x else -x
  r <- rank(v, na.last = "keep", ties.method = "average")
  (r - 1) / max(1, sum(is.finite(r)) - 1)
}

#' The lambda at which a coverage-vs-lambda curve first reaches `q`, found by
#' linear interpolation in log10(lambda). NA when the curve never gets there.
crossing_lambda <- function(lam, cov, q, floor_lambda = 1e-5) {
  o   <- order(lam)
  lam <- lam[o]; cov <- cov[o]
  ok  <- is.finite(lam) & is.finite(cov)
  lam <- lam[ok]; cov <- cov[ok]
  if (length(lam) < 2L) return(NA_real_)
  if (all(cov < q))     return(NA_real_)
  if (cov[1] >= q)      return(lam[1])
  i <- which(cov >= q)[1]
  y1 <- cov[i - 1L]; y2 <- cov[i]
  if (!is.finite(y2 - y1) || y2 == y1) return(lam[i])
  t  <- (q - y1) / (y2 - y1)
  lx <- log10(pmax(c(lam[i - 1L], lam[i]), floor_lambda))
  10^(lx[1] + t * (lx[2] - lx[1]))
}

aggregate_all <- function() {

  fs <- sort(list.files(RES_DIR, pattern = "\\.rds$", full.names = TRUE))
  if (!length(fs)) stop("No configuration results in ", RES_DIR)
  log_msg("aggregating %d result file(s)", length(fs))

  res <- lapply(fs, readRDS)
  ok  <- vapply(res, function(r) identical(r$status, "ok"), logical(1))

  failed <- do.call(rbind, lapply(res[!ok], function(r)
    cbind(r$config, status = r$status, message = substr(r$message, 1, 200),
          row.names = NULL)))
  if (!is.null(failed)) {
    log_msg("%d configuration(s) failed or diverged", nrow(failed))
    write.csv(failed, file.path(TSV_DIR, "failed_configs.csv"), row.names = FALSE)
  }
  res <- res[ok]
  if (!length(res)) stop("Every configuration failed; nothing to aggregate")

  per_dataset  <- do.call(rbind, lapply(res, function(r) r$per_dataset))
  coverage_raw <- do.call(rbind, lapply(res, function(r) r$coverage))
  per_celltype <- do.call(rbind, lapply(res, function(r) r$per_celltype))
  members_all  <- do.call(rbind, lapply(res, function(r)
    if (is.null(r$members)) NULL else cbind(tag = r$config$tag, r$members,
                                            row.names = NULL)))
  celltypes    <- res[[1]]$settings$celltypes
  train_time   <- do.call(rbind, lapply(res, function(r)
    cbind(r$config, train_seconds = r$train_seconds, row.names = NULL)))
  rm(res); gc(verbose = FALSE)

  cfg_cols <- c("config_id", "tag", "head_type", "supervision",
                "regularizer", "reg_schedule", "reg_lambda",
                "collapsed", "final_pcc", "final_a0")
  cfg_cols <- intersect(cfg_cols, names(per_dataset))

  # --- averaged over test sets ---------------------------------------------
  perf <- group_mean(per_dataset, cfg_cols,
                     c("rmse", "mae", "rmse_mean_ct", "pearson", "spearman",
                       "nmae", "jsd", "rmse_rare", "pearson_rare", "mean_a0",
                       "pred_sd"))
  cov_agg <- group_mean(coverage_raw, c(cfg_cols, "interval", "nominal"),
                        c("coverage", "coverage_err", "abs_cov_err", "width",
                          "width_median", "coverage_rare", "width_rare"))

  perf$perf_score <- (rank01(perf$rmse, TRUE) +
                      rank01(perf$jsd, TRUE) +
                      rank01(perf$pearson, FALSE)) / 3

  cov_perf <- merge(cov_agg, perf[, c("config_id", "rmse", "pearson", "jsd",
                                      "perf_score")],
                    by = "config_id", all.x = TRUE)
  cov_perf <- cov_perf[order(cov_perf$interval, -cov_perf$nominal,
                             cov_perf$abs_cov_err), ]
  rownames(cov_perf) <- NULL

  pi_only <- cov_perf[cov_perf$interval == "PI", ]

  worst_err <- do.call(rbind, lapply(split(pi_only, pi_only$config_id), function(d)
    data.frame(config_id = d$config_id[1],
               max_abs_cov_err = max(d$abs_cov_err, na.rm = TRUE),
               mean_abs_cov_err = mean(d$abs_cov_err, na.rm = TRUE),
               mean_width = mean(d$width, na.rm = TRUE), row.names = NULL)))
  perf <- merge(perf, worst_err, by = "config_id", all.x = TRUE)
  perf <- perf[order(perf$perf_score), ]
  rownames(perf) <- NULL

  # --- collapse handling ----------------------------------------------------
  has_collapse <- "collapsed" %in% names(perf)
  n_collapsed  <- if (has_collapse) sum(perf$collapsed, na.rm = TRUE) else 0L
  usable <- if (has_collapse && isTRUE(DROP_COLLAPSED))
    perf[!(perf$collapsed %in% TRUE), , drop = FALSE] else perf
  if (!nrow(usable)) {
    log_msg("every configuration collapsed; ranking over all of them instead")
    usable <- perf
  }
  usable_ids <- usable$config_id
  pi_usable  <- pi_only[pi_only$config_id %in% usable_ids, , drop = FALSE]

  # --- best per nominal level (PI) -----------------------------------------
  pick_best <- function(q, n = 1) {
    d <- pi_usable[abs(pi_usable$nominal - q) < 1e-9, , drop = FALSE]
    d <- d[order(d$abs_cov_err, d$width), ]
    utils::head(d, n)
  }

  best_cov <- do.call(rbind, lapply(NOMINAL, function(q) {
    d <- pick_best(q, 1)
    if (!nrow(d)) return(NULL)
    data.frame(criterion = sprintf("coverage closest to %.2f (PI)", q),
               nominal = q,
               d[, intersect(c(cfg_cols, "coverage", "abs_cov_err", "width",
                               "rmse", "pearson", "jsd"), names(d))],
               row.names = NULL)
  }))

  best_perf <- do.call(rbind, lapply(
    list(c("minimum RMSE", "rmse", "min"),
         c("maximum Pearson", "pearson", "max"),
         c("minimum JSD", "jsd", "min"),
         c("best combined performance rank", "perf_score", "min")),
    function(spec) {
      i <- if (spec[3] == "min") which.min(usable[[spec[2]]])
           else which.max(usable[[spec[2]]])
      if (!length(i)) return(NULL)
      data.frame(criterion = spec[1],
                 usable[i, intersect(c(cfg_cols, "rmse", "pearson", "jsd"),
                                     names(usable))],
                 row.names = NULL)
    }))

  calibrated <- usable[is.finite(usable$max_abs_cov_err) &
                       usable$max_abs_cov_err <= COVERAGE_TOL, , drop = FALSE]
  overall <- if (nrow(calibrated))
    calibrated[which.min(calibrated$perf_score), , drop = FALSE]
  else
    usable[which.min(rank01(usable$mean_abs_cov_err, TRUE) +
                     rank01(usable$perf_score, TRUE)), , drop = FALSE]

  # --- lambda needed to reach each nominal level ---------------------------
  series_keys <- c("head_type", "supervision", "regularizer", "reg_schedule")
  lam_curve <- pi_usable[pi_usable$regularizer != "none", , drop = FALSE]
  crossings <- if (nrow(lam_curve)) do.call(rbind, lapply(
    split(lam_curve, interaction(lam_curve[series_keys], drop = TRUE, sep = "\r")),
    function(d) do.call(rbind, lapply(NOMINAL, function(q) {
      dd <- d[abs(d$nominal - q) < 1e-9, , drop = FALSE]
      if (nrow(dd) < 2L) return(NULL)
      lam <- crossing_lambda(dd$reg_lambda, dd$coverage, q)
      data.frame(dd[1, series_keys, drop = FALSE], nominal = q,
                 lambda_at_nominal = lam,
                 max_coverage = max(dd$coverage, na.rm = TRUE),
                 lambda_at_max = dd$reg_lambda[which.max(dd$coverage)],
                 n_lambda = nrow(dd), row.names = NULL)
    }))) ) else NULL

  # --- factor effects -------------------------------------------------------
  factors <- c("head_type", "supervision", "regularizer", "reg_schedule",
               "reg_lambda")
  perf_fac <- usable
  perf_fac$reg_lambda <- as.character(perf_fac$reg_lambda)
  eff_perf <- factor_effects(perf_fac, factors,
                             c("rmse", "pearson", "jsd", "nmae", "mean_a0",
                               "mean_abs_cov_err", "mean_width"))
  cov_fac <- pi_usable
  cov_fac$reg_lambda <- as.character(cov_fac$reg_lambda)
  eff_cov <- do.call(rbind, lapply(NOMINAL, function(q) {
    d <- cov_fac[abs(cov_fac$nominal - q) < 1e-9, , drop = FALSE]
    e <- factor_effects(d, factors, c("coverage", "abs_cov_err", "width"))
    if (is.null(e)) return(NULL)
    cbind(nominal = q, e, row.names = NULL)
  }))
  varexp <- variance_explained(perf_fac, factors,
                               c("rmse", "pearson", "jsd", "mean_abs_cov_err"))

  # --- text summary ---------------------------------------------------------
  fmt_cfg <- function(d) sprintf("head=%s sup=%s reg=%s sched=%s lambda=%g",
                                 d$head_type[1], d$supervision[1],
                                 d$regularizer[1], d$reg_schedule[1],
                                 as.numeric(d$reg_lambda[1]))

  txt <- c(
    sprintf("Configurations evaluated        : %d (%d failed, %d collapsed%s)",
            nrow(perf), if (is.null(failed)) 0L else nrow(failed), n_collapsed,
            if (isTRUE(DROP_COLLAPSED)) ", excluded from ranking" else ""),
    sprintf("Epochs per model                : %d, ensemble %d", N_EPOCHS, N_ENSEMBLE),
    sprintf("Test sets per configuration     : %d", max(perf$n_datasets)),
    sprintf("Samples per test set            : %d", max(per_dataset$n_samples)),
    sprintf("Nominal levels                  : %s",
            paste(sprintf("%.2f", NOMINAL), collapse = ", ")),
    sprintf("Coverage tolerance              : %.3f", COVERAGE_TOL),
    sprintf("Lambda values on the dense axis : %d (%g to %g)",
            length(LAMBDA_FULL), min(LAMBDA_FULL), max(LAMBDA_FULL)),
    sprintf("kl_target_removal=%s reg_normalize=%s exp_clamp=%g",
            KL_TARGET_REMOVAL, REG_NORMALIZE, EXP_CLAMP),
    "",
    "COVERAGE CLOSEST TO NOMINAL (predictive interval)")

  for (i in seq_len(nrow(best_cov))) {
    d <- best_cov[i, , drop = FALSE]
    txt <- c(txt,
             sprintf("  %.2f -> %s", d$nominal, fmt_cfg(d)),
             sprintf("         coverage %.4f (err %+.4f)  width %.4f  rmse %.5f  pearson %.4f  jsd %.5f",
                     d$coverage, d$coverage - d$nominal, d$width,
                     d$rmse, d$pearson, d$jsd))
  }

  if (!is.null(crossings) && nrow(crossings)) {
    txt <- c(txt, "", "LAMBDA REQUIRED TO REACH EACH NOMINAL LEVEL (interpolated)")
    cr <- crossings[order(crossings$regularizer, crossings$head_type,
                          crossings$supervision, crossings$reg_schedule,
                          -crossings$nominal), ]
    for (i in seq_len(nrow(cr))) {
      d <- cr[i, ]
      txt <- c(txt, sprintf(
        "  %-14s %-14s %-17s %.2f -> %s (max coverage %.3f at lambda %g)",
        d$regularizer, d$head_type, d$reg_schedule, d$nominal,
        if (is.na(d$lambda_at_nominal)) "NEVER REACHED"
        else sprintf("lambda %.3f", d$lambda_at_nominal),
        d$max_coverage, d$lambda_at_max))
    }
  }

  txt <- c(txt, "", "BEST POINT PERFORMANCE")
  for (i in seq_len(nrow(best_perf))) {
    d <- best_perf[i, , drop = FALSE]
    txt <- c(txt, sprintf("  %-32s %s", d$criterion, fmt_cfg(d)),
             sprintf("         rmse %.5f  pearson %.4f  jsd %.5f",
                     d$rmse, d$pearson, d$jsd))
  }

  txt <- c(txt, "",
           sprintf("RECOMMENDED (calibrated within %.3f at all levels, then best performance)",
                   COVERAGE_TOL),
           sprintf("  %s", fmt_cfg(overall)),
           sprintf("  rmse %.5f | pearson %.4f | jsd %.5f | mean a0 %.1f",
                   overall$rmse, overall$pearson, overall$jsd, overall$mean_a0),
           sprintf("  worst |coverage - nominal| %.4f | mean PI width %.4f",
                   overall$max_abs_cov_err, overall$mean_width),
           if (!nrow(calibrated))
             "  NOTE: no configuration met the tolerance at every level; this is the best compromise."
           else
             sprintf("  %d configuration(s) met the tolerance at every level.", nrow(calibrated)))

  if (!is.null(varexp)) {
    txt <- c(txt, "", "VARIANCE EXPLAINED BY EACH FACTOR (% of sum of squares)")
    for (m in unique(varexp$metric)) {
      d <- varexp[varexp$metric == m, ]
      d <- d[order(-d$pct_variance), ]
      txt <- c(txt, sprintf("  %-18s %s", m,
                            paste(sprintf("%s %.1f%%", d$term, d$pct_variance),
                                  collapse = "  ")))
    }
  }

  cat("\n", paste(txt, collapse = "\n"), "\n\n", sep = "")
  show_cols <- intersect(c("head_type", "supervision", "regularizer",
                           "reg_schedule", "reg_lambda", "rmse", "pearson",
                           "jsd", "max_abs_cov_err", "mean_width", "perf_score"),
                         names(usable))
  cat("Top 15 configurations by combined performance rank:\n")
  print(utils::head(usable[, show_cols], 15), digits = 4, row.names = FALSE)

  # --- write tables ---------------------------------------------------------
  write.csv(perf,         file.path(TSV_DIR, "config_performance.csv"), row.names = FALSE)
  write.csv(cov_perf,     file.path(TSV_DIR, "config_coverage.csv"), row.names = FALSE)
  write.csv(per_dataset,  file.path(TSV_DIR, "per_dataset_all.csv"), row.names = FALSE)
  write.csv(coverage_raw, file.path(TSV_DIR, "per_dataset_coverage_all.csv"), row.names = FALSE)
  write.csv(per_celltype, file.path(TSV_DIR, "per_celltype_all.csv"), row.names = FALSE)
  write.csv(best_cov,     file.path(TSV_DIR, "best_by_coverage.csv"), row.names = FALSE)
  write.csv(best_perf,    file.path(TSV_DIR, "best_by_performance.csv"), row.names = FALSE)
  write.csv(eff_perf,     file.path(TSV_DIR, "factor_effects_performance.csv"), row.names = FALSE)
  write.csv(eff_cov,      file.path(TSV_DIR, "factor_effects_coverage.csv"), row.names = FALSE)
  if (!is.null(crossings))
    write.csv(crossings,  file.path(TSV_DIR, "lambda_at_nominal.csv"), row.names = FALSE)
  if (!is.null(varexp))
    write.csv(varexp,     file.path(TSV_DIR, "variance_explained.csv"), row.names = FALSE)
  if (!is.null(members_all))
    write.csv(members_all, file.path(TSV_DIR, "member_diagnostics.csv"), row.names = FALSE)
  write.csv(train_time,   file.path(TSV_DIR, "training_time.csv"), row.names = FALSE)
  writeLines(txt, file.path(OUT_BASE, "best_configuration_summary.txt"))

  # --- plots ----------------------------------------------------------------
  # lambda spans 0 to 15, so it is drawn on a log axis with 0 pinned at the
  # left-hand floor. LAMBDA_FLOOR is a plotting device only.
  LAMBDA_FLOOR <- 1e-5
  pi_plot <- pi_only
  pi_plot$lambda_plot <- pmax(pi_plot$reg_lambda, LAMBDA_FLOOR)
  perf_plot <- perf
  perf_plot$lambda_plot <- pmax(perf_plot$reg_lambda, LAMBDA_FLOOR)
  if (!"collapsed" %in% names(pi_plot))   pi_plot$collapsed <- FALSE
  if (!"collapsed" %in% names(perf_plot)) perf_plot$collapsed <- FALSE

  ref_cell <- pi_plot$head_type == BASE_HEAD & pi_plot$supervision == BASE_SUP &
              pi_plot$regularizer != "none"
  pl <- list()

  # THE headline plot for the dense axis.
  pl$lambda_vs_coverage <- ggplot(
      pi_plot[ref_cell, ],
      aes(lambda_plot, coverage, colour = reg_schedule, group = reg_schedule)) +
    geom_hline(aes(yintercept = nominal), linetype = "dashed", colour = "grey35") +
    geom_line(alpha = 0.9) + geom_point(size = 1.3, alpha = 0.9) +
    scale_x_log10() +
    facet_grid(nominal ~ regularizer) +
    labs(x = expression(lambda~"(log scale, 0 drawn at the floor)"),
         y = "Empirical PI coverage", colour = "schedule",
         title = "Coverage across the full lambda axis",
         subtitle = sprintf("%s head, %s supervision; dashed = nominal",
                            BASE_HEAD, BASE_SUP)) +
    theme_minimal(base_size = 11)

  pl$lambda_vs_performance <- ggplot(
      do.call(rbind, lapply(c("rmse", "pearson", "jsd"), function(m)
        data.frame(metric = m, value = perf_plot[[m]],
                   lambda_plot = perf_plot$lambda_plot,
                   regularizer = perf_plot$regularizer,
                   head_type = perf_plot$head_type, row.names = NULL))),
      aes(lambda_plot, value, colour = regularizer)) +
    geom_point(size = 1.3, alpha = 0.8) +
    stat_summary(aes(group = regularizer), fun = mean, geom = "line") +
    scale_x_log10() +
    facet_wrap(~ metric, scales = "free_y") +
    labs(x = expression(lambda~"(log scale)"), y = NULL,
         title = "What regularization strength costs in accuracy") +
    theme_minimal(base_size = 11)

  pl$lambda_vs_a0 <- ggplot(perf_plot[perf_plot$regularizer != "none", ],
                            aes(lambda_plot, mean_a0, colour = regularizer,
                                shape = head_type)) +
    geom_point(size = 1.8, alpha = 0.85) +
    scale_x_log10() + scale_y_log10() +
    labs(x = expression(lambda~"(log scale)"), y = "Mean total evidence a0",
         title = "Regularization strength against total evidence",
         subtitle = "the floor a0 = K is where the aleatoric band is widest") +
    theme_minimal(base_size = 11)

  pl$coverage_vs_nominal <- ggplot(
      pi_plot, aes(nominal, coverage, group = tag, colour = head_type)) +
    geom_abline(slope = 1, intercept = 0, linetype = "dashed", colour = "grey35") +
    geom_line(alpha = 0.4) + geom_point(size = 1, alpha = 0.6) +
    facet_wrap(~ regularizer) +
    labs(x = "Nominal level", y = "Empirical coverage", colour = "head",
         title = "Empirical PI coverage against the nominal level",
         subtitle = "one line per configuration; dashed = perfect calibration") +
    theme_minimal(base_size = 12)

  pl$coverage_error_by_factor <- ggplot(
      do.call(rbind, lapply(c("head_type", "supervision", "regularizer",
                              "reg_schedule"), function(f)
        data.frame(factor = f, level = as.character(pi_usable[[f]]),
                   nominal = pi_usable$nominal,
                   abs_cov_err = pi_usable$abs_cov_err, row.names = NULL))),
      aes(level, abs_cov_err, fill = factor(nominal))) +
    geom_boxplot(outlier.size = 0.5, alpha = 0.85) +
    facet_wrap(~ factor, scales = "free_x") +
    labs(x = NULL, y = "|empirical - nominal| coverage", fill = "nominal",
         title = "Which choices matter for calibration",
         subtitle = "collapsed configurations excluded") +
    theme_minimal(base_size = 12) +
    theme(axis.text.x = element_text(angle = 30, hjust = 1))

  pl$width_vs_coverage <- ggplot(
      pi_plot, aes(width, coverage, colour = regularizer, shape = collapsed)) +
    geom_hline(aes(yintercept = nominal), linetype = "dashed", colour = "grey35") +
    geom_point(size = 1.8, alpha = 0.8) +
    facet_wrap(~ nominal, scales = "free") +
    labs(x = "Mean PI width", y = "Empirical coverage", shape = "collapsed",
         title = "Coverage bought with bandwidth",
         subtitle = "closest to the dashed line and furthest left is best") +
    theme_minimal(base_size = 12)

  perf_long <- do.call(rbind, lapply(c("rmse", "pearson", "jsd"), function(m)
    do.call(rbind, lapply(c("head_type", "supervision", "regularizer",
                            "reg_schedule"), function(f)
      data.frame(metric = m, factor = f, level = as.character(usable[[f]]),
                 value = usable[[m]], row.names = NULL)))))

  pl$performance_by_factor <- ggplot(perf_long, aes(level, value)) +
    geom_boxplot(fill = "#0072B2", alpha = 0.6, outlier.size = 0.5) +
    facet_grid(metric ~ factor, scales = "free") +
    labs(x = NULL, y = NULL, title = "How each choice moves accuracy",
         subtitle = "collapsed configurations excluded") +
    theme_minimal(base_size = 11) +
    theme(axis.text.x = element_text(angle = 35, hjust = 1))

  pl$pareto <- ggplot(perf_plot, aes(mean_abs_cov_err, rmse, colour = regularizer,
                                     shape = head_type, alpha = !collapsed)) +
    geom_point(size = 2.2) +
    geom_vline(xintercept = COVERAGE_TOL, linetype = "dotted", colour = "grey35") +
    scale_alpha_manual(values = c(`FALSE` = 0.25, `TRUE` = 0.95),
                       labels = c("collapsed", "usable"), name = NULL) +
    labs(x = "Mean |coverage - nominal| across levels (PI)", y = "RMSE",
         title = "Calibration against accuracy",
         subtitle = "bottom left is best; dotted = tolerance") +
    theme_minimal(base_size = 12)

  pl$a0_vs_coverage <- ggplot(
      pi_plot, aes(mean_a0, coverage, colour = head_type)) +
    geom_hline(aes(yintercept = nominal), linetype = "dashed", colour = "grey35") +
    geom_point(size = 1.6, alpha = 0.8) +
    scale_x_log10() +
    facet_wrap(~ nominal) +
    labs(x = "Mean total evidence a0 (log scale)", y = "Empirical coverage",
         title = "Evidence magnitude drives the aleatoric band") +
    theme_minimal(base_size = 12)

  pl$collapse_map <- ggplot(perf_plot, aes(lambda_plot, pearson,
                                           colour = head_type, shape = supervision)) +
    geom_hline(yintercept = COLLAPSE_PCC, linetype = "dotted", colour = "grey35") +
    geom_point(size = 1.8, alpha = 0.85) +
    scale_x_log10() +
    facet_wrap(~ regularizer) +
    labs(x = expression(lambda~"(log scale)"), y = "Mean Pearson r",
         title = "Where the prediction collapses",
         subtitle = "points below the dotted line predict something close to constant") +
    theme_minimal(base_size = 11)

  sel_tag <- overall$tag[1]
  ct_sel <- per_celltype[per_celltype$tag == sel_tag, , drop = FALSE]
  if (nrow(ct_sel)) {
    ct_agg <- group_mean(ct_sel, c("cell_type", "nominal"),
                         c("abundance", "coverage", "width", "rmse", "pearson", "jsd"))
    ord <- ct_agg[ct_agg$nominal == max(NOMINAL), ]
    ord <- ord[order(ord$abundance), ]
    ct_agg$cell_type <- factor(ct_agg$cell_type, levels = ord$cell_type)

    pl$celltype_coverage <- ggplot(ct_agg, aes(cell_type, coverage,
                                               fill = factor(nominal))) +
      geom_hline(aes(yintercept = nominal), linetype = "dashed", colour = "grey35") +
      geom_col(position = "dodge", alpha = 0.9) + coord_flip() +
      labs(x = NULL, y = "Empirical PI coverage", fill = "nominal",
           title = sprintf("Per-cell-type coverage, %s", fmt_cfg(overall)),
           subtitle = "ordered by mean true abundance, lowest at the bottom") +
      theme_minimal(base_size = 11)

    pl$celltype_performance <- ggplot(
        ct_agg[ct_agg$nominal == max(NOMINAL), ], aes(cell_type, pearson)) +
      geom_col(fill = "#D55E00", alpha = 0.85) + coord_flip() +
      labs(x = NULL, y = "Pearson r",
           title = sprintf("Per-cell-type correlation, %s", fmt_cfg(overall))) +
      theme_minimal(base_size = 11)
  }

  for (nm in names(pl))
    tryCatch(save_plot(pl[[nm]], nm),
             error = function(e) log_msg("plot %s failed: %s", nm, conditionMessage(e)))
  saveRDS(pl, file.path(PLOT_DIR, "grid_plots.rds"))

  saveRDS(list(grid = GRID, performance = perf, usable = usable,
               coverage = cov_perf,
               per_dataset = per_dataset, per_dataset_coverage = coverage_raw,
               per_celltype = per_celltype, members = members_all,
               best_by_coverage = best_cov, best_by_performance = best_perf,
               lambda_at_nominal = crossings,
               recommended = overall, calibrated = calibrated,
               factor_effects_performance = eff_perf,
               factor_effects_coverage = eff_cov,
               variance_explained = varexp,
               failed = failed, plots = pl,
               settings = list(nominal = NOMINAL, coverage_tol = COVERAGE_TOL,
                               n_epochs = N_EPOCHS, n_ensemble = N_ENSEMBLE,
                               n_sim = EVAL_N_SIM, celltypes = celltypes,
                               eval_n_samples = EVAL_N_SAMPLES,
                               lambda_full = LAMBDA_FULL,
                               lambda_coarse = LAMBDA_COARSE,
                               kl_target_removal = KL_TARGET_REMOVAL,
                               reg_normalize = REG_NORMALIZE,
                               exp_clamp = EXP_CLAMP,
                               drop_collapsed = DROP_COLLAPSED,
                               grid_mode = GRID_MODE)),
          file.path(OUT_BASE, "quasar_edl_grid_results.rds"))

  log_msg("aggregation complete; recommended configuration: %s", fmt_cfg(overall))
  invisible(overall)
}


# =============================================================================
# 7. Entry point
# =============================================================================

slurm_share <- function(n_configs) {
  tid <- suppressWarnings(as.integer(Sys.getenv("SLURM_ARRAY_TASK_ID", "")))
  if (is.na(tid)) return(seq_len(n_configs))
  cnt <- suppressWarnings(as.integer(Sys.getenv("SLURM_ARRAY_TASK_COUNT", "")))
  lo  <- suppressWarnings(as.integer(Sys.getenv("SLURM_ARRAY_TASK_MIN", "1")))
  hi  <- suppressWarnings(as.integer(Sys.getenv("SLURM_ARRAY_TASK_MAX", "")))
  if (is.na(lo)) lo <- 1L
  if (is.na(cnt)) cnt <- if (!is.na(hi)) hi - lo + 1L else 1L
  slot <- tid - lo                       # 0-based slot
  idx <- seq_len(n_configs)
  idx[(idx - 1L) %% cnt == slot]         # round robin keeps the load even
}

args <- commandArgs(trailingOnly = TRUE)
mode <- if (length(args) >= 1L) tolower(args[1]) else "run"

if (mode %in% c("aggregate", "agg")) {

  aggregate_all()

} else if (mode == "list") {

  print_grid()

} else {

  explicit <- suppressWarnings(as.integer(args[1]))
  idx <- if (length(args) >= 1L && !is.na(explicit)) {
    if (explicit < 1L || explicit > nrow(GRID))
      stop("Configuration index ", explicit, " out of range 1-", nrow(GRID))
    explicit
  } else {
    slurm_share(nrow(GRID))
  }

  if (!length(idx)) {
    log_msg("nothing assigned to this task")
  } else {
    log_msg("grid mode %s | %d configuration(s) total | this task runs %d of them",
            GRID_MODE, nrow(GRID), length(idx))

    dat   <- load_panel()
    space <- build_space(dat)
    rm(dat); gc(verbose = FALSE)

    for (i in idx) {
      cfg <- GRID[i, , drop = FALSE]
      tryCatch(run_config(cfg, space),
               error = function(e)
                 log_msg("configuration %d aborted: %s", i, conditionMessage(e)))
    }
    rm(space); gc(verbose = FALSE)
  }
}

cat("\nDone.\n")
cat("  results: ", RES_DIR, "\n", sep = "")
cat("  tables:  ", TSV_DIR, "\n", sep = "")
cat("  plots:   ", PLOT_DIR, "\n", sep = "")