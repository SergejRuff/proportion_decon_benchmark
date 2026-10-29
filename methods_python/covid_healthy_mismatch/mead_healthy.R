rm(list = ls())

# A zero-based CLI argument or Slurm task ID selects one bulk dataset.
args <- commandArgs(trailingOnly = TRUE)
task_arg <- if (length(args)) args[1L] else
  Sys.getenv("SLURM_ARRAY_TASK_ID", unset = NA_character_)
task_id <- NA_integer_
if (!is.na(task_arg)) {
  task_id <- suppressWarnings(as.integer(task_arg))
  if (!grepl("^[0-9]+$", task_arg) || is.na(task_id)) {
    stop("Array index must be a non-negative integer: ", task_arg)
  }
}
# Keep standalone output names; array tasks get separate summaries and caches.
task_tag <- if (is.na(task_id)) "" else paste0("_task", task_id)

suppressPackageStartupMessages({
  library(MEAD)
  library(SingleCellExperiment)
  library(Seurat)
})

if (.Platform$OS.type == "unix") os_prefix <- "/home/ag_bioinf/" else
  os_prefix <- "G:/tiergenomik/AG_bioinf/"

quasar <- list.files(
  paste0(os_prefix, "research/Ruff_Sergej/13_QUASAR/analysis/code/quasar/quasar_workflow/R"),
  full.names = TRUE)
invisible(lapply(quasar, source))

set.seed(0)

cov_gt    <- paste0(os_prefix, "research/Ruff_Sergej/10_compare_deconvolution_methods/analysis/data_derived/covid_immune_atlas/pseudo_bulk_all")
cov_train <- paste0(os_prefix, "research/Ruff_Sergej/10_compare_deconvolution_methods/analysis/data_derived/covid_immune_atlas/split/train_healthy_ref.RDS")

out_base <- paste0(os_prefix, "research/Ruff_Sergej/10_compare_deconvolution_methods/analysis/output_results_exports/mismatch/mead_healthy_ref")
pred_dir <- file.path(out_base, "mead_predictions")
r1_dir   <- file.path(out_base, "R1")
met_dir  <- file.path(out_base, "metrics")
dir.create(pred_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(r1_dir,   recursive = TRUE, showWarnings = FALSE)
dir.create(met_dir,  recursive = TRUE, showWarnings = FALSE)


tsv_base <- paste0(os_prefix, "research/Ruff_Sergej/10_compare_deconvolution_methods/analysis/code/methods_python/covid_healthy_mismatch/output/mead")
tsv_mean <- file.path(tsv_base, "mean")
tsv_se   <- file.path(tsv_base, "standard_error")
dir.create(tsv_mean, recursive = TRUE, showWarnings = FALSE)
dir.create(tsv_se,   recursive = TRUE, showWarnings = FALSE)

CI_LEVELS <- c(0.95, 0.90, 0.80)
N_PSEUDO  <- 3L

# When FALSE, a dataset whose full TSV set already exists is skipped rather
# than recomputed, so a rerun only fills in what is missing.
# Default: preserve existing results. Set OVERWRITE=TRUE to replace them.
OVERWRITE <- identical(toupper(trimws(Sys.getenv("OVERWRITE", "FALSE"))), "TRUE")

write_output <- function(writer, object, file, ...) {
  if (is.character(file) && length(file) == 1L &&
      file.exists(file) && !OVERWRITE) return(invisible(NULL))
  writer(object, file, ...)
}

for (lv in as.character(CI_LEVELS * 100)) {
  dir.create(file.path(tsv_base, lv, "lower"), recursive = TRUE, showWarnings = FALSE)
  dir.create(file.path(tsv_base, lv, "upper"), recursive = TRUE, showWarnings = FALSE)
}

write_props <- function(mat, file) {
  mat <- as.matrix(mat)
  df <- data.frame(sample = rownames(mat), mat, check.names = FALSE,
                   stringsAsFactors = FALSE)
  write_output(write.table, df, file = file, sep = "\t", quote = FALSE,
              row.names = FALSE, col.names = TRUE)
  invisible(dim(mat))
}

fill_na <- function(ci, p_hat) {
  ci <- as.matrix(ci)
  na_idx <- is.na(ci)
  ci[na_idx] <- as.matrix(p_hat)[na_idx]
  list(mat = ci, n_na = sum(na_idx))
}

# ---------------------------------------------------------------------------
# Completion check
#
# A dataset counts as done only when the mean, the standard errors, and both
# bounds at every CI level are present and non-empty. A zero-byte file means a
# previous run died mid-write, so it counts as missing and the dataset is rerun.
# ---------------------------------------------------------------------------

expected_tsv <- function(ds) {
  ci_paths <- unlist(lapply(as.character(CI_LEVELS * 100), function(lv) {
    setNames(
      c(file.path(tsv_base, lv, "lower", paste0(ds, "_mead_ci", lv, "_lower.tsv")),
        file.path(tsv_base, lv, "upper", paste0(ds, "_mead_ci", lv, "_upper.tsv"))),
      c(paste0("ci", lv, "_lower"), paste0("ci", lv, "_upper"))
    )
  }))

  c(mean = file.path(tsv_mean, paste0(ds, "_mead_mean.tsv")),
    standard_error = file.path(tsv_se, paste0(ds, "_mead_se.tsv")),
    ci_paths)
}

tsv_status <- function(ds) {
  f <- expected_tsv(ds)
  sz <- file.size(f)
  ok <- file.exists(f) & !is.na(sz) & sz > 0
  names(ok) <- names(f)
  attr(ok, "files") <- f
  ok
}

collapse_dupe_genes <- function(m) {
  m    <- as.matrix(m)
  base <- sub("\\.[0-9]+$", "", rownames(m))
  if (!anyDuplicated(base)) { rownames(m) <- base; return(m) }
  message("  averaging ", nrow(m) - length(unique(base)),
          " duplicate gene rows -> ", length(unique(base)), " unique symbols")
  agg <- rowsum(m, group = base, na.rm = TRUE)
  agg / as.vector(table(base)[rownames(agg)])
}

complete_design_by_bootstrap <- function(sce, n_pseudo = 3L, seed = 0) {
  ind <- as.character(colData(sce)$individual)
  ct  <- as.character(colData(sce)$cell_type)
  tab <- table(cell_type = ct, individual = ind)
  message("  cells per (cell_type x individual) [before]:"); print(tab)

  set.seed(seed); adds <- list(); gi <- 0L
  for (k in rownames(tab)) for (i in colnames(tab)) {
    have <- tab[k, i]; if (have >= n_pseudo) next
    need <- n_pseudo - have
    pool <- which(ct == k & ind != i)
    if (length(pool) == 0L) {
      warning("  cannot complete (", k, " x ", i, "): no '", k, "' cells elsewhere"); next
    }
    pick <- pool[sample.int(length(pool), need, replace = TRUE)]
    a <- sce[, pick]
    colData(a)$individual <- i
    colData(a)$cell_type  <- k
    colnames(a) <- sprintf("pseudo_%s_%s_%02d", i, k, gi + seq_len(need)); gi <- gi + need
    adds[[length(adds) + 1L]] <- a
    message("  +", need, " bootstrap '", k, "' cell(s) -> ", i,
            "  (had ", have, "; sampled from ", paste(unique(ind[pick]), collapse = "/"), ")")
  }
  if (length(adds)) sce <- do.call(cbind, c(list(sce), adds))

  tab2 <- table(cell_type = as.character(colData(sce)$cell_type),
                individual = as.character(colData(sce)$individual))
  if (any(tab2 < 2L)) stop("  design still incomplete after bootstrap (a group has <2 cells).")
  message("  added ", gi, " pseudo-cell(s); design complete (all groups >=2), ",
          ncol(tab2), " individuals, ", nrow(tab2), " cell types")
  sce
}

mead_ci <- function(p_hat, se, level = 0.95) {
  z <- qnorm(1 - (1 - level) / 2)
  list(level = level, ci_l = pmax(p_hat - z * se, 0), ci_r = p_hat + z * se)
}

unwrap <- function(x) {
  if (isS4(x)) {
    sn <- methods::slotNames(x)
    return(setNames(lapply(sn, function(s) methods::slot(x, s)), sn))
  }
  as.list(x)
}

extract_R1_per_sample <- function(R01, samples) {
  R1 <- unwrap(R01)$R1; n <- length(samples)
  shp <- if (is.null(R1)) "NULL" else if (is.null(dim(R1)))
    paste0("vector(length=", length(R1), ")") else
    paste0("matrix(", paste(dim(R1), collapse = " x "), ")")
  message("  R1 structure: ", shp, "  | n_samples = ", n)
  na_vec <- setNames(rep(NA_real_, n), samples)
  named  <- function(v) { v <- as.numeric(v); names(v) <- samples; v }
  if (is.null(R1) || length(R1) == 0L) return(na_vec)
  if (is.null(dim(R1))) {
    if (length(R1) == n)  return(named(R1))
    if (length(R1) == 1L) return(named(rep(R1, n)))
    return(na_vec)
  }
  if (ncol(R1) == n) return(named(colMeans(R1, na.rm = TRUE)))
  if (nrow(R1) == n) return(named(rowMeans(R1, na.rm = TRUE)))
  na_vec
}

mead_metrics <- function(p_hat, gt, ci_list) {
  ct <- intersect(colnames(p_hat), colnames(gt))
  sm <- intersect(rownames(p_hat), rownames(gt))
  if (length(sm) == 0L && nrow(p_hat) == nrow(gt)) {
    rownames(gt) <- rownames(p_hat); sm <- rownames(p_hat)
  }
  P <- p_hat[sm, ct, drop = FALSE]; G <- as.matrix(gt[sm, ct, drop = FALSE])
  coverage <- sapply(ci_list, function(ci)
    mean(G >= ci$ci_l[sm, ct, drop = FALSE] & G <= ci$ci_r[sm, ct, drop = FALSE], na.rm = TRUE))
  ci_width <- sapply(ci_list, function(ci)
    mean(ci$ci_r[sm, ct, drop = FALSE] - ci$ci_l[sm, ct, drop = FALSE], na.rm = TRUE))
  list(cell_types = ct, samples = sm,
       overall_rmse = sqrt(mean((P - G)^2)),
       overall_r    = suppressWarnings(cor(as.vector(P), as.vector(G))),
       per_ct_r     = sapply(ct, function(k) suppressWarnings(cor(P[, k], G[, k]))),
       per_ct_rmse  = sqrt(colMeans((P - G)^2)),
       per_sample_rmse = sqrt(rowMeans((P - G)^2)),
       ci_coverage  = coverage, mean_ci_width = ci_width)
}

sc_all <- readRDS(cov_train)
sc_all$individual <- sc_all$donor_id

message("Reference individuals: ",
        paste(sort(unique(as.character(sc_all$individual))), collapse = ", "))
print(table(sc_all$cell_type, sc_all$individual))

bulk_files <- list.files(cov_gt, pattern = "\\.rds$", full.names = TRUE,
                         ignore.case = TRUE)
if (length(bulk_files) != 10L) stop("Expected 10 .rds files in ", cov_gt)
bulk_idx <- suppressWarnings(as.numeric(gsub("\\D", "", basename(bulk_files))))
bulk_files <- bulk_files[order(bulk_idx, basename(bulk_files), na.last = TRUE)]
if (!is.na(task_id)) {
  if (task_id >= length(bulk_files)) stop("Array index out of range: ", task_id)
  bulk_files <- bulk_files[task_id + 1L]
  message("Array task ", task_id, ": ", basename(bulk_files))
}
all_preds   <- list()
all_R1      <- list()
all_metrics <- list()
na_report   <- list()
run_status  <- list()

message("\nOverwrite existing output: ", OVERWRITE)

for (bf in bulk_files) {
  ds <- tools::file_path_sans_ext(basename(bf))
  message("\n==================  ", ds, "  ==================")

  # ---- skip if this dataset is already complete ---------------------------

  st <- tsv_status(ds)

  if (all(st) && !isTRUE(OVERWRITE)) {
    message("  all ", length(st), " TSVs present (mean, standard_error, ",
            paste(as.character(CI_LEVELS * 100), collapse = "/"),
            " lower+upper) -- skipping")

    pred_file <- file.path(pred_dir, paste0(ds, "_mead_predictions.rds"))
    r1_file   <- file.path(r1_dir,   paste0(ds, "_R1_per_sample.rds"))
    met_file  <- file.path(met_dir,  paste0(ds, "_metrics.rds"))

    # Reload the cached objects so the combined RDS files still describe every
    # dataset rather than only the ones recomputed in this session.
    if (file.exists(pred_file)) all_preds[[ds]]   <- readRDS(pred_file)
    if (file.exists(r1_file))   all_R1[[ds]]      <- readRDS(r1_file)
    if (file.exists(met_file))  all_metrics[[ds]] <- readRDS(met_file)

    run_status[[length(run_status) + 1L]] <- data.frame(
      dataset = ds, status = "skipped",
      n_tsv_present = sum(st), n_tsv_expected = length(st),
      stringsAsFactors = FALSE)

    next
  }

  if (any(st) && !all(st)) {
    message("  partial output found (", sum(st), "/", length(st),
            " TSVs) -- recomputing")
    message("    missing: ", paste(names(st)[!st], collapse = ", "))
  }

  res <- tryCatch({

    bulk <- readRDS(bf)
    expr <- collapse_dupe_genes(bulk$bulk_expression_profiles)
    gt   <- bulk$ground_truth_proportions

    ok <- is.finite(rowSums(expr))
    if (!all(ok)) { message("  dropping ", sum(!ok), " non-finite gene rows"); expr <- expr[ok, , drop = FALSE] }
    if (any(expr < 0))
      warning(ds, ": bulk contains negative values -- MEAD assumes counts.")

    common_ct <- intersect(as.character(unique(sc_all$cell_type)), colnames(gt))
    if (length(common_ct) < 2) { warning(ds, ": <2 shared cell types -- skipping."); return(NULL) }
    message("Shared cell types (", length(common_ct), "): ",
            paste(common_ct, collapse = ", "))

    sc_d <- sc_all[, sc_all$cell_type %in% common_ct]
    sc_d$cell_type <- droplevels(factor(as.character(sc_d$cell_type)))
    gt_common <- gt[, common_ct, drop = FALSE]

    sce <- as.SingleCellExperiment(sc_d)
    common_genes <- intersect(rownames(expr), rownames(sce))
    message("Shared genes: ", length(common_genes),
            "  (bulk ", nrow(expr), " / ref ", nrow(sce), ")")
    if (length(common_genes) < 50)
      stop(ds, ": only ", length(common_genes), " shared genes -- aborting dataset.")
    expr <- expr[common_genes, , drop = FALSE]
    sce  <- sce[common_genes, ]

    stopifnot(all(c("cell_type", "individual") %in% colnames(colData(sce))))
    colData(sce)$cell_type  <- as.character(colData(sce)$cell_type)
    colData(sce)$individual <- as.character(colData(sce)$individual)
    reducedDims(sce) <- list(); altExps(sce) <- list()
    sce <- complete_design_by_bootstrap(sce, n_pseudo = N_PSEUDO, seed = 0)

    R01 <- get_R01(expr, alpha = 0.1)
    fit <- MEAD(expr, sce, R01 = R01)

    F <- unwrap(fit)
    message("  MEAD output: ", if (isS4(fit)) "S4 object" else "list",
            " | fields: ", paste(names(F), collapse = ", "))
    if (is.null(F$p_hat))
      stop("MEAD output has no 'p_hat' field; available: ", paste(names(F), collapse = ", "))

    p_hat <- t(as.matrix(F$p_hat))
    samp  <- colnames(expr)

    if (!is.null(F$p_hat_se)) {
      p_hat_se <- t(as.matrix(F$p_hat_se))
    } else {
      gc_ci <- tryCatch(unwrap(get_ci(fit)), error = function(e) NULL)
      if (!is.null(gc_ci) && !is.null(gc_ci$ci_r)) {
        cir <- as.matrix(gc_ci$ci_r)
        if (!all(dim(cir) == dim(p_hat)) && all(dim(t(cir)) == dim(p_hat))) cir <- t(cir)
        dimnames(cir) <- dimnames(p_hat)
        p_hat_se <- (cir - p_hat) / qnorm(0.975)
      } else if (!is.null(F$asyV)) {
        se <- sqrt(diag(as.matrix(F$asyV)))
        p_hat_se <- matrix(se, nrow = nrow(p_hat), ncol = ncol(p_hat),
                           byrow = TRUE, dimnames = dimnames(p_hat))
      } else {
        stop("cannot obtain standard errors from MEAD output; fields: ",
             paste(names(F), collapse = ", "))
      }
    }
    dimnames(p_hat_se) <- dimnames(p_hat)

    ci_list <- setNames(lapply(CI_LEVELS, function(l) mead_ci(p_hat, p_hat_se, l)),
                        paste0(CI_LEVELS * 100))
    ci95 <- ci_list[["95"]]; ci90 <- ci_list[["90"]]; ci80 <- ci_list[["80"]]

    R1_per_sample <- extract_R1_per_sample(R01, samp)

    preds <- list(
      dataset = ds, samples = samp, cell_types = colnames(p_hat),
      p_hat = p_hat, p_hat_se = p_hat_se,
      ci = ci_list,
      R01 = R01, R1 = unwrap(R01)$R1, R1_per_sample = R1_per_sample,
      individuals = levels(factor(colData(sce)$individual)),
      fit = fit)

    cts <- colnames(p_hat)
    long <- do.call(rbind, lapply(rownames(p_hat), function(s) {
      data.frame(dataset = ds, sample = s, cell_type = cts,
        proportion = p_hat[s, cts], se = p_hat_se[s, cts],
        ci95_l = ci95$ci_l[s, cts], ci95_r = ci95$ci_r[s, cts],
        ci90_l = ci90$ci_l[s, cts], ci90_r = ci90$ci_r[s, cts],
        ci80_l = ci80$ci_l[s, cts], ci80_r = ci80$ci_r[s, cts],
        R1 = unname(R1_per_sample[s]),
        row.names = NULL, check.names = FALSE)
    }))

    mets <- mead_metrics(p_hat, gt_common, ci_list)

    write_output(saveRDS, preds,         file.path(pred_dir, paste0(ds, "_mead_predictions.rds")))
    write_output(saveRDS, R1_per_sample, file.path(r1_dir,   paste0(ds, "_R1_per_sample.rds")))
    write_output(saveRDS, mets,          file.path(met_dir,  paste0(ds, "_metrics.rds")))
    write_output(write.csv, long, file.path(pred_dir, paste0(ds, "_mead_long.csv")), row.names = FALSE)

    write_props(p_hat,    file.path(tsv_mean, paste0(ds, "_mead_mean.tsv")))
    write_props(p_hat_se, file.path(tsv_se,   paste0(ds, "_mead_se.tsv")))

    for (lv in names(ci_list)) {
      lo <- fill_na(ci_list[[lv]]$ci_l, p_hat)
      hi <- fill_na(ci_list[[lv]]$ci_r, p_hat)
      write_props(lo$mat, file.path(tsv_base, lv, "lower",
                                    paste0(ds, "_mead_ci", lv, "_lower.tsv")))
      write_props(hi$mat, file.path(tsv_base, lv, "upper",
                                    paste0(ds, "_mead_ci", lv, "_upper.tsv")))
      na_report[[length(na_report) + 1L]] <- data.frame(
        dataset = ds, ci_level = lv,
        n_samples = nrow(p_hat), n_celltypes = ncol(p_hat),
        n_cells = prod(dim(p_hat)),
        na_ci_l = lo$n_na, na_ci_r = hi$n_na,
        na_p_hat = sum(is.na(p_hat)), na_se = sum(is.na(p_hat_se)),
        stringsAsFactors = FALSE)
    }

    message("  saved predictions/R1/metrics/tsv for ", ds)
    message(sprintf("  overall r = %.3f | RMSE = %.4f | coverage 95/90/80 = %.2f/%.2f/%.2f",
                    mets$overall_r, mets$overall_rmse,
                    mets$ci_coverage[["95"]], mets$ci_coverage[["90"]], mets$ci_coverage[["80"]]))

    list(preds = preds, R1 = R1_per_sample, mets = mets)

  }, error = function(e) {
    warning(ds, ": MEAD failed -- ", conditionMessage(e)); NULL
  })

  if (!is.null(res)) {
    all_preds[[ds]]   <- res$preds
    all_R1[[ds]]      <- res$R1
    all_metrics[[ds]] <- res$mets
  }

  st_after <- tsv_status(ds)

  run_status[[length(run_status) + 1L]] <- data.frame(
    dataset = ds,
    status = if (is.null(res)) "failed" else "complete",
    n_tsv_present = sum(st_after), n_tsv_expected = length(st_after),
    stringsAsFactors = FALSE)
}

write_output(saveRDS, all_preds,   file.path(out_base, paste0("all_mead_predictions", task_tag, ".rds")))
write_output(saveRDS, all_R1,      file.path(out_base, paste0("all_R1_per_sample", task_tag, ".rds")))
write_output(saveRDS, all_metrics, file.path(out_base, paste0("all_mead_metrics_combined", task_tag, ".rds")))

if (length(run_status)) {
  run_status <- do.call(rbind, run_status)
  write_output(write.table, run_status, file.path(out_base, paste0("run_status", task_tag, ".tsv")),
              sep = "\t", quote = FALSE, row.names = FALSE)
  cat("\n"); print(run_status, row.names = FALSE)
}

# Only datasets recomputed in this session contribute NA counts; the report is
# appended to rather than replaced so earlier runs are not lost.
if (length(na_report)) {
  na_report <- do.call(rbind, na_report)
  na_file <- file.path(tsv_base, paste0("na_report", task_tag, ".txt"))
  header_needed <- !file.exists(na_file)

  con <- file(na_file, open = if (header_needed) "wt" else "at")
  if (header_needed) {
    writeLines(c("MEAD mismatch run (healthy reference) - NA report",
                 paste0("reference: ", cov_train),
                 "NA values in ci_l / ci_r were replaced with the corresponding p_hat estimate.",
                 ""), con)
  }
  writeLines(paste0("# session ", format(Sys.time(), "%Y-%m-%d %H:%M:%S")), con)
  write_output(write.table, na_report, con, sep = "\t", quote = FALSE, row.names = FALSE,
              col.names = header_needed)
  close(con)
  print(na_report)
} else {
  message("\nNo datasets recomputed, NA report unchanged.")
}

cat("\nDone.\n  results: ", out_base, "\n  tsv:     ", tsv_base, "\n", sep = "")
