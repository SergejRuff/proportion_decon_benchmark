

suppressPackageStartupMessages(library(ggplot2))



quasar <- list.files("/home/sergej/Schreibtisch/program/quasar/R/", full.names = TRUE)
lapply(quasar, source)


if(.Platform$OS.type == "unix"){
  os_prefix <- "/home/ag_bioinf/"
}else{
  os_prefix <- "G:/tiergenomik/AG_bioinf/"
}

cov_gt = "/home/sergej/Schreibtisch/program/10_compare_deconvolution_methods/analysis/data_derived/real_bulk_pbmc_8k/bulk/rds_files/"

base_py <- file.path(
  "/home/sergej/Schreibtisch/program/proportion_decon_benchmark",
  "methods_python/run_meth_realbulk/output"
)

paths <- list(
  sieve_mean = file.path(base_py, "rna_sieve/mean",
                         "GSE120502_rnasieve_realdata_proportions.tsv"),
  sieve_sd   = file.path(base_py, "rna_sieve/standard_deviations",
                         "GSE120502_rnasieve_realdata_sd.tsv"),
  mead_mean  = file.path(base_py, "mead_hpc/mean",
                         "GSE120502_mead_mean.tsv"),
  mead_se    = file.path(base_py, "mead_hpc/standard_error",
                         "GSE120502_mead_se.tsv"),
  quasar     = "/home/sergej/Schreibtisch/program/poster_results.RDS"
)


ct_map <- c(
  # "CD4T"     = "CD4Tcells",
  # "Monocyte" = "Monocytes"
)


sample_map <- c()


qz_get <- function(obj, candidates) {
  hit <- intersect(candidates, names(obj))
  if (length(hit)) obj[[hit[1]]] else NULL
}


read_tsv_mat <- function(path) {
  if (!file.exists(path)) stop("File not found: ", path)
  df <- utils::read.delim(path, check.names = FALSE, stringsAsFactors = FALSE)
  if (!is.numeric(df[[1]])) {
    rn <- as.character(df[[1]])
    df <- df[, -1, drop = FALSE]
    rownames(df) <- make.unique(rn)
  }
  m <- as.matrix(df)
  storage.mode(m) <- "double"
  m
}


canon <- function(x) {
  x <- tolower(trimws(as.character(x)))
  x <- gsub("[^a-z0-9]", "", x)
  repeat {
    y <- sub("(cells|cell)$", "", x)
    if (identical(y, x)) break
    x <- y
  }
  sub("s$", "", x)
}

apply_map <- function(x, map) {
  if (!length(map)) return(x)
  hit <- match(x, names(map))
  x[!is.na(hit)] <- unname(map[hit[!is.na(hit)]])
  x
}

#
orient <- function(m, gt, label) {
  score <- function(a, b) length(intersect(canon(a), canon(b)))
  if (score(colnames(m), colnames(gt)) >= score(rownames(m), colnames(gt))) m
  else {
    message("  ", label, ": transposed (cell types were on rows)")
    t(m)
  }
}


align_unc <- function(unc, mean_m, label) {
  ov <- function(a, b) length(intersect(canon(a), canon(b)))
  if (ov(colnames(unc), colnames(mean_m)) + ov(rownames(unc), rownames(mean_m)) <
      ov(rownames(unc), colnames(mean_m)) + ov(colnames(unc), rownames(mean_m))) {
    message("  ", label, ": transposed to match its mean table")
    unc <- t(unc)
  }
  if (!identical(dim(unc), dim(mean_m)))
    stop(label, ": dimensions ", paste(dim(unc), collapse = "x"),
         " do not match the mean table ", paste(dim(mean_m), collapse = "x"))

  axis_idx <- function(target, have, axis) {
    idx <- match(canon(target), canon(have))
    if (!anyNA(idx)) {
      if (!identical(idx, seq_along(idx)))
        message("  ", label, ": ", axis, " reordered by name")
      return(idx)
    }
    warning(label, ": ", axis, " names do not match the mean table (",
            paste(utils::head(have, 2), collapse = ", "),
            " vs ", paste(utils::head(target, 2), collapse = ", "),
            ") -- assuming identical ORDER.", call. = FALSE)
    seq_along(target)
  }

  unc <- unc[axis_idx(rownames(mean_m), rownames(unc), "rows"),
             axis_idx(colnames(mean_m), colnames(unc), "columns"),
             drop = FALSE]
  dimnames(unc) <- dimnames(mean_m)
  unc
}


gt_like <- function(gt, target, label) {
  ct_t <- apply_map(colnames(target), ct_map)
  sp_t <- apply_map(rownames(target), sample_map)

  ct_idx <- match(canon(ct_t), canon(colnames(gt)))
  sp_idx <- match(sp_t, rownames(gt))
  if (all(is.na(sp_idx)))                       # fall back to fuzzy sample ids
    sp_idx <- match(canon(sp_t), canon(rownames(gt)))

  miss_ct <- colnames(target)[is.na(ct_idx)]
  if (length(miss_ct))
    warning(label, ": no ground truth for cell type(s) ",
            paste(miss_ct, collapse = ", "),
            " -- they will be all NA. Add them to `ct_map`.", call. = FALSE)

  n_sp <- sum(!is.na(sp_idx))
  message(sprintf("  %-12s %d/%d samples and %d/%d cell types matched to gt",
                  paste0(label, ":"), n_sp, nrow(target),
                  sum(!is.na(ct_idx)), ncol(target)))
  if (!n_sp)
    stop(label, ": no sample ids in common with the ground truth. ",
         "Method ids: ", paste(utils::head(rownames(target), 3), collapse = ", "),
         " | gt ids: ", paste(utils::head(rownames(gt), 3), collapse = ", "))

  out <- matrix(NA_real_, nrow(target), ncol(target),
                dimnames = dimnames(target))
  ok_sp <- !is.na(sp_idx); ok_ct <- !is.na(ct_idx)
  out[ok_sp, ok_ct] <- gt[sp_idx[ok_sp], ct_idx[ok_ct], drop = FALSE]
  out
}

#' Pull the QUASAR fit for one dataset out of a results container.
pick_quasar <- function(obj, dataset = "GSE120502", depth = 0L) {
  is_fit <- function(x)
    is.list(x) && (!is.null(x$cell_proportions) || !is.null(x$mean) ||
                   (!is.null(x$fit) && is.list(x$fit)))
  if (is_fit(obj)) return(obj)
  if (is.list(obj) && depth < 3L) {
    nms <- names(obj)
    ord <- if (!is.null(nms)) {
      c(grep(dataset, nms, ignore.case = TRUE), seq_along(obj))
    } else seq_along(obj)
    for (i in unique(ord)) {
      got <- try(pick_quasar(obj[[i]], dataset, depth + 1L), silent = TRUE)
      if (!inherits(got, "try-error")) return(got)
    }
  }
  stop("Could not locate a QUASAR fit for '", dataset,
       "'. Inspect the object with str(quasar_raw, max.level = 2) and pass ",
       "the right element directly.")
}


message("Loading ground truth ...")
bulk <- readRDS(list.files(cov_gt, full.names = TRUE)[[3]])
gt   <- as.matrix(bulk$ground_truth_proportions)
storage.mode(gt) <- "double"
message("  gt: ", nrow(gt), " samples x ", ncol(gt), " cell types (",
        paste(colnames(gt), collapse = ", "), ")")

message("Loading QUASAR ...")
quasar_raw <- readRDS(paths$quasar)

quasar_obj <- pick_quasar(quasar_raw, "GSE120502")
q_fit      <- if (!is.null(quasar_obj$fit)) quasar_obj$fit else quasar_obj
q_mean     <- as.matrix(qz_get(q_fit, c("cell_proportions", "mean")))
message("  QUASAR fit: ", nrow(q_mean), " samples x ", ncol(q_mean),
        " cell types (", paste(colnames(q_mean), collapse = ", "), ")")

message("Loading RNA-Sieve and MEAD ...")

sieve_mean <- orient(read_tsv_mat(paths$sieve_mean), gt, "RNA-Sieve mean")
mead_mean  <- orient(read_tsv_mat(paths$mead_mean),  gt, "MEAD mean")

sieve_sd <- align_unc(read_tsv_mat(paths$sieve_sd), sieve_mean, "RNA-Sieve sd")
mead_se  <- align_unc(read_tsv_mat(paths$mead_se),  mead_mean,  "MEAD se")



message("Matching to ground truth ...")
gt_quasar <- gt_like(gt, q_mean,     "QUASAR")
gt_sieve  <- gt_like(gt, sieve_mean, "RNA-Sieve")
gt_mead   <- gt_like(gt, mead_mean,  "MEAD")



other_methods <- list(
  "RNA-Sieve" = list(mean = sieve_mean, sd = sieve_sd, gt = gt_sieve),
  "MEAD"      = list(mean = mead_mean,  sd = mead_se,  gt = gt_mead)
)

p_each <- quasar_picp_curve(
  quasar    = quasar_obj,
  gt        = gt_quasar,
  methods   = other_methods,
  cell_type = "each",
  interval  = c("pi", "ci"),
  levels    = seq(0, 1, by = 0.01),
  na_action = "penalize",
  title     = "GSE120502 - calibration: desired vs estimated coverage",
  xlab      = "Desired coverage (nominal)",
  ylab      = "Estimated coverage (observed)"
)

print(p_each)

p_all <- quasar_picp_curve(
  quasar    = quasar_obj,
  gt        = gt_quasar,
  methods   = other_methods,
  interval  = c("pi"),
  levels    = seq(0, 1, by = 0.01)
)

print(p_all)

metrics <- attr(p_each, "picp_metrics")
curve   <- attr(p_each, "picp_curve")
na_rep  <- attr(p_each, "picp_na")

print(metrics, row.names = FALSE)
print(attr(p_all, "picp_metrics"), row.names = FALSE)


at95 <- curve[abs(curve$level - 0.95) < 1e-9, , drop = FALSE]
at95 <- at95[order(at95$cell_type, at95$method), ]
print(at95, row.names = FALSE)



chk <- {
  inside <- abs(gt_sieve - sieve_mean) <= stats::qnorm(0.975) * sieve_sd
  inside[!is.finite(inside)] <- FALSE
  colMeans(inside)
}

from_curve <- at95[at95$method == "RNA-Sieve", c("cell_type", "picp")]
print(data.frame(
  cell_type = from_curve$cell_type,
  by_hand   = round(chk[as.character(from_curve$cell_type)], 4),
  by_curve  = round(from_curve$picp, 4),
  row.names = NULL
))


message("cor(mean, sd) for RNA-Sieve: ",
        round(stats::cor(as.vector(sieve_mean), as.vector(sieve_sd),
                         use = "complete.obs"), 3))