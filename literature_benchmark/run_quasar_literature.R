#!/usr/bin/env Rscript
## QUASAR with SHAP on the two literature cohorts.
##   task 0 = covid (GSE152418, Arunachalam et al., Science 2020: bulk RNA-seq of PBMCs, 17 healthy
##            and 17 COVID-19 samples; covid/GSE152418_bulk.rds from covid/prepare_gse152418.R; no
##            per-sample truth, evaluated against directions reported in the literature; trained on the
##            benchmark's COVID immune atlas pseudobulks, train_bulk.rds + train_healthy_pb.RDS
##            concatenated on shared genes; atlas classes renamed to short names, see ATLAS_NAMES)
##   task 1 = hiv   (GSE199911; group-level CD4/CD8 ratios from the paper, no per-sample truth)
##   task 2 = covid_gse161918 (second COVID-19 cohort: GSE161918 bulk RNA-seq of PBMCs, 15 healthy and
##            33 COVID-19 donors, Moderate / Severe / Critical; covid/GSE161918_bulk.rds from
##            covid/prepare_gse161918.R; same reference and evaluation as task 0)
## Usage: Rscript run_quasar_literature.R <task id or dataset name>
## Output: <LIT_OUT_DIR>/<dataset>/quasar_fit.rds (full fit), quasar_result.rds (slim result
##         for plotting), quasar_shap.rds and predictions/*.tsv
## The fit is run without SHAP and saved first; SHAP follows in the same job (quasar_add_shap,
## QUASAR's default SHAP settings) and is added to quasar_result.rds when it finishes. Before SHAP,
## the network outputs (mean and Beta concentration per cell type) are checked for non-finite or
## extreme values and written to logs/shap_input_check.csv.
## RUN_SHAP=FALSE skips SHAP; SHAP_N_SAMPLES / SHAP_N_BACKGROUND change the SHAP settings.

options(stringsAsFactors = FALSE)
suppressPackageStartupMessages(library(Matrix))

PROJ      <- Sys.getenv("LIT_PROJ", "/mnt/ceph-hdd/cold/nhr_ni_starter_26854/bulk_deconvolution")
DATA_DIR  <- Sys.getenv("LIT_DATA_DIR", file.path(PROJ, "data/data_derived/data_literature_cov_hiv"))
OUT_DIR   <- Sys.getenv("LIT_OUT_DIR", file.path(PROJ, "output/quasar_literature"))
CODE_DIR  <- Sys.getenv("QUASAR_CODE_DIR", file.path(PROJ, "code/quasar_method/quasar_workflow/R"))
OVERWRITE <- identical(toupper(Sys.getenv("OVERWRITE", "FALSE")), "TRUE")
SEED      <- 20261119L

ATLAS_DIR <- Sys.getenv("LIT_ATLAS_DIR", file.path(PROJ, "data/data_derived/covid_immune_atlas/rdsfiles"))

DATASETS <- list(
  covid = list(train = c(covid   = file.path(ATLAS_DIR, "train_bulk.rds"),
                         healthy = file.path(ATLAS_DIR, "train_healthy_pb.RDS")),
               test  = file.path("covid", "GSE152418_bulk.rds")),
  hiv   = list(train = file.path("hiv", "hiv_training_bulk.rds"),
               test  = file.path("hiv", "GSE199911_annotated_bulk_expression.rds")),
  covid_gse161918 = list(train = c(covid   = file.path(ATLAS_DIR, "train_bulk.rds"),
                                   healthy = file.path(ATLAS_DIR, "train_healthy_pb.RDS")),
                         test  = file.path("covid", "GSE161918_bulk.rds"))
)

## Atlas class names -> short names used in tables and figures
ATLAS_NAMES <- c("B cell" = "B", "CD4 T cell" = "CD4", "CD8 T cell" = "CD8", "natural killer cell" = "NK",
                  "classical monocyte" = "Mono_Classical", "non-classical monocyte" = "Mono_Nonclassical",
                  "conventional dendritic cell" = "mDC", "plasmacytoid dendritic cell" = "pDC",
                  "neutrophil" = "Gr",
                  "plasmablast" = "Plasmablast", "platelet" = "Platelets")

log_msg <- function(...) message("[", format(Sys.time(), "%H:%M:%S"), "] ", ...)

args <- commandArgs(trailingOnly = TRUE)
task <- if (length(args)) args[[1]] else Sys.getenv("SLURM_ARRAY_TASK_ID", "")
if (!nzchar(task)) stop("Give a task id (0 = covid, 1 = hiv, 2 = covid_gse161918) or a dataset name")
ds <- if (task %in% names(DATASETS)) task else names(DATASETS)[as.integer(task) + 1L]
if (is.na(ds)) stop("Invalid task: ", task)

out_dir  <- file.path(OUT_DIR, ds)
pred_dir <- file.path(out_dir, "predictions")
dir.create(pred_dir, recursive = TRUE, showWarnings = FALSE)
fit_path    <- file.path(out_dir, "quasar_fit.rds")
result_path <- file.path(out_dir, "quasar_result.rds")
shap_path <- file.path(out_dir, "quasar_shap.rds")
log_dir   <- file.path(out_dir, "logs")
dir.create(log_dir, recursive = TRUE, showWarnings = FALSE)
RUN_SHAP  <- !identical(toupper(Sys.getenv("RUN_SHAP", "TRUE")), "FALSE")
if (file.exists(result_path) && !OVERWRITE) {
  done <- readRDS(result_path)
  if (!RUN_SHAP || !is.null(done$shap)) {
    log_msg("Result exists, skipping (set OVERWRITE=TRUE to replace): ", result_path)
    quit(save = "no", status = 0)
  }
  log_msg("Result exists without SHAP; refitting (a saved fit's torch networks cannot be reused)")
  rm(done)
}

src <- sort(list.files(CODE_DIR, pattern = "\\.[Rr]$", full.names = TRUE))
if (!length(src)) stop("No QUASAR R files in ", CODE_DIR)
invisible(lapply(src, function(f) suppressPackageStartupMessages(source(f))))
if (!exists("quasar", mode = "function")) stop("QUASAR code does not define quasar()")
if (requireNamespace("torch", quietly = TRUE))
  torch::torch_set_num_threads(max(1L, as.integer(Sys.getenv("SLURM_CPUS_PER_TASK", "1"))))

save_atomic <- function(object, path) {
  tmp <- paste0(path, ".partial")
  saveRDS(object, tmp)
  if (!file.rename(tmp, path)) stop("Cannot write ", path)
}

as_samples_by_celltypes <- function(m, samples) {
  m <- as.matrix(m)
  if (!is.null(rownames(m)) && all(samples %in% colnames(m)) && !all(samples %in% rownames(m))) m <- t(m)
  m[samples, , drop = FALSE]
}

write_tsv <- function(m, path) {
  utils::write.table(data.frame(sample = rownames(m), m, check.names = FALSE), path,
                     sep = "\t", quote = FALSE, row.names = FALSE)
}

log_msg("Dataset: ", ds)
resolve <- function(p) { out <- ifelse(startsWith(p, "/"), p, file.path(DATA_DIR, p)); names(out) <- names(p); out }
train_path <- resolve(DATASETS[[ds]]$train)
test_path  <- resolve(DATASETS[[ds]]$test)
for (p in c(train_path, test_path)) if (!file.exists(p)) stop("Missing input: ", p)
remove_gene_groups <- DATASETS[[ds]]$remove_gene_groups

test <- readRDS(test_path)
expr <- as.matrix(test$bulk_expression_profiles)
storage.mode(expr) <- "double"
samples <- colnames(expr)
log_msg("Test bulk: ", nrow(expr), " genes x ", ncol(expr), " samples")

read_train <- function(path, tag) {
  tr <- readRDS(path)
  x <- tr$bulk_expression_profiles
  p <- as.matrix(tr$ground_truth_proportions)
  if (nrow(p) != ncol(x) && ncol(p) == ncol(x)) p <- t(p)
  colnames(x) <- rownames(p) <- paste0(tag, "_", seq_len(ncol(x)))
  log_msg("  ", tag, ": ", nrow(x), " genes x ", ncol(x), " mixtures (", basename(path), ")")
  list(x = x, p = p)
}
if (length(train_path) == 1L) {
  train <- readRDS(train_path)
  ref <- list(bulk_expression_profiles = train$bulk_expression_profiles,
              ground_truth_proportions = train$ground_truth_proportions)
} else {
  parts <- Map(read_train, train_path, names(train_path))
  genes <- Reduce(intersect, lapply(parts, function(t) rownames(t$x)))
  cts <- colnames(parts[[1]]$p)
  for (t in parts) if (!setequal(colnames(t$p), cts)) stop("Training sets have different cell types")
  ref <- list(bulk_expression_profiles = do.call(cbind, lapply(parts, function(t) t$x[genes, , drop = FALSE])),
              ground_truth_proportions = do.call(rbind, lapply(parts, function(t) t$p[, cts, drop = FALSE])))
  log_msg("Concatenated ", length(parts), " training sets on ", length(genes), " shared genes")
  rm(parts)
}
if (startsWith(ds, "covid")) {
  miss <- setdiff(colnames(ref$ground_truth_proportions), names(ATLAS_NAMES))
  if (length(miss)) stop("No short name for atlas classes: ", paste(miss, collapse = ", "))
  colnames(ref$ground_truth_proportions) <- unname(ATLAS_NAMES[colnames(ref$ground_truth_proportions)])
}
if (exists("train")) rm(train)
invisible(gc())
log_msg("Training mixtures: ", nrow(ref$bulk_expression_profiles), " genes x ",
        ncol(ref$bulk_expression_profiles), " mixtures, ", ncol(ref$ground_truth_proportions), " cell types")

## Training steps: N_STEPS (set from the sbatch script, default 5000 = QUASAR default).
## N_ENSEMBLE exists only for quick smoke tests.
n_steps <- as.integer(Sys.getenv("N_STEPS", "5000"))
if (is.na(n_steps) || n_steps < 1L) stop("N_STEPS must be a positive integer")
overrides <- list(n_ensemble = Sys.getenv("N_ENSEMBLE", ""))
overrides <- lapply(overrides[nzchar(unlist(overrides))], as.integer)
if (length(overrides)) log_msg("Non-default settings (smoke test): ", paste(names(overrides), overrides, sep = "=", collapse = ", "))
## quasar()'s own SHAP defaults unless overridden
shap_settings <- list(explain_on = "bulk", n_explain = 1000L,
                      n_background = as.integer(Sys.getenv("SHAP_N_BACKGROUND", "1000")),
                      n_samples = as.integer(Sys.getenv("SHAP_N_SAMPLES", "200")),
                      keep_genes = "top", keep_top_genes = 300L, target = "distribution")
train_subset <- as.integer(Sys.getenv("TRAIN_SUBSET", "0"))
if (train_subset > 0L && train_subset < ncol(ref$bulk_expression_profiles)) {
  set.seed(SEED)
  keep <- sort(sample.int(ncol(ref$bulk_expression_profiles), train_subset))
  ref$bulk_expression_profiles <- ref$bulk_expression_profiles[, keep, drop = FALSE]
  ref$ground_truth_proportions <- ref$ground_truth_proportions[keep, , drop = FALSE]
  log_msg("Smoke test: training on ", train_subset, " mixtures")
}

started <- Sys.time()
if (!is.null(remove_gene_groups))
  log_msg("Removing gene groups: ", paste(names(remove_gene_groups), sapply(remove_gene_groups, paste, collapse = "|"), sep = " = ", collapse = "; "))
fit <- do.call(quasar, c(list(expr, ref = ref, shap = FALSE, seed_num = SEED, n_steps = n_steps,
                             remove_gene_groups = remove_gene_groups), overrides))
runtime <- as.numeric(difftime(Sys.time(), started, units = "mins"))
log_msg("QUASAR fit finished in ", round(runtime, 1), " min")
rm(ref)
invisible(gc())

fields <- c("cell_proportions", "ci_lower", "ci_upper", "pi_lower", "pi_upper",
            "epistemic_variance", "classical_variance", "model_variance", "dirichlet_variance")
fields <- intersect(fields, names(fit))
needed <- c("cell_proportions", "ci_lower", "ci_upper", "pi_lower", "pi_upper")
if (length(setdiff(needed, fields))) stop("QUASAR result lacks: ", paste(setdiff(needed, fields), collapse = ", "))
mats <- lapply(fit[fields], as_samples_by_celltypes, samples = samples)

if (startsWith(ds, "covid")) {
  sample_metadata <- test$sample_metadata[samples, , drop = FALSE]
  ground_truth <- NULL
  literature <- list(expected_changes = test$expected_changes, source = test$source)
} else {
  sd <- test$info$sample_details
  sample_metadata <- sd[match(samples, sd$sample_name), , drop = FALSE]
  rownames(sample_metadata) <- samples
  ground_truth <- NULL
  literature <- list(
    ratio = data.frame(group = c("control", "hiv"), median = c(1.62, 0.50),
                       q25 = c(1.24, 0.27), q75 = c(2.36, 0.69), p_value = "<0.001"),
    source = "Table 1, doi:10.3389/fcimb.2023.1074847; flow cytometry on whole blood (median, IQR)")
}

result <- c(mats, list(
  dataset = ds,
  shap = NULL,
  shap_settings = NULL,
  ci_level = if (!is.null(fit$ci)) fit$ci else 0.95,
  sample_metadata = sample_metadata,
  ground_truth = ground_truth,
  literature = literature,
  seed = SEED,
  non_default_settings = c(overrides, if (train_subset > 0L) list(train_subset = train_subset)),
  n_steps = n_steps,
  runtime_min = runtime,
  inputs = c(train = train_path, test = test_path),
  input_md5 = unname(tools::md5sum(c(train_path, test_path))),
  remove_gene_groups = remove_gene_groups,
  quasar_source_md5 = setNames(unname(tools::md5sum(src)), basename(src)),
  session = utils::capture.output(sessionInfo())
))

save_atomic(fit, fit_path)
save_atomic(result, result_path)
for (f in names(mats)) write_tsv(mats[[f]], file.path(pred_dir, paste0(ds, "_quasar_", f, ".tsv")))
log_msg("Saved proportions, CI and PI (without SHAP): ", result_path)

if (!RUN_SHAP) {
  log_msg("RUN_SHAP=FALSE: SHAP skipped")
  quit(save = "no", status = 0)
}

## Network outputs that SHAP differentiates: mean mu and Beta concentration a0 per cell type
shap_input_check <- function(fit, n_bg = 1000L) {
  model <- quasar_as_model(fit)
  x  <- t(quasar_align_genes(model, fit$bulks$target_norm))
  bg <- t(quasar_align_genes(model, fit$bulks$pseudobulk_norm))
  set.seed(SEED)
  bg <- bg[sort(sample.int(nrow(bg), min(n_bg, nrow(bg)))), , drop = FALSE]
  dev <- model$members[[1]]$net$parameters[[1]]$device
  rows <- list()
  for (m in seq_along(model$members)) {
    pred <- quasar_member_predictor(model$members[[m]])
    for (set in c("bulk", "background")) {
      M <- if (set == "bulk") x else bg
      out <- with_no_grad(pred(quasar_norm_per_batch(torch_tensor(M, dtype = torch_float32(), device = dev))))
      mu <- as.array(out$mu$cpu()); a0 <- as.array(out$a0$cpu())
      rows[[length(rows) + 1L]] <- data.frame(
        member = m, set = set, cell_type = model$celltypes,
        nonfinite_mu = colSums(!is.finite(mu)), nonfinite_a0 = colSums(!is.finite(a0)),
        min_mu = apply(mu, 2, min, na.rm = TRUE), max_mu = apply(mu, 2, max, na.rm = TRUE),
        min_a0 = apply(a0, 2, min, na.rm = TRUE), max_a0 = apply(a0, 2, max, na.rm = TRUE))
    }
  }
  do.call(rbind, rows)
}
chk <- tryCatch(shap_input_check(fit), error = function(e) { log_msg("SHAP input check failed: ", conditionMessage(e)); NULL })
if (!is.null(chk)) {
  utils::write.csv(chk, file.path(log_dir, "shap_input_check.csv"), row.names = FALSE)
  bad <- chk[chk$nonfinite_mu > 0 | chk$nonfinite_a0 > 0 | chk$max_a0 > 1e6 | chk$min_mu < 1e-7, ]
  if (nrow(bad)) {
    log_msg("Possibly degenerate network outputs before SHAP (non-finite, a0 > 1e6 or mu < 1e-7):")
    print(bad, row.names = FALSE)
  } else log_msg("SHAP input check: all network outputs finite and in range")
}

log_msg("SHAP started: ", paste(names(shap_settings), unlist(shap_settings), sep = "=", collapse = ", "))
shap_started <- Sys.time()
fit <- do.call(quasar_add_shap, c(list(fit), shap_settings[c("explain_on", "n_explain", "n_background", "n_samples",
                                                             "keep_genes", "keep_top_genes", "target")],
                                  list(seed = SEED, verbose = 1)))
shap_runtime <- as.numeric(difftime(Sys.time(), shap_started, units = "mins"))
log_msg("SHAP finished in ", round(shap_runtime, 1), " min")

result$shap <- fit$shap
result$shap_settings <- shap_settings
result$shap_runtime_min <- shap_runtime
save_atomic(fit$shap, shap_path)
save_atomic(result, result_path)
log_msg("Saved ", result_path, " (with SHAP)")
