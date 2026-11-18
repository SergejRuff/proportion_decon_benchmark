#!/usr/bin/env Rscript
## QUASAR with SHAP on the two literature cohorts.
##   task 0 = covid (Liu et al. 2021, GSE161918; flow ground truth for 10 cell types)
##   task 1 = hiv   (GSE199911; group-level CD4/CD8 ratios from the paper, no per-sample truth)
## Usage: Rscript run_quasar_literature.R <task id or dataset name>
## Output: <LIT_OUT_DIR>/<dataset>/quasar_fit.rds (full fit), quasar_result.rds (slim result
##         for plotting) and predictions/*.tsv

options(stringsAsFactors = FALSE)
suppressPackageStartupMessages(library(Matrix))

PROJ      <- Sys.getenv("LIT_PROJ", "/mnt/ceph-hdd/cold/nhr_ni_starter_26854/bulk_deconvolution")
DATA_DIR  <- Sys.getenv("LIT_DATA_DIR", file.path(PROJ, "data/data_derived/data_literature_cov_hiv"))
OUT_DIR   <- Sys.getenv("LIT_OUT_DIR", file.path(PROJ, "output/quasar_literature"))
CODE_DIR  <- Sys.getenv("QUASAR_CODE_DIR", file.path(PROJ, "code/quasar_method/quasar_workflow/R"))
OVERWRITE <- identical(toupper(Sys.getenv("OVERWRITE", "FALSE")), "TRUE")
SEED      <- 20261119L

DATASETS <- list(
  covid = list(train = file.path("covid", "liu_training_bulk.rds"),
               test  = file.path("covid", "liu_test_data.rds")),
  hiv   = list(train = file.path("hiv", "hiv_training_bulk.rds"),
               test  = file.path("hiv", "GSE199911_annotated_bulk_expression.rds"))
)

log_msg <- function(...) message("[", format(Sys.time(), "%H:%M:%S"), "] ", ...)

args <- commandArgs(trailingOnly = TRUE)
task <- if (length(args)) args[[1]] else Sys.getenv("SLURM_ARRAY_TASK_ID", "")
if (!nzchar(task)) stop("Give a task id (0 = covid, 1 = hiv) or a dataset name")
ds <- if (task %in% names(DATASETS)) task else names(DATASETS)[as.integer(task) + 1L]
if (is.na(ds)) stop("Invalid task: ", task)

out_dir  <- file.path(OUT_DIR, ds)
pred_dir <- file.path(out_dir, "predictions")
dir.create(pred_dir, recursive = TRUE, showWarnings = FALSE)
fit_path    <- file.path(out_dir, "quasar_fit.rds")
result_path <- file.path(out_dir, "quasar_result.rds")
if (file.exists(result_path) && !OVERWRITE) {
  log_msg("Result exists, skipping (set OVERWRITE=TRUE to replace): ", result_path)
  quit(save = "no", status = 0)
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
train_path <- file.path(DATA_DIR, DATASETS[[ds]]$train)
test_path  <- file.path(DATA_DIR, DATASETS[[ds]]$test)
for (p in c(train_path, test_path)) if (!file.exists(p)) stop("Missing input: ", p)

test <- readRDS(test_path)
expr <- as.matrix(test$bulk_expression_profiles)
storage.mode(expr) <- "double"
samples <- colnames(expr)
log_msg("Test bulk: ", nrow(expr), " genes x ", ncol(expr), " samples")

train <- readRDS(train_path)
ref <- list(bulk_expression_profiles = train$bulk_expression_profiles,
            ground_truth_proportions = train$ground_truth_proportions)
rm(train)
invisible(gc())
log_msg("Training mixtures: ", nrow(ref$bulk_expression_profiles), " genes x ",
        ncol(ref$bulk_expression_profiles), " mixtures, ", ncol(ref$ground_truth_proportions), " cell types")

## QUASAR defaults; the env overrides exist only for quick smoke tests.
overrides <- list(n_steps = Sys.getenv("N_STEPS", ""), n_ensemble = Sys.getenv("N_ENSEMBLE", ""),
                  shap_n_background = Sys.getenv("SHAP_N_BACKGROUND", ""), shap_n_samples = Sys.getenv("SHAP_N_SAMPLES", ""))
overrides <- lapply(overrides[nzchar(unlist(overrides))], as.integer)
if (length(overrides)) log_msg("Non-default settings (smoke test): ", paste(names(overrides), overrides, sep = "=", collapse = ", "))
train_subset <- as.integer(Sys.getenv("TRAIN_SUBSET", "0"))
if (train_subset > 0L && train_subset < ncol(ref$bulk_expression_profiles)) {
  set.seed(SEED)
  keep <- sort(sample.int(ncol(ref$bulk_expression_profiles), train_subset))
  ref$bulk_expression_profiles <- ref$bulk_expression_profiles[, keep, drop = FALSE]
  ref$ground_truth_proportions <- ref$ground_truth_proportions[keep, , drop = FALSE]
  log_msg("Smoke test: training on ", train_subset, " mixtures")
}

started <- Sys.time()
fit <- do.call(quasar, c(list(expr, ref = ref, shap = TRUE, seed_num = SEED), overrides))
runtime <- as.numeric(difftime(Sys.time(), started, units = "mins"))
log_msg("QUASAR finished in ", round(runtime, 1), " min")
rm(ref)
invisible(gc())

fields <- c("cell_proportions", "ci_lower", "ci_upper", "pi_lower", "pi_upper",
            "epistemic_variance", "classical_variance", "model_variance", "dirichlet_variance")
fields <- intersect(fields, names(fit))
needed <- c("cell_proportions", "ci_lower", "ci_upper", "pi_lower", "pi_upper")
if (length(setdiff(needed, fields))) stop("QUASAR result lacks: ", paste(setdiff(needed, fields), collapse = ", "))
mats <- lapply(fit[fields], as_samples_by_celltypes, samples = samples)

if (ds == "covid") {
  le <- test$literature_expectations
  sample_metadata <- le$sample_metadata[samples, , drop = FALSE]
  ground_truth <- as.matrix(test$ground_truth_proportions)[samples, , drop = FALSE]
  literature <- le$expected_changes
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
  shap = fit$shap,
  ci_level = if (!is.null(fit$ci)) fit$ci else 0.95,
  sample_metadata = sample_metadata,
  ground_truth = ground_truth,
  literature = literature,
  seed = SEED,
  non_default_settings = c(overrides, if (train_subset > 0L) list(train_subset = train_subset)),
  runtime_min = runtime,
  inputs = c(train = train_path, test = test_path),
  input_md5 = unname(tools::md5sum(c(train_path, test_path))),
  quasar_source_md5 = setNames(unname(tools::md5sum(src)), basename(src)),
  session = utils::capture.output(sessionInfo())
))

save_atomic(fit, fit_path)
save_atomic(result, result_path)
for (f in names(mats)) write_tsv(mats[[f]], file.path(pred_dir, paste0(ds, "_quasar_", f, ".tsv")))
log_msg("Saved ", result_path)
