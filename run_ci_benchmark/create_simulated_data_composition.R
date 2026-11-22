#!/usr/bin/env Rscript
## =====================================================================
## CI/PI benchmark data with the TRUE cell-type composition as the target.
##
## Replaces the frozen random-forest teacher of benchmark_ci/create_simulated_data.R.
## The teacher was a nonlinear function of log1p-CPM expression and therefore
## violated the linear-mixing structure (mixing two bulks mixes their
## compositions) that QUASAR's MixUp and OT alignment rely on. Here:
##
##   f0(x) = true composition of pseudobulk x (known from its cells; mixes linearly)
##   training labels, repetition r:  y_r ~ Dirichlet(kappa * f0)   (zeros stay zero)
##   CI target: f0 of the fixed test pseudobulks
##   PI target: a fresh y ~ Dirichlet(kappa * f0) (drawn in plot_ci_benchmark.R)
##
## Only the label noise changes between repetitions; expression is identical.
## One output folder per kappa, same file layout and manifest as the teacher
## benchmark, so run_quasar_ci.R and plot_ci_benchmark.R work unchanged.
## The label noise uses the same random streams for every kappa (seed + 1000 + r),
## so kappa levels differ only in the noise scale.
##
## Usage:
##   Rscript create_simulated_data_composition.R
## Environment (defaults in brackets):
##   CI_DIR            base folder                           [<CI_PROJ>/data/data_derived/benchmark_ci]
##   CI_KAPPAS         comma-separated kappa levels          [20,50,100]
##   CI_N_REPETITIONS  repetitions per kappa, at most 10     [10]
##   COVID_TRAIN_FILE  training pseudobulks (expression + true proportions)
##   COVID_TEST_FILE   test pseudobulks
## Output: <CI_DIR>/simulated_data_comp_k<kappa>/
## =====================================================================
options(stringsAsFactors = FALSE)

PROJ   <- Sys.getenv("CI_PROJ", "/mnt/ceph-hdd/cold/nhr_ni_starter_26854/bulk_deconvolution")
CI_DIR <- Sys.getenv("CI_DIR", file.path(PROJ, "data/data_derived/benchmark_ci"))
KAPPAS <- as.numeric(strsplit(Sys.getenv("CI_KAPPAS", "20,50,100"), ",")[[1]])
N_REP  <- as.integer(Sys.getenv("CI_N_REPETITIONS", "10"))
TRAIN_FILE <- Sys.getenv("COVID_TRAIN_FILE", file.path(PROJ, "data/data_derived/covid_immune_atlas/rdsfiles/train_bulk.rds"))
TEST_FILE  <- Sys.getenv("COVID_TEST_FILE", file.path(PROJ, "data/data_derived/covid_immune_atlas/rdsfiles/test/pseudobulk_run_1.rds"))
for (f in c(TRAIN_FILE, TEST_FILE)) if (!file.exists(f)) stop("Input not found: ", f)
SEED <- 20261101L

stopifnot(length(KAPPAS) >= 1L, all(is.finite(KAPPAS)), all(KAPPAS > 0), N_REP >= 2L)
if (N_REP > 10L) stop("CI_N_REPETITIONS = ", N_REP, ": at most 10 repetitions per kappa")

md5 <- function(path) unname(tools::md5sum(path))

save_rds <- function(x, path) {
  dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
  tmp <- paste0(path, ".tmp")
  saveRDS(x, tmp)
  file.rename(tmp, path)
}

write_matrix <- function(x, path) {
  utils::write.table(data.frame(sample = rownames(x), x, check.names = FALSE), path,
                     sep = "\t", quote = FALSE, row.names = FALSE)
}

read_bulk <- function(path) {
  x <- readRDS(path)
  e <- as.matrix(x$bulk_expression_profiles)
  p <- as.matrix(x$ground_truth_proportions)
  if (!is.null(colnames(p)) && setequal(colnames(p), colnames(e))) p <- t(p)
  if (is.null(rownames(p))) rownames(p) <- colnames(e)
  if (!setequal(rownames(p), colnames(e))) stop("Sample names of expression and proportions differ in ", path)
  p <- p[colnames(e), , drop = FALSE]
  if (any(!is.finite(e)) || any(e < 0) || any(colSums(e) <= 0)) stop("Invalid expression in ", path)
  if (any(p < 0) || any(abs(rowSums(p) - 1) > 1e-6)) stop("Proportions must be nonnegative and sum to one in ", path)
  list(expression = e, proportions = p, patient_metadata = x$bulk_patient_metadata)
}

## Dirichlet(kappa * f0) on the support of f0: absent cell types (f0 = 0) stay absent.
draw_labels <- function(f0, kappa, seed) {
  set.seed(seed)
  g <- matrix(stats::rgamma(length(f0), shape = as.vector(kappa * f0)), nrow(f0), ncol(f0), dimnames = dimnames(f0))
  if (any(rowSums(g) <= 0)) stop("Degenerate Dirichlet draw")
  g / rowSums(g)
}

## ---------------------------------------------------------------------
## Shared inputs (identical for every kappa)
## ---------------------------------------------------------------------
message("Reading pseudobulks")
tr <- read_bulk(TRAIN_FILE)
te <- read_bulk(TEST_FILE)
if (!setequal(colnames(tr$proportions), colnames(te$proportions))) stop("Train/test cell types differ")
cell_types <- colnames(tr$proportions)

if (!is.null(tr$patient_metadata$patient_id) && !is.null(te$patient_metadata$patient_id)) {
  shared_donors <- intersect(tr$patient_metadata$patient_id, te$patient_metadata$patient_id)
  if (length(shared_donors)) stop("Training and test donors overlap: ", paste(shared_donors, collapse = ", "))
}

# All shared genes: QUASAR receives the expression as in the regular pseudobulk benchmark and applies
# its own default gene filtering and normalisation.
genes <- intersect(rownames(tr$expression), rownames(te$expression))
train_expression <- tr$expression[genes, , drop = FALSE]
test_expression  <- te$expression[genes, , drop = FALSE]
f0_train <- tr$proportions[, cell_types, drop = FALSE]
f0_test  <- te$proportions[colnames(test_expression), cell_types, drop = FALSE]
source_samples   <- list(training = colnames(train_expression), test = colnames(test_expression))
patient_metadata <- list(training = tr$patient_metadata, test = te$patient_metadata)
source_md5 <- c(training = md5(TRAIN_FILE), test = md5(TEST_FILE))
rm(tr, te)
invisible(gc())

message(sprintf("%d genes, %d training and %d test pseudobulks, %d cell types; %.1f%% of training targets are zero",
                length(genes), ncol(train_expression), ncol(test_expression), length(cell_types),
                100 * mean(f0_train == 0)))

shared <- c("training_expression.rds", "test_expression.rds",
            "training_function_values.rds", "test_function_values.rds")
first_dir <- NULL

for (kappa in KAPPAS) {
  data_dir <- file.path(CI_DIR, sprintf("simulated_data_comp_k%g", kappa))
  if (dir.exists(data_dir) && length(list.files(data_dir, all.files = TRUE, no.. = TRUE))) {
    stop("Simulation directory is not empty: ", data_dir, ". Remove it or choose another CI_DIR.")
  }
  dir.create(data_dir, recursive = TRUE, showWarnings = FALSE)
  message("kappa = ", kappa, " -> ", data_dir)

  ## shared files: written once, hard-linked into the other kappa folders (copied if linking fails)
  if (is.null(first_dir)) {
    save_rds(train_expression, file.path(data_dir, "training_expression.rds"))
    save_rds(test_expression,  file.path(data_dir, "test_expression.rds"))
    save_rds(f0_train, file.path(data_dir, "training_function_values.rds"))
    save_rds(f0_test,  file.path(data_dir, "test_function_values.rds"))
    first_dir <- data_dir
  } else {
    for (f in shared) {
      ok <- suppressWarnings(file.link(file.path(first_dir, f), file.path(data_dir, f)))
      if (!ok) file.copy(file.path(first_dir, f), file.path(data_dir, f))
    }
  }
  write_matrix(f0_train, file.path(data_dir, "training_function_values.tsv"))
  write_matrix(f0_test,  file.path(data_dir, "test_function_values.tsv"))

  rows <- vector("list", N_REP)
  running_mean <- f0_train * 0
  for (r in seq_len(N_REP)) {
    simulation_seed <- SEED + 1000L + r
    labels <- draw_labels(f0_train, kappa, simulation_seed)
    running_mean <- running_mean + labels / N_REP
    rel <- file.path("repetitions", sprintf("rep_%03d.rds", r))
    path <- file.path(data_dir, rel)
    save_rds(list(repetition = r, simulation_seed = simulation_seed, ground_truth_proportions = labels), path)
    rows[[r]] <- data.frame(repetition = r, task_id = r - 1L, simulation_seed = simulation_seed,
                            fit_seed = SEED + 100000L + r, file = rel, md5 = md5(path))
  }

  manifest <- list(
    version = 2L,
    target = "True cell-type composition f0 of each pseudobulk",
    label_model = "Dirichlet(kappa * f0) on the support of f0 (absent cell types stay zero)",
    kappa = kappa,
    config = list(train_file = TRAIN_FILE, test_file = TEST_FILE, seed = SEED, n_repetitions = N_REP,
                  kappa = kappa, genes = "all shared genes", kappa_levels = KAPPAS),
    cell_types = cell_types, genes = genes,
    training_samples = colnames(train_expression), test_samples = colnames(test_expression),
    source_samples = source_samples, patient_metadata = patient_metadata,
    repetitions = do.call(rbind, rows),
    shared_md5 = setNames(vapply(file.path(data_dir, shared), md5, character(1)), shared),
    source_md5 = source_md5,
    created = format(Sys.time(), tz = "UTC", usetz = TRUE),
    session = capture.output(sessionInfo()))
  save_rds(manifest, file.path(data_dir, "manifest.rds"))
  utils::write.csv(manifest$repetitions, file.path(data_dir, "manifest.csv"), row.names = FALSE)

  diagnostics <- data.frame(cell_type = cell_types,
    training_mean = colMeans(f0_train), test_mean = colMeans(f0_test),
    simulated_mean = colMeans(running_mean),
    label_mean_rmse = sqrt(colMeans((running_mean - f0_train)^2)),
    expected_label_mean_rmse = sqrt(colMeans(f0_train * (1 - f0_train) / ((kappa + 1) * N_REP))),
    label_sd_median_nonzero = apply(sqrt(f0_train * (1 - f0_train) / (kappa + 1)), 2,
                                    function(v) stats::median(v[v > 0])))
  utils::write.csv(diagnostics, file.path(data_dir, "simulation_diagnostics.csv"), row.names = FALSE)
}

message(sprintf("Done: %d kappa level(s) x %d repetitions under %s", length(KAPPAS), N_REP, CI_DIR))
