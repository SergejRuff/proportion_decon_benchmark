#!/usr/bin/env Rscript
## Known-function benchmark: x = S p, exact training labels f(x) = p.
## By default no label perturbation (see CI_LABEL_KAPPA below). Fresh training compositions in every repetition;
## Three distinct functions: independently draw S_1, S_2, S_3 using the same
## signature generator, then freeze each matrix. No difficulty/similarity sweep.
## CI_N_RUNS=10 total fits, allocated 4/3/3 across the three functions.
## CI_N_TRAIN_SIM=10000, CI_N_TEST_SIM=1000; test compositions stay fixed.
## Optional label noise (Sluijterman-style: noisy targets around a known f(x)):
## CI_LABEL_KAPPA=<kappa> keeps x = S p and f(x) = p unchanged (same seeds, same compositions,
## same test points) and draws the training labels y ~ Dirichlet(kappa * p) and fixed noisy test
## targets y_test ~ Dirichlet(kappa * p_test). The CI is scored against f(x) = p, the PI against y_test.
## Unset (default): no noise, identical output to the noise-free experiment.
## Optional realistic test points: CI_TEST_FILE=<COVID test pseudobulk .rds> takes the true proportions of
## that held-out test file as f(x) (first CI_N_TEST_SIM samples) instead of drawing them from a Dirichlet fitted
## to the training data; the expression is x = S p as before. No training information enters the test points.
## Optional training compositions: CI_TRAIN_COMPOSITION=sparse draws, per training sample, a random subset of
## cell types (1..K, uniform) with flat Dirichlet(1) shares, so zeros and extreme proportions are covered
## without fitting the training distribution to the test file. CI_TRAIN_COMPOSITION=atlas_real resamples (with
## replacement) the real compositions of the training pseudobulks (COVID_TRAIN_FILE), i.e. the train split only.
## Default (atlas): Dirichlet(10 * atlas mean + 1).
## Optional test concentration: CI_TEST_CONCENTRATION=<c> (default 1) draws the Dirichlet test compositions from
## Dirichlet(c * alpha): same mean as the training distribution, c > 1 keeps test points away from its sparsely
## sampled edges. Training data are unchanged. Ignored with CI_TEST_FILE.
options(stringsAsFactors = FALSE)
PROJ <- Sys.getenv("CI_PROJ", "/mnt/ceph-hdd/cold/nhr_ni_starter_26854/bulk_deconvolution")
CI_DIR <- Sys.getenv("CI_DIR", file.path(PROJ, "data/data_derived/benchmark_ci"))
TRAIN_FILE <- Sys.getenv("COVID_TRAIN_FILE", file.path(PROJ, "data/data_derived/covid_immune_atlas/rdsfiles/train_bulk.rds"))
N_FUNCTIONS <- 3L
N_RUNS <- as.integer(Sys.getenv("CI_N_RUNS", "10"))
N_TRAIN <- as.integer(Sys.getenv("CI_N_TRAIN_SIM", "10000"))
N_TEST <- as.integer(Sys.getenv("CI_N_TEST_SIM", "1000"))
SEED <- as.integer(Sys.getenv("CI_SIM_SEED", "20261122"))
LABEL_KAPPA <- suppressWarnings(as.numeric(Sys.getenv("CI_LABEL_KAPPA", "Inf")))
if (is.na(LABEL_KAPPA) || LABEL_KAPPA <= 0) stop("CI_LABEL_KAPPA must be a positive number (unset = no label noise)")
NOISY <- is.finite(LABEL_KAPPA)
TEST_FILE <- Sys.getenv("CI_TEST_FILE", "")
TRAIN_COMPOSITION <- Sys.getenv("CI_TRAIN_COMPOSITION", "atlas")
if (!TRAIN_COMPOSITION %in% c("atlas", "sparse", "atlas_real")) stop("CI_TRAIN_COMPOSITION must be atlas, sparse or atlas_real")
TEST_CONC <- as.numeric(Sys.getenv("CI_TEST_CONCENTRATION", "1"))
if (!is.finite(TEST_CONC) || TEST_CONC <= 0) stop("CI_TEST_CONCENTRATION must be a positive number")
if (nzchar(TEST_FILE) && !file.exists(TEST_FILE)) stop("Test file not found: ", TEST_FILE)
CELLS <- 500
stopifnot(!is.na(N_RUNS), N_RUNS >= 2L * N_FUNCTIONS,
          N_TRAIN > 10L, N_TEST > 1L, is.finite(SEED), SEED > 0L)
REPETITIONS <- rep(N_RUNS %/% N_FUNCTIONS, N_FUNCTIONS)
if (N_RUNS %% N_FUNCTIONS > 0L)
  REPETITIONS[seq_len(N_RUNS %% N_FUNCTIONS)] <- REPETITIONS[seq_len(N_RUNS %% N_FUNCTIONS)] + 1L
if (any(nzchar(Sys.getenv(c("CI_KAPPA", "CI_KAPPAS", "CI_SIGNATURE_MIXES", "CI_N_REPETITIONS")))))
  stop("Unset old kappa/mix/repetition controls; use CI_N_RUNS for the total number of fits.")
if (!file.exists(TRAIN_FILE)) stop("Training pseudobulks not found: ", TRAIN_FILE)
md5 <- function(path) unname(tools::md5sum(path))
save_rds <- function(x, path) {
  dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
  tmp <- paste0(path, ".tmp")
  saveRDS(x, tmp)
  if (!file.rename(tmp, path)) stop("Cannot save ", path)
}
rdirichlet <- function(n, alpha, seed) {
  set.seed(seed)
  g <- matrix(rgamma(n * length(alpha), shape = rep(alpha, each = n)), n)
  if (any(rowSums(g) <= 0)) stop("Degenerate composition draw")
  g / rowSums(g)
}
## Sparse compositions: random support of size 1..K, flat Dirichlet(1) shares on it
rsparse <- function(n, k, seed) {
  set.seed(seed)
  p <- matrix(0, n, k)
  for (i in seq_len(n)) {
    on <- sample.int(k, sample.int(k, 1L))
    g <- rgamma(length(on), shape = 1)
    p[i, on] <- g / sum(g)
  }
  p
}
## Row-wise Dirichlet with mean p and precision kappa: label noise around f(x) = p
rdirichlet_rows <- function(p, kappa, seed) {
  set.seed(seed)
  g <- matrix(rgamma(length(p), shape = kappa * as.vector(p)), nrow(p))
  if (any(rowSums(g) <= 0)) stop("Degenerate noisy label draw")
  y <- g / rowSums(g)
  dimnames(y) <- dimnames(p)
  y
}
scenario_ids <- paste0("exact_f", seq_len(N_FUNCTIONS))
data_dirs <- file.path(CI_DIR, paste0("simulated_data_", scenario_ids))
suite_path <- file.path(CI_DIR, "exact_suite.rds")
if (file.exists(suite_path) || any(dir.exists(data_dirs)))
  stop("Exact simulation already exists. Use a new CI_DIR to generate a new experiment.")

## Estimate fixed signatures from correctly paired atlas pseudobulks.
tr <- readRDS(TRAIN_FILE)
X <- as.matrix(tr$bulk_expression_profiles)
P <- as.matrix(tr$ground_truth_proportions)
if (!is.null(colnames(P)) && setequal(colnames(P), colnames(X))) P <- t(P)
if (is.null(rownames(P)) || is.null(colnames(X)) ||
    anyDuplicated(rownames(P)) || anyDuplicated(colnames(X)) ||
    !setequal(rownames(P), colnames(X))) stop("Training sample names do not match")
P <- P[colnames(X), , drop = FALSE]
if (is.null(colnames(P)) || is.null(rownames(X)) || anyDuplicated(colnames(P)) ||
    anyDuplicated(rownames(X))) stop("Missing or duplicate cell-type/gene names")
if (any(!is.finite(X)) || any(X < 0) || any(colSums(X) <= 0) ||
    any(!is.finite(P)) || any(P < 0) || any(abs(rowSums(P) - 1) > 1e-6))
  stop("Invalid expression or composition input")
X <- sweep(X, 2, colSums(X), "/") * 1e6
S <- t(solve(crossprod(P), t(X %*% P)))
S[S < 0] <- 0
S <- S[rowSums(S) > 0, , drop = FALSE]
if (any(colSums(S) <= 0)) stop("Empty cell-type signature")
S <- sweep(S, 2, colSums(S), "/") * 1e6 / CELLS
cts <- colnames(P)
alpha <- 10 * colMeans(P) + 1
if (nzchar(TEST_FILE)) {
  tp <- as.matrix(readRDS(TEST_FILE)$ground_truth_proportions)
  if (!setequal(colnames(tp), cts)) stop("Test file cell types differ from training: ", paste(setdiff(union(colnames(tp), cts), intersect(colnames(tp), cts)), collapse = ", "))
  if (nrow(tp) < N_TEST) stop("Test file has only ", nrow(tp), " samples, CI_N_TEST_SIM = ", N_TEST)
  p_test <- tp[seq_len(N_TEST), cts, drop = FALSE]
  if (any(!is.finite(p_test)) || any(p_test < 0) || any(abs(rowSums(p_test) - 1) > 1e-6)) stop("Invalid test proportions in ", TEST_FILE)
} else {
  p_test <- rdirichlet(N_TEST, TEST_CONC * alpha, SEED + 2L)
}
dimnames(p_test) <- list(sprintf("test_%04d", seq_len(N_TEST)), cts)
train_samples <- sprintf("train_%05d", seq_len(N_TRAIN))
P_train_real <- P
rm(tr, X); invisible(gc())

## Draw three distinct, frozen signature matrices from the SAME distribution.
## Gene/cell-type multipliers have Gamma(shape=4, rate=4), mean 1 for every
## function. Column normalization preserves total expression. This randomness
## defines each function once; it is not noise added to labels or observations.
function_seeds <- SEED + 200000L + seq_len(N_FUNCTIONS)
signatures <- lapply(function_seeds, function(seed) {
  set.seed(seed)
  sig <- S * matrix(rgamma(length(S), shape = 4, rate = 4), nrow(S), ncol(S))
  sweep(sig, 2, colSums(sig), "/") * 1e6 / CELLS
})
for (j in 2:N_FUNCTIONS) for (i in seq_len(j - 1L))
  if (isTRUE(all.equal(signatures[[i]], signatures[[j]]))) stop("Functions are not distinct")
## Preflight exact recovery of p for each function.

conditions <- vapply(signatures, function(sig) {
  d <- svd(sweep(sig, 2, sqrt(colSums(sig^2)), "/"), nu = 0, nv = 0)$d
  if (min(d) < 1e-8) stop("Signature matrix is not of full rank")
  max(d) / min(d)
}, numeric(1))
recover_errors <- vapply(signatures, function(sig) {
  x <- sig %*% t(p_test) * CELLS
  max(abs(t(qr.solve(sig, x / CELLS)) - p_test))
}, numeric(1))
if (any(recover_errors > 1e-6)) stop("Failed exact recovery of p from x")

jobs <- list()
for (j in seq_len(N_FUNCTIONS)) {
  N_REP <- REPETITIONS[j]
  data_dir <- data_dirs[j]
  sig <- signatures[[j]]
  save_rds(sig, file.path(data_dir, "signatures.rds"))
  save_rds(sig %*% t(p_test) * CELLS, file.path(data_dir, "test_expression.rds"))
  save_rds(p_test, file.path(data_dir, "test_function_values.rds"))
  if (NOISY) save_rds(rdirichlet_rows(p_test, LABEL_KAPPA, SEED + 3L + 10L * j), file.path(data_dir, "test_noisy_targets.rds"))
  rows <- vector("list", N_REP)
  for (r in seq_len(N_REP)) {
    simulation_seed <- SEED + 1000L + r
    # Same composition draws across functions: a paired comparison of functions.
    p <- switch(TRAIN_COMPOSITION,
      sparse = rsparse(N_TRAIN, length(cts), simulation_seed),
      atlas_real = { set.seed(simulation_seed); P_train_real[sample.int(nrow(P_train_real), N_TRAIN, replace = TRUE), cts, drop = FALSE] },
      rdirichlet(N_TRAIN, alpha, simulation_seed))
    dimnames(p) <- list(train_samples, cts)
    rel <- file.path("repetitions", sprintf("rep_%03d.rds", r))
    path <- file.path(data_dir, rel)
    # Save compositions compactly; the runner reconstructs exact expression
    # from the checksummed signatures instead of storing R large gene matrices.
    # ground_truth_proportions = p builds the expression x = S p; training_labels are the targets
    # QUASAR is trained on (equal to p without label noise).
    labels <- if (NOISY) rdirichlet_rows(p, LABEL_KAPPA, simulation_seed + 500000L + 1000L * j) else p
    save_rds(list(repetition = r, simulation_seed = simulation_seed,
                  ground_truth_proportions = p, training_labels = labels), path)
    rows[[r]] <- data.frame(repetition = r, task_id = r - 1L,
      simulation_seed = simulation_seed, fit_seed = SEED + 100000L + r,
      file = rel, md5 = md5(path))
    jobs[[length(jobs) + 1L]] <- data.frame(task_id = length(jobs),
      scenario = scenario_ids[j], repetition = r, repetition_task_id = r - 1L)
  }
  shared <- c("test_expression.rds", "test_function_values.rds", "signatures.rds", if (NOISY) "test_noisy_targets.rds")
  manifest <- list(version = 5L, design = "exact_linear", scenario = scenario_ids[j],
    target = if (NOISY) "f(x) = p with x = S p; labels y ~ Dirichlet(kappa p)" else "Exact composition p = f(x), where x = S p; no label noise",
    label_model = if (NOISY) "dirichlet" else "deterministic", label_kappa = LABEL_KAPPA, function_id = paste0("f", j),
    function_seed = function_seeds[j],
    signature_generator = "Atlas signatures times iid Gamma(4,4), normalized per cell type",
    training_resampled = TRUE, training_storage = "compositions_plus_signatures",
    config = list(seed = SEED, train_file = TRAIN_FILE, test_file = TEST_FILE, train_composition = TRAIN_COMPOSITION, test_concentration = TEST_CONC,
                  n_repetitions = N_REP,
                  n_train = N_TRAIN, n_test = N_TEST, cells = CELLS, alpha = alpha),
    cell_types = cts, genes = rownames(sig), training_samples = train_samples,
    test_samples = rownames(p_test), signature_condition_number = conditions[j],
    identifiability_max_error = recover_errors[j], repetitions = do.call(rbind, rows),
    shared_md5 = setNames(vapply(file.path(data_dir, shared), md5, character(1)), shared),
    source_md5 = c(training = md5(TRAIN_FILE)), session = capture.output(sessionInfo()))
  save_rds(manifest, file.path(data_dir, "manifest.rds"))
  write.csv(manifest$repetitions, file.path(data_dir, "manifest.csv"), row.names = FALSE)
  message(scenario_ids[j], ": condition number ", signif(conditions[j], 4),
          "; max recovery error ", signif(recover_errors[j], 3))
}
jobs <- do.call(rbind, jobs)
save_rds(list(version = 2L, scenarios = scenario_ids, n_runs = N_RUNS, jobs = jobs, label_kappa = LABEL_KAPPA), suite_path)
write.csv(jobs, file.path(CI_DIR, "exact_tasks.csv"), row.names = FALSE)
message("Saved exact-label simulation to ", CI_DIR,
        "\nSubmit sbatch --array=0-", nrow(jobs) - 1L,
        " run_quasar_ci.sbatch (", nrow(jobs), " fits in total).")
