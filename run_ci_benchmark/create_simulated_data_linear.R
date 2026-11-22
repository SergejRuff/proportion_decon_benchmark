#!/usr/bin/env Rscript
## Known-function benchmark: x = S p, exact training labels f(x) = p.
## No label perturbation. Fresh training compositions in every repetition;
## test compositions are fixed and shared across signature-similarity settings.
## CI_SIGNATURE_MIXES (default 0,0.5,0.9) mixes each signature towards the
## common signature. Each setting defines a different identifiable inverse f.
## CI_N_REPETITIONS=10, CI_N_TRAIN_SIM=10000, CI_N_TEST_SIM=1000.
## Outputs are separate from the old simulated_data_lin_k* experiments.
options(stringsAsFactors = FALSE)
PROJ <- Sys.getenv("CI_PROJ", "/mnt/ceph-hdd/cold/nhr_ni_starter_26854/bulk_deconvolution")
CI_DIR <- Sys.getenv("CI_DIR", file.path(PROJ, "data/data_derived/benchmark_ci"))
TRAIN_FILE <- Sys.getenv("COVID_TRAIN_FILE", file.path(PROJ, "data/data_derived/covid_immune_atlas/rdsfiles/train_bulk.rds"))
MIXES <- as.numeric(strsplit(Sys.getenv("CI_SIGNATURE_MIXES", "0,0.5,0.9"), ",")[[1]])
N_REP <- as.integer(Sys.getenv("CI_N_REPETITIONS", "10"))
N_TRAIN <- as.integer(Sys.getenv("CI_N_TRAIN_SIM", "10000"))
N_TEST <- as.integer(Sys.getenv("CI_N_TEST_SIM", "1000"))
SEED <- as.integer(Sys.getenv("CI_SIM_SEED", "20261122"))
CELLS <- 500
stopifnot(length(MIXES) > 0L, all(is.finite(MIXES)), all(MIXES >= 0 & MIXES < 1),
          !anyDuplicated(MIXES), N_REP >= 2L, N_TRAIN > 10L, N_TEST > 1L,
          is.finite(SEED), SEED > 0L)
if (nzchar(Sys.getenv("CI_KAPPA")) || nzchar(Sys.getenv("CI_KAPPAS")))
  stop("This experiment uses exact labels. Unset CI_KAPPA and CI_KAPPAS.")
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
scenario_ids <- paste0("exact_mix", vapply(MIXES, function(x) format(x, trim = TRUE, scientific = FALSE), character(1)))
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
p_test <- rdirichlet(N_TEST, alpha, SEED + 2L)
dimnames(p_test) <- list(sprintf("test_%04d", seq_len(N_TEST)), cts)
train_samples <- sprintf("train_%05d", seq_len(N_TRAIN))
rm(tr, X, P); invisible(gc())

## Preflight identifiability for every setting before writing large datasets.
signatures <- lapply(MIXES, function(mix) (1 - mix) * S + mix * rowMeans(S))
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
for (j in seq_along(MIXES)) {
  data_dir <- data_dirs[j]
  sig <- signatures[[j]]
  save_rds(sig, file.path(data_dir, "signatures.rds"))
  save_rds(sig %*% t(p_test) * CELLS, file.path(data_dir, "test_expression.rds"))
  save_rds(p_test, file.path(data_dir, "test_function_values.rds"))
  rows <- vector("list", N_REP)
  for (r in seq_len(N_REP)) {
    simulation_seed <- SEED + 1000L + r
    # Same composition draws across settings: a paired comparison of functions.
    p <- rdirichlet(N_TRAIN, alpha, simulation_seed)
    dimnames(p) <- list(train_samples, cts)
    rel <- file.path("repetitions", sprintf("rep_%03d.rds", r))
    path <- file.path(data_dir, rel)
    # Save compositions compactly; the runner reconstructs exact expression
    # from the checksummed signatures instead of storing R large gene matrices.
    save_rds(list(repetition = r, simulation_seed = simulation_seed,
                  ground_truth_proportions = p), path)
    rows[[r]] <- data.frame(repetition = r, task_id = r - 1L,
      simulation_seed = simulation_seed, fit_seed = SEED + 100000L + r,
      file = rel, md5 = md5(path))
    jobs[[length(jobs) + 1L]] <- data.frame(task_id = length(jobs),
      scenario = scenario_ids[j], repetition = r, repetition_task_id = r - 1L)
  }
  shared <- c("test_expression.rds", "test_function_values.rds", "signatures.rds")
  manifest <- list(version = 4L, design = "exact_linear", scenario = scenario_ids[j],
    target = "Exact composition p = f(x), where x = S p; no label noise",
    label_model = "deterministic", signature_mix = MIXES[j],
    training_resampled = TRUE, training_storage = "compositions_plus_signatures",
    config = list(seed = SEED, train_file = TRAIN_FILE, n_repetitions = N_REP,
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
save_rds(list(version = 1L, scenarios = scenario_ids, jobs = jobs), suite_path)
write.csv(jobs, file.path(CI_DIR, "exact_tasks.csv"), row.names = FALSE)
message("Saved exact-label simulation to ", CI_DIR,
        "\nSubmit sbatch --array=0-", nrow(jobs) - 1L,
        " run_quasar_ci.sbatch (", nrow(jobs), " fits in total).")
