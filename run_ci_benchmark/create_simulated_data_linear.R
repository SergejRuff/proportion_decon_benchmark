#!/usr/bin/env Rscript
## =====================================================================
## CI/PI benchmark data with a known regression function (linear mixing).
##
## A controlled calibration experiment in the sense of Sluijterman et al. (2024):
## the regression function is known exactly and does not come from QUASAR.
##
##   signatures S (genes x cell types): mean expression per cell type, estimated by least
##     squares from the COVID atlas training pseudobulks (X ~ S P'), negatives set to 0
##   compositions p ~ Dirichlet(alpha), alpha = A_SCALE * mean atlas composition + A_FLOOR
##   expression   x = S p * CELLS                      (noise-free; f(x) = p exactly, S has full rank)
##   labels       y_r ~ Dirichlet(kappa * p)           (repetition r; aleatoric noise for the PI)
##   CI target: p of the test points;  PI target: a fresh y ~ Dirichlet(kappa * p)
##
## Training and test points come from the same generator (in-distribution, no donor shift).
## Only the label noise changes between repetitions. Same file layout and manifest as
## create_simulated_data_composition.R, so run_quasar_ci.R / plot_ci_benchmark.R work with
## CI_DESIGN=lin.
##
## Usage:   Rscript create_simulated_data_linear.R
## Env (defaults in brackets):
##   CI_PROJ           HPC project folder                   [/mnt/ceph-hdd/cold/nhr_ni_starter_26854/bulk_deconvolution]
##   CI_DIR            output base folder                   [<CI_PROJ>/data/data_derived/benchmark_ci]
##   CI_KAPPAS         kappa levels                         [20]
##   CI_N_REPETITIONS  repetitions per kappa                [10]
##   at most 10 data sets in total (kappa levels x repetitions)
##   CI_N_TRAIN_SIM    training points                      [10000]
##   CI_N_TEST_SIM     test points                          [1000]
##   COVID_TRAIN_FILE  atlas training pseudobulks (to estimate S)
##                     [<CI_PROJ>/data/data_derived/covid_immune_atlas/rdsfiles/train_bulk.rds]
## On the HPC: sbatch create_simulated_data_linear.sbatch
## Output: <CI_DIR>/simulated_data_lin_k<kappa>/   (default: simulated_data_lin_k20, 10 repetitions)
## =====================================================================
options(stringsAsFactors = FALSE)

PROJ    <- Sys.getenv("CI_PROJ", "/mnt/ceph-hdd/cold/nhr_ni_starter_26854/bulk_deconvolution")
CI_DIR  <- Sys.getenv("CI_DIR", file.path(PROJ, "data/data_derived/benchmark_ci"))
KAPPAS  <- as.numeric(strsplit(Sys.getenv("CI_KAPPAS", "20"), ",")[[1]])
N_REP   <- as.integer(Sys.getenv("CI_N_REPETITIONS", "10"))
N_TRAIN <- as.integer(Sys.getenv("CI_N_TRAIN_SIM", "10000"))
N_TEST  <- as.integer(Sys.getenv("CI_N_TEST_SIM", "1000"))
TRAIN_FILE <- Sys.getenv("COVID_TRAIN_FILE", file.path(PROJ, "data/data_derived/covid_immune_atlas/rdsfiles/train_bulk.rds"))
if (!file.exists(TRAIN_FILE)) stop("Training pseudobulks not found: ", TRAIN_FILE)
CELLS   <- 500       # scale of x: counts of a 500-cell pseudobulk, as in the atlas pseudobulks
A_SCALE <- 10
A_FLOOR <- 1
SEED    <- 20261122L

stopifnot(length(KAPPAS) >= 1L, all(KAPPAS > 0), N_REP >= 2L, N_TRAIN > 100L, N_TEST > 10L)
if (length(KAPPAS) * N_REP > 10L) stop(length(KAPPAS), " kappa level(s) x ", N_REP, " repetitions: at most 10 data sets in total")

md5 <- function(path) unname(tools::md5sum(path))
save_rds <- function(x, path) {
  dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
  tmp <- paste0(path, ".tmp"); saveRDS(x, tmp); file.rename(tmp, path)
}
write_matrix <- function(x, path)
  utils::write.table(data.frame(sample = rownames(x), x, check.names = FALSE), path, sep = "\t", quote = FALSE, row.names = FALSE)
rdirichlet <- function(n, alpha, seed) {
  set.seed(seed)
  g <- matrix(stats::rgamma(n * length(alpha), shape = rep(alpha, each = n)), n, length(alpha))
  g / rowSums(g)
}
draw_labels <- function(p, kappa, seed) {
  set.seed(seed)
  g <- matrix(stats::rgamma(length(p), shape = as.vector(kappa * p)), nrow(p), ncol(p), dimnames = dimnames(p))
  if (any(rowSums(g) <= 0)) stop("Degenerate Dirichlet draw")
  g / rowSums(g)
}

## ---------------------------------------------------------------------
## Signatures from the atlas pseudobulks
## ---------------------------------------------------------------------
message("Estimating cell-type signatures from ", TRAIN_FILE)
tr <- readRDS(TRAIN_FILE)
X <- as.matrix(tr$bulk_expression_profiles)
P <- as.matrix(tr$ground_truth_proportions)
if (nrow(P) != ncol(X) && ncol(P) == ncol(X)) P <- t(P)
cell_types <- colnames(P)
X <- sweep(X, 2, colSums(X), "/") * 1e6                    # CPM, removes depth differences
S <- t(solve(crossprod(P), t(X %*% P)))                    # genes x cell types, least squares X ~ S P'
S[S < 0] <- 0
S <- S[rowSums(S) > 0, , drop = FALSE]
S <- sweep(S, 2, colSums(S), "/") * 1e6 / CELLS            # each signature: CPM per cell
genes <- rownames(S)
mean_comp <- colMeans(P)
rm(tr, X); invisible(gc())

sv <- svd(sweep(S, 2, sqrt(colSums(S^2)), "/"))$d
cond <- max(sv) / min(sv)
message(sprintf("Signatures: %d genes x %d cell types, condition number %.1f", nrow(S), ncol(S), cond))
if (!is.finite(cond) || min(sv) < 1e-8) stop("Signature matrix is not of full rank")

## ---------------------------------------------------------------------
## Compositions and expression (identical for every kappa)
## ---------------------------------------------------------------------
alpha <- A_SCALE * mean_comp + A_FLOOR
p_train <- rdirichlet(N_TRAIN, alpha, SEED + 1L)
p_test  <- rdirichlet(N_TEST,  alpha, SEED + 2L)
dimnames(p_train) <- list(sprintf("train_%05d", seq_len(N_TRAIN)), cell_types)
dimnames(p_test)  <- list(sprintf("test_%04d",  seq_len(N_TEST)),  cell_types)
train_expression <- S %*% t(p_train) * CELLS
test_expression  <- S %*% t(p_test)  * CELLS

## identifiability check: least squares recovers p from x exactly
rec <- t(solve(crossprod(S), crossprod(S, test_expression / CELLS)))
max_rec_err <- max(abs(rec - p_test))
message(sprintf("Identifiability: max |p_hat - p| on test points = %.2e", max_rec_err))
if (max_rec_err > 1e-6) stop("p is not recovered exactly from x")

shared <- c("training_expression.rds", "test_expression.rds", "training_function_values.rds",
            "test_function_values.rds", "signatures.rds")
first_dir <- NULL
for (kappa in KAPPAS) {
  data_dir <- file.path(CI_DIR, sprintf("simulated_data_lin_k%g", kappa))
  if (dir.exists(data_dir) && length(list.files(data_dir, all.files = TRUE, no.. = TRUE)))
    stop("Simulation directory is not empty: ", data_dir)
  dir.create(data_dir, recursive = TRUE, showWarnings = FALSE)
  message("kappa = ", kappa, " -> ", data_dir)
  if (is.null(first_dir)) {
    save_rds(train_expression, file.path(data_dir, "training_expression.rds"))
    save_rds(test_expression,  file.path(data_dir, "test_expression.rds"))
    save_rds(p_train, file.path(data_dir, "training_function_values.rds"))
    save_rds(p_test,  file.path(data_dir, "test_function_values.rds"))
    save_rds(S, file.path(data_dir, "signatures.rds"))
    first_dir <- data_dir
  } else {
    for (f in shared) {
      ok <- suppressWarnings(file.link(file.path(first_dir, f), file.path(data_dir, f)))
      if (!ok) file.copy(file.path(first_dir, f), file.path(data_dir, f))
    }
  }
  write_matrix(p_test, file.path(data_dir, "test_function_values.tsv"))

  rows <- vector("list", N_REP)
  for (r in seq_len(N_REP)) {
    simulation_seed <- SEED + 1000L + r
    labels <- draw_labels(p_train, kappa, simulation_seed)
    rel <- file.path("repetitions", sprintf("rep_%03d.rds", r))
    path <- file.path(data_dir, rel)
    save_rds(list(repetition = r, simulation_seed = simulation_seed, ground_truth_proportions = labels), path)
    rows[[r]] <- data.frame(repetition = r, task_id = r - 1L, simulation_seed = simulation_seed,
                            fit_seed = SEED + 100000L + r, file = rel, md5 = md5(path))
  }
  manifest <- list(
    version = 3L,
    design = "linear mixing of fixed cell-type signatures",
    target = "Composition p of each simulated mixture (x = S p, f(x) = p exactly)",
    label_model = "Dirichlet(kappa * p)",
    kappa = kappa,
    config = list(train_file = TRAIN_FILE, seed = SEED, n_repetitions = N_REP, kappa = kappa,
                  n_train = N_TRAIN, n_test = N_TEST, cells = CELLS, alpha = alpha,
                  a_scale = A_SCALE, a_floor = A_FLOOR, kappa_levels = KAPPAS),
    cell_types = cell_types, genes = genes,
    training_samples = rownames(p_train), test_samples = rownames(p_test),
    signature_condition_number = cond, identifiability_max_error = max_rec_err,
    repetitions = do.call(rbind, rows),
    shared_md5 = setNames(vapply(file.path(data_dir, shared), md5, character(1)), shared),
    source_md5 = c(training = md5(TRAIN_FILE)),
    created = format(Sys.time(), tz = "UTC", usetz = TRUE),
    session = capture.output(sessionInfo()))
  save_rds(manifest, file.path(data_dir, "manifest.rds"))
  utils::write.csv(manifest$repetitions, file.path(data_dir, "manifest.csv"), row.names = FALSE)
}
message(sprintf("Done: %d kappa level(s) x %d repetitions under %s", length(KAPPAS), N_REP, CI_DIR))
