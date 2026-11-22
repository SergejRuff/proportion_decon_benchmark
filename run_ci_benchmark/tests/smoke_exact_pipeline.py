#!/usr/bin/env python3
"""End-to-end fixture test; the QUASAR double checks I/O, not model performance.
Requires Rscript, Matrix, ggplot2 and patchwork. All artifacts go to /tmp.
"""
import csv
import os
from pathlib import Path
import subprocess
import tempfile

CODE = Path(__file__).resolve().parents[1]
ROOT = Path(tempfile.mkdtemp(prefix="quasar-exact-test-"))
ENV = {k: v for k, v in os.environ.items()
       if not k.startswith(("CI_", "N_STEPS", "N_ENSEMBLE", "OVERWRITE", "QUASAR_CODE_DIR", "COVID_TRAIN_FILE"))}
ENV.update(CI_DIR=str(ROOT / "data"), COVID_TRAIN_FILE=str(ROOT / "train.rds"),
           QUASAR_CODE_DIR=str(ROOT / "mock"), CI_N_REPETITIONS="3",
           CI_N_TRAIN_SIM="40", CI_N_TEST_SIM="12", CI_SIGNATURE_MIXES="0,0.5,0.9")
(ROOT / "mock").mkdir()


def run(script, *args, env=None, fail=False):
    result = subprocess.run(["Rscript", "--vanilla", str(script), *map(str, args)],
                            env=env or ENV, text=True, capture_output=True)
    if (result.returncode != 0) != fail:
        raise AssertionError(result.stdout + result.stderr)
    return result.stdout + result.stderr


fixture = ROOT / "fixture.R"
fixture.write_text('''
set.seed(14)
p <- matrix(rexp(80 * 3), 80, 3); p <- p / rowSums(p)
dimnames(p) <- list(paste0("s", 1:80), c("T cell", "B cell", "monocyte"))
s <- matrix(runif(12 * 3, 1, 5), 12, 3)
s[1:3, ] <- s[1:3, ] + diag(20, 3)
s <- sweep(s, 2, colSums(s), "/")
dimnames(s) <- list(paste0("g", 1:12), colnames(p))
x <- s %*% t(p) * 1e6
# Reversed label row order tests name-based sample alignment.
saveRDS(list(bulk_expression_profiles=x, ground_truth_proportions=p[80:1, ]), Sys.getenv("COVID_TRAIN_FILE"))
''')
(ROOT / "mock" / "quasar.R").write_text('''
quasar <- function(bulk_e, ref, seed_num, n_ensemble=5L, n_steps=5000L, verbose=1, ci=0.95) {
  p <- ref$ground_truth_proportions
  x <- ref$bulk_expression_profiles
  stopifnot(identical(rownames(p), colnames(x)))
  s <- t(solve(crossprod(p), t(x %*% p)))
  stopifnot(max(abs(s %*% t(p) - x)) < 1e-5)
  truth <- t(qr.solve(s, bulk_e))
  offset <- if (seed_num %% 2L) 0.0002 else 0.002
  estimate <- sweep(truth, 2, c(offset, offset, -2 * offset), "+")
  half <- 0.001
  epi <- matrix((half / qt(0.975, n_ensemble-1))^2, nrow(truth), ncol(truth), dimnames=dimnames(truth))
  list(cell_proportions=estimate, epistemic_variance=epi, classical_variance=epi,
       model_variance=epi*0, dirichlet_variance=epi*4,
       ci_lower=pmax(estimate-half, 0), ci_upper=pmin(estimate+half, 1),
       pi_lower=pmax(estimate-0.02, 0), pi_upper=pmin(estimate+0.02, 1),
       pred_per_member=rep(list(estimate), n_ensemble), ci=ci)
}
''')
run(fixture)
run(CODE / "create_simulated_data_linear.R")
assert "already exists" in run(CODE / "create_simulated_data_linear.R", fail=True)
jobs = list(csv.DictReader((ROOT / "data" / "exact_tasks.csv").open()))
assert len(jobs) == 9
# Verify independent repeats, exact pairing, shared tests, and different functions.
verify = ROOT / "verify.R"
verify.write_text('''
base <- Sys.getenv("CI_DIR")
suite <- readRDS(file.path(base, "exact_suite.rds"))
tests <- list(); sigs <- list()
for (scenario in suite$scenarios) {
  d <- file.path(base, paste0("simulated_data_", scenario))
  m <- readRDS(file.path(d, "manifest.rds"))
  s <- readRDS(file.path(d, "signatures.rds"))
  p <- readRDS(file.path(d, "test_function_values.rds"))
  x <- readRDS(file.path(d, "test_expression.rds"))
  a <- readRDS(file.path(d, m$repetitions$file[1]))
  b <- readRDS(file.path(d, m$repetitions$file[2]))
  stopifnot(max(abs(t(qr.solve(s, x/500))-p)) < 1e-9,
    !identical(a$ground_truth_proportions, b$ground_truth_proportions),
    !identical(s %*% t(a$ground_truth_proportions), s %*% t(b$ground_truth_proportions)),
    is.null(m$kappa))
  tests[[scenario]] <- p; sigs[[scenario]] <- s
}
stopifnot(identical(tests[[1]], tests[[3]]), !identical(sigs[[1]], sigs[[3]]))
''')
run(verify)
for job in jobs:
    run(CODE / "run_quasar_ci.R", job["task_id"])
assert "Skipping existing" in run(CODE / "run_quasar_ci.R", 0)
assert "settings:" in run(CODE / "run_quasar_ci.R", 0, env={**ENV, "N_STEPS": "20"}, fail=True)
assert "Invalid suite task" in run(CODE / "run_quasar_ci.R", 99, fail=True)
run(CODE / "plot_ci_benchmark.R")
resdir = ROOT / "data" / "results_exact"
summary = list(csv.DictReader((resdir / "summary.csv").open()))
assert len(summary) == 3 * 4 * 2
for row in summary:
    assert row["target"] == "f(x)" and int(row["repetitions"]) == 3
    if row["interval"] == "PI":
        assert float(row["picp_mean"]) == 1
    else:
        assert abs(float(row["picp_mean"]) - 2 / 3) < 1e-10
        assert abs(float(row["picp_sd"]) - (1 / 3) ** 0.5) < 1e-10
predictions = list(csv.DictReader((resdir / "per_target_predictions.csv").open()))
assert len(predictions) == 3 * 12 * 3
assert all(float(r["sd_estimate"]) > 0 for r in predictions)
assert all(float(r["true_aleatoric_var"]) == 0 for r in predictions)
# Exported widths must be retained, even when analytic PI formulas would differ.
assert all(abs(float(r["mean_width"]) - (0.002 if r["interval"] == "CI" else 0.04)) < 1e-9
           for r in summary)
for name in ["ci_benchmark_grid", "coverage_by_cell_type", "ci_calibration"]:
    assert (resdir / (name + ".png")).stat().st_size > 1000
# Exercise per-scenario selection, independent subset training, and missing-fit reporting.
scenario = jobs[0]["scenario"]
subset_env = {**ENV, "CI_SCENARIO": scenario, "CI_N_TRAIN": "20"}
run(CODE / "run_quasar_ci.R", env=subset_env)
run(CODE / "plot_ci_benchmark.R", env=subset_env)
missing = ROOT / "data" / "output" / ("quasar_" + scenario) / "rds" / "rep_003.rds"
missing.rename(missing.with_suffix(".held"))
assert "2/3 fits available" in run(CODE / "plot_ci_benchmark.R")
missing.with_suffix(".held").rename(missing)
# Detect mismatched provenance rather than silently combining experiments.
tamper = ROOT / "tamper.R"
tamper.write_text('''
p <- commandArgs(TRUE)[1]; r <- readRDS(p); r$manifest_md5 <- "wrong"; saveRDS(r, p)
''')
run(tamper, missing)
assert "provenance differs" in run(CODE / "plot_ci_benchmark.R", fail=True)
print("PASS: exact-label generation, task mapping, runner, resume guards, subsets, metrics, plotting, missing fits and provenance")
print("Fixture artifacts:", ROOT)
