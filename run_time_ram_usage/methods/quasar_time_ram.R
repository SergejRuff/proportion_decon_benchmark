#!/usr/bin/env Rscript
# =============================================================================
# quasar_time_ram.R
#
# Runtime / memory benchmark for QUASAR (R, torch) on the HIV pseudobulks.
# Predictions are discarded; only timings and memory are written, in the same
# format as the other deep-learning methods (time_ram_config.R).
#
# Two scaling experiments (train 100 ... 20,000, test 10 ... 5,000):
#   TRAINING-SIZE : train size varies, test fixed at 1,000
#   TEST-SIZE     : test size varies, train fixed at 5,000
# Each of the 20 conditions is run 3 times with a different seed per repeat:
# tasks 0-19 are repeat 1, 20-39 repeat 2, 40-59 repeat 3.
#
# quasar() is run step by step so its phases can be timed separately:
#   preprocessing  quasar_build_pb() + quasar_normalize_bulks()  -> whole_run only
#   T_train        quasar_train()   (ensemble + retrain members; QUASAR also
#                  uses the test bulks as unlabeled target data here, so
#                  T_train depends on the test size as well)
#   T_inference    quasar_predict() (point estimates, CI and PI draws)
#   T_total        T_train + T_inference
# All settings are quasar() defaults, as in methods_python/quasar_run.R.
#
# Units: time in milliseconds, memory in MiB.
#
#   Rscript methods/quasar_time_ram.R <task_id>
#   Rscript methods/quasar_time_ram.R list
# =============================================================================

rm(list = ls())

suppressPackageStartupMessages({
  library(Matrix)
  library(torch)
})

source("time_ram_config.R")

QUASAR_CODE_DIR <- Sys.getenv("QUASAR_CODE_DIR",
  file.path(TR_PROJ, "code/quasar_method/quasar_workflow/R"))
OUT_DIR <- method_out_dir("quasar")

# ---- source QUASAR ----------------------------------------------------------
quasar_files <- sort(list.files(QUASAR_CODE_DIR, pattern = "\\.[Rr]$", full.names = TRUE))
if (!length(quasar_files)) stop("No QUASAR R files in ", QUASAR_CODE_DIR)
invisible(lapply(quasar_files, function(f) suppressPackageStartupMessages(source(f))))
for (fn in c("quasar", "quasar_build_pb", "quasar_normalize_bulks", "quasar_train", "quasar_predict"))
  if (!exists(fn, mode = "function")) stop("QUASAR code does not define ", fn, "()")
# one checksum over all sourced files, to tell code versions apart
source_md5 <- local({
  tmp <- tempfile(); on.exit(unlink(tmp))
  writeLines(paste(basename(quasar_files), tools::md5sum(quasar_files)), tmp)
  unname(tools::md5sum(tmp))
})

# ---- settings: quasar() defaults, overridable from the environment ------------
qd <- formals(quasar)
env_num <- function(name, default) {
  v <- Sys.getenv(name, unset = ""); if (nzchar(v)) as.numeric(v) else default
}
N_STEPS          <- as.integer(env_num("QUASAR_N_STEPS", eval(qd$n_steps)))
N_ENSEMBLE       <- as.integer(env_num("QUASAR_N_ENSEMBLE", eval(qd$n_ensemble)))
N_SIM            <- as.integer(env_num("QUASAR_N_SIM", eval(qd$n_sim)))
CI_LEVEL         <- env_num("QUASAR_CI", eval(qd$ci))
RETRAIN_FRACTION <- env_num("QUASAR_RETRAIN_FRACTION", eval(qd$retrain_fraction))
VAR_CUTOFF       <- env_num("QUASAR_VAR_CUTOFF", eval(qd$var_cutoff))
NORMALIZATION    <- eval(qd$normalization)
ARCHITECTURES    <- eval(qd$architectures)
N_EPOCHS         <- eval(qd$n_epochs)

# ---- memory helpers (MiB) ---------------------------------------------------
read_status_mb <- function(field) {
  status <- tryCatch(readLines("/proc/self/status", warn = FALSE), error = function(e) character())
  line <- grep(paste0("^", field, ":"), status, value = TRUE)
  if (!length(line)) return(NA_real_)
  as.numeric(sub("[^0-9]*([0-9]+).*", "\\1", line[1])) / 1024   # kB -> MiB
}
peak_rss_mb    <- function() read_status_mb("VmHWM")
current_rss_mb <- function() read_status_mb("VmRSS")
reset_peak_rss <- function() {
  tryCatch({
    con <- file("/proc/self/clear_refs", "w"); writeLines("5", con); close(con); TRUE
  }, error = function(e) FALSE)
}
gc_peak_mb <- function() sum(gc(full = TRUE)[, 6])

# torch for R has no cuda_max_memory_allocated() / reset_peak_memory_stats();
# the allocator's cumulative peak comes from cuda_memory_stats().
gpu_peak_mb <- function() {
  if (!cuda_is_available()) return(NA_real_)
  tryCatch({
    s <- unlist(cuda_memory_stats())
    key <- grep("allocated_bytes.*all.*peak", names(s), value = TRUE)[1]
    if (is.na(key)) NA_real_ else as.numeric(s[[key]]) / 1024^2
  }, error = function(e) NA_real_)
}
gpu_sync  <- function() if (cuda_is_available()) tryCatch(cuda_synchronize(), error = function(e) NULL)
gpu_clear <- function() if (cuda_is_available()) tryCatch(cuda_empty_cache(), error = function(e) NULL)

# ---- task table -------------------------------------------------------------
jobs <- expand_repeats(dl_conditions())
job  <- select_task(jobs)

series  <- job$series
train_n <- job$train_n
test_n  <- job$test_n
rep_id  <- job$rep
SEED    <- job$seed
train_file <- train_file_for(series, train_n)
test_file  <- test_file_for(series, test_n)

out_file <- file.path(OUT_DIR, sprintf("quasar_%s.txt", condition_tag(series, train_n, test_n, rep_id)))
if (result_done(out_file)) quit(save = "no", status = 0)

# Whole-run measurement includes loading and preprocessing.
mon <- mem_monitor_start(out_file)

cat(sprintf("series: %s\nrepeat: %d | seed: %d\ntrain:  %s (n=%d)\ntest:   %s (n=%d)\nout:    %s\ncuda:   %s\n",
            series, rep_id, SEED, basename(train_file), train_n,
            basename(test_file), test_n, out_file, cuda_is_available()))
for (p in c(train_file, test_file)) if (!file.exists(p)) stop(p, " not found - run create_bulks.R first")

set.seed(SEED)
torch_manual_seed(SEED)

# ---- load + preprocess (included in whole_run) ----------------------------------
prep_start <- Sys.time()

ref <- readRDS(train_file)
if (!is.list(ref) || is.null(ref$bulk_expression_profiles) || is.null(ref$ground_truth_proportions))
  stop(train_file, " holds no ground-truth proportions; QUASAR trains supervised")
bulk_e <- as.matrix(bulk_expression(readRDS(test_file)))

prep <- quasar_build_pb(bulk_e, ref, NULL, verbose = 0)
if (prep$mode != "pseudobulk") stop("expected a pseudobulk reference")
pb <- prep$pb
norm_out <- quasar_normalize_bulks(
  ref_matrix    = as.matrix(ref$bulk_expression_profiles),
  target_matrix = bulk_e,
  var_cutoff    = VAR_CUTOFF,
  normalization = NORMALIZATION,
  microarray_reverse_log2p1 = FALSE,
  remove_gene_groups = NULL)

n_train_samples <- ncol(norm_out$pseudobulk_norm)
n_test_samples  <- ncol(norm_out$target_norm)
n_genes         <- nrow(norm_out$pseudobulk_norm)
n_celltypes     <- ncol(as.matrix(pb$ground_truth_proportions))
rm(ref, prep, bulk_e); invisible(gc())

prep_seconds <- as.numeric(difftime(Sys.time(), prep_start, units = "secs"))
cat(sprintf("train: %d pseudobulks | test: %d bulks | %d genes after filtering | %d cell types\n",
            n_train_samples, n_test_samples, n_genes, n_celltypes))

rss_after_prep  <- current_rss_mb()
peak_after_prep <- peak_rss_mb()
reset_ok <- reset_peak_rss()
gpu_clear()
invisible(gc(reset = TRUE, full = TRUE))

# ---- T_train ----------------------------------------------------------------
cat("\n=== training ===\n"); flush(stdout())
status <- "ok"
train_started <- Sys.time()
cpu_before <- proc.time()

model <- tryCatch({
  m <- quasar_train(
    pseudobulk       = norm_out$pseudobulk_norm,
    ground_truth     = pb$ground_truth_proportions,
    n_steps          = N_STEPS,
    n_epochs         = N_EPOCHS,
    n_ensemble       = N_ENSEMBLE,
    architectures    = ARCHITECTURES,
    retrain_fraction = RETRAIN_FRACTION,
    ci               = CI_LEVEL,
    n_sim            = N_SIM,
    log_every        = 25L,
    device           = NULL,
    seed             = SEED,
    verbose          = 1,
    target_unlabeled = norm_out$target_norm)
  gpu_sync()
  m
}, error = function(e) { status <<- paste0("train error: ", conditionMessage(e)); NULL })

t_train    <- as.numeric(difftime(Sys.time(), train_started, units = "secs"))
peak_train <- peak_rss_mb()
gpu_train  <- gpu_peak_mb()

# ---- T_inference ------------------------------------------------------------
t_inference <- NA_real_; infer_from <- NA_real_; peak_infer <- NA_real_; reset_inf <- FALSE
gpu_total <- gpu_train
if (!is.null(model)) {
  cat("\n=== inference ===\n"); flush(stdout())
  reset_inf <- reset_peak_rss()
  infer_started <- Sys.time()
  pred <- tryCatch({
    p <- quasar_predict(model, norm_out$target_norm, ci = CI_LEVEL, n_sim = N_SIM, verbose = 0)
    gpu_sync()
    p
  }, error = function(e) { status <<- paste0("predict error: ", conditionMessage(e)); NULL })
  t_inference <- as.numeric(difftime(Sys.time(), infer_started, units = "secs"))
  infer_from  <- as.numeric(infer_started)
  peak_infer  <- peak_rss_mb()
  gpu_total   <- gpu_peak_mb()
  if (!is.null(pred)) status <- sprintf("ok (%d samples predicted)", nrow(as.matrix(pred$cell_proportions)))
  rm(pred)                                     # predictions are not exported
}

cpu_after <- proc.time()
t_total <- if (is.na(t_inference)) t_train else t_train + t_inference
peak_total_rss <- suppressWarnings(max(c(peak_after_prep, peak_rss_mb()), na.rm = TRUE))

ram_samples <- mem_monitor_stop(mon)
phases <- list(
  train     = phase_metrics(ram_samples, as.numeric(train_started), t_train,
                            if (reset_ok) peak_train else NA_real_, gpu_train),
  # GPU peak cannot be reset in torch for R, so the inference phase reports
  # none of its own; the total carries the run's peak.
  inference = phase_metrics(ram_samples, infer_from, t_inference,
                            if (reset_inf) peak_infer else NA_real_)
)
phases$total <- total_metrics(ram_samples, phases, gpu_total)
gc_peak <- gc_peak_mb()

rm(model, norm_out, pb); invisible(gc()); gpu_clear()
cat("\nstatus:", status, "\n")

# ---- write measurements -----------------------------------------------------
lines <- c(
  "method: QUASAR (R, torch)",
  paste0("status: ", status),
  "units: time in milliseconds, memory in MiB (1 MiB = 1024 KiB, as sacct reports)",
  "note: preprocessing (quasar_build_pb, quasar_normalize_bulks) is included in whole_run, excluded from model-phase times",
  "note: quasar_train() uses the test bulks as unlabeled target data, so t_train also depends on the test size",
  "note: GPU peak is cumulative (torch for R cannot reset it); inference has no separate GPU peak",
  paste0("series: ", series),
  sprintf("repeat: %d", rep_id),
  sprintf("seed: %d", SEED),
  paste0("train_file: ", basename(train_file)),
  paste0("test_file: ", basename(test_file)),
  sprintf("n_train_samples: %d", n_train_samples),
  sprintf("n_test_samples: %d", n_test_samples),
  sprintf("n_genes: %d", n_genes),
  sprintf("n_celltypes: %d", n_celltypes),
  sprintf("n_ensemble: %d", N_ENSEMBLE),
  sprintf("n_steps: %d", N_STEPS),
  sprintf("retrain_fraction: %g", RETRAIN_FRACTION),
  sprintf("ci: %g", CI_LEVEL),
  sprintf("n_sim: %d", N_SIM),
  sprintf("var_cutoff: %g", VAR_CUTOFF),
  paste0("normalization: ", NORMALIZATION),
  paste0("architectures: ", paste(names(ARCHITECTURES), collapse = ",")),
  paste0("cuda_available: ", cuda_is_available()),
  "",
  sprintf("t_train_ms: %.3f", t_train * 1000),
  sprintf("t_inference_ms: %.3f", t_inference * 1000),
  sprintf("t_total_ms: %.3f", t_total * 1000),
  sprintf("t_train_seconds: %.3f", t_train),
  sprintf("t_inference_seconds: %.3f", t_inference),
  sprintf("t_total_seconds: %.3f", t_total),
  sprintf("user_cpu_ms: %.3f", unname((cpu_after - cpu_before)[["user.self"]]) * 1000),
  sprintf("system_cpu_ms: %.3f", unname((cpu_after - cpu_before)[["sys.self"]]) * 1000),
  sprintf("preprocessing_seconds_not_counted: %.3f", prep_seconds),
  "",
  sprintf("rss_after_preprocessing_mb: %.1f", rss_after_prep),
  sprintf("peak_rss_after_preprocessing_mb: %.1f", peak_after_prep),
  sprintf("peak_rss_train_mb: %.1f", peak_train),
  sprintf("peak_rss_total_mb: %.1f", peak_total_rss),
  sprintf("gc_peak_mb: %.1f", gc_peak),
  sprintf("gpu_peak_train_mb: %.1f", gpu_train),
  sprintf("gpu_peak_total_mb: %.1f", gpu_total),
  paste0("peak_reset_supported: ", reset_ok),
  "",
  paste0("host: ", Sys.info()[["nodename"]]),
  paste0("slurm_job: ", Sys.getenv("SLURM_ARRAY_JOB_ID", "local")),
  paste0("slurm_task: ", Sys.getenv("SLURM_ARRAY_TASK_ID", "NA")),
  paste0("cpus: ", Sys.getenv("SLURM_CPUS_PER_TASK", "NA")),
  paste0("r_version: ", R.version.string),
  paste0("torch_version: ", as.character(packageVersion("torch"))),
  paste0("quasar_source_md5: ", source_md5),
  paste0("finished_at: ", format(Sys.time(), "%Y-%m-%d %H:%M:%S"))
)
lines <- c(lines, metric_lines("quasar", series, train_n, test_n, phases))

write_measurements(out_file, lines, phases, ram_samples)
cat("\n"); cat(lines, sep = "\n"); cat("\n")
cat("wrote ", out_file, "\n", sep = "")
