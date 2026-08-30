#!/usr/bin/env Rscript
# =============================================================================
# tape_highres_time_ram.R
#
# Runtime / memory benchmark for the TAPE R implementation in quasar,
# adaptive mode = "high-resolution". Predictions are discarded; only timings and
# memory are written.
#
# Two scaling experiments (task -> condition):
#
#   tasks  0-9   TRAINING-SIZE : train size varies, test fixed at 1,000
#   tasks 10-19  TEST-SIZE     : test size varies, train fixed at 10,000
#   task  20     REFERENCE     : 10,000 train / 1,000 test
#
# Three times are recorded per run:
#   T_train      tape_train()    autoencoder training on the pseudobulks
#   T_inference  tape_predict()  adaptive refinement + prediction
#   T_total      T_train + T_inference
#
# No change to the TAPE code was required: tape_train() and tape_predict() are
# already separate exported functions, so the split is a matter of where the
# timers sit.
#
# tape_process() is run but NEVER counted: preprocessing is excluded from all
# three figures.
#
# NOTE ON THE TEST-SIZE SERIES
# TAPE's adaptive stage refines the model against the target matrix, and it
# lives inside tape_predict(). The target-dependent adaptation is therefore
# re-run for every test size, and it is counted as inference, not training.
#
# Units: time in milliseconds, memory in MiB.
#
#   Rscript tape_highres_time_ram.R <task_id>
#   Rscript tape_highres_time_ram.R list
# =============================================================================

rm(list = ls())
options(stringsAsFactors = FALSE)

suppressPackageStartupMessages({
  library(torch)
  library(Matrix)
})

# ---- source quasar (tape_* lives here) --------------------------------------
QUASAR_R_DIR <- paste0(
  "/mnt/ceph-hdd/cold/nhr_ni_starter_26854/",
  "bulk_deconvolution/code/quasar_method/quasar_workflow/R"
)
quasar_files <- list.files(QUASAR_R_DIR, pattern = "\\.[Rr]$", full.names = TRUE)
if (!length(quasar_files)) stop("No R files found in: ", QUASAR_R_DIR)
invisible(lapply(quasar_files, source))

required <- c("tape_process", "tape_train", "tape_predict")
missing <- required[!vapply(required, exists, logical(1), mode = "function")]
if (length(missing))
  stop("The sourced QUASAR files do not define: ", paste(missing, collapse = ", "))

# ---- mode -------------------------------------------------------------------
ADAPTIVE_MODE <- "high-resolution"

# ---- paths ------------------------------------------------------------------
BASE <- paste0("/mnt/ceph-hdd/cold/nhr_ni_starter_26854/",
               "bulk_deconvolution/data/data_derived/dengue/time_ram")
TRAIN_DIR <- file.path(BASE, "train_time_ram")
TEST_DIR  <- file.path(BASE, "test_time_ram")
STD_TRAIN <- file.path(BASE, "train_bulk_n10000_trainstandard.rds")
STD_TEST  <- file.path(BASE, "test_bulk_n1000_teststandard.rds")

OUT_DIR <- paste0("/mnt/ceph-hdd/cold/nhr_ni_starter_26854/",
                  "bulk_deconvolution/proportion_decon_benchmark/",
                  "run_time_ram_usage/output/tape_highres")
dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)

TRAIN_SIZES <- c(1000, 1668, 2783, 4642, 7743, 12915, 21544, 35938, 59948, 100000)
TEST_SIZES  <- c(100, 278, 774, 2154, 5995, 16681, 46416, 129155, 359381, 1000000)
STD_TRAIN_N <- 10000L
STD_TEST_N  <- 1000L

# ---- settings (tape() defaults) ---------------------------------------------
env_num <- function(name, default) {
  v <- Sys.getenv(name, unset = ""); if (nzchar(v)) as.numeric(v) else default
}
env_chr <- function(name, default) {
  v <- Sys.getenv(name, unset = ""); if (nzchar(v)) v else default
}
VARIANCE_THRESHOLD <- env_num("TAPE_VARIANCE_THRESHOLD", 0.98)
SCALER             <- env_chr("TAPE_SCALER", "mms")
BATCH_SIZE         <- as.integer(env_num("TAPE_BATCH_SIZE", 128))
EPOCHS             <- as.integer(env_num("TAPE_EPOCHS", 128))
SEED               <- as.integer(env_num("TAPE_SEED", 0))
CHUNK_SIZE         <- as.integer(env_num("TAPE_CHUNK_SIZE", 16))

# ---- memory helpers (MiB) ---------------------------------------------------
read_status_mb <- function(field) {
  status <- tryCatch(readLines("/proc/self/status", warn = FALSE),
                     error = function(e) character())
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
gc_peak_mb <- function() sum(gc(full = TRUE)[, 6])   # gc() column 6 is already MiB
gpu_peak_mb <- function() {
  if (!torch::cuda_is_available()) return(NA_real_)
  tryCatch(as.numeric(torch::cuda_max_memory_allocated()) / 1024^2,
           error = function(e) NA_real_)
}
gpu_reset <- function() {
  if (torch::cuda_is_available())
    tryCatch(torch::cuda_empty_cache(), error = function(e) NULL)
  invisible(NULL)
}

# ---- input loading ----------------------------------------------------------
as_numeric_matrix <- function(x, what) {
  if (inherits(x, "Matrix")) x <- as.matrix(x)
  x <- as.matrix(x); storage.mode(x) <- "double"
  if (length(dim(x)) != 2L) stop(what, " must be two-dimensional.")
  if (anyNA(x)) stop(what, " contains missing values.")
  x
}

#' tape_process() expects simudata$X as SAMPLES x GENES and simudata$obs as
#' samples x cell types, while real_bulk is GENES x SAMPLES.
load_train <- function(path) {
  if (!file.exists(path)) stop("Training file not found: ", path)
  obj <- readRDS(path)
  if (!is.list(obj) || is.null(obj$bulk_expression_profiles) ||
      is.null(obj$ground_truth_proportions)) {
    stop("\n", path, "\nholds no ground-truth proportions, but TAPE trains its ",
         "encoder supervised against them and cannot run without them.\n",
         "Regenerate the training pseudobulks saving the whole simulation ",
         "result (bulk_expression_profiles AND ground_truth_proportions), ",
         "not just the expression matrix.")
  }
  expr <- as_numeric_matrix(obj$bulk_expression_profiles, "training expression")
  prop <- as_numeric_matrix(obj$ground_truth_proportions, "training proportions")

  if (nrow(prop) != ncol(expr) && ncol(prop) == ncol(expr)) prop <- t(prop)
  if (nrow(prop) != ncol(expr))
    stop("training expression and proportions disagree on sample count")
  if (!is.null(rownames(prop)) && setequal(rownames(prop), colnames(expr)))
    prop <- prop[colnames(expr), , drop = FALSE]
  rownames(prop) <- colnames(expr)

  list(X   = t(expr),                       # samples x genes
       obs = as.data.frame(prop),           # samples x cell types
       var = data.frame(row.names = rownames(expr)))
}

load_test <- function(path) {
  if (!file.exists(path)) stop("Test file not found: ", path)
  obj <- readRDS(path)
  if (is.list(obj) && !is.null(obj$bulk_expression_profiles))
    obj <- obj$bulk_expression_profiles
  as_numeric_matrix(obj, "test expression")           # genes x samples
}

# ---- task table -------------------------------------------------------------
jobs <- rbind(
  data.frame(series = "training_size", train_n = TRAIN_SIZES, test_n = STD_TEST_N),
  data.frame(series = "test_size",     train_n = STD_TRAIN_N, test_n = TEST_SIZES),
  data.frame(series = "reference",     train_n = STD_TRAIN_N, test_n = STD_TEST_N)
)
jobs$task_id <- seq_len(nrow(jobs)) - 1L

train_file_for <- function(series, n) {
  if (series == "training_size") {
    file.path(TRAIN_DIR, sprintf("train_bulk_n%d.rds", n))
  } else {
    STD_TRAIN
  }
}

test_file_for <- function(series, n) {
  if (series == "test_size") {
    file.path(TEST_DIR, sprintf("test_bulk_n%d.rds", n))
  } else {
    STD_TEST
  }
}

args <- commandArgs(trailingOnly = TRUE)
if (length(args) && identical(tolower(args[[1]]), "list")) {
  print(jobs[, c("task_id", "series", "train_n", "test_n")], row.names = FALSE)
  quit(save = "no", status = 0)
}
if (!length(args)) stop("usage: Rscript tape_highres_time_ram.R <task_id|list>")

task <- as.integer(args[[1]])
i <- which(jobs$task_id == task)
if (!length(i)) stop("task id ", task, " out of range (0-", max(jobs$task_id), ")")

series  <- jobs$series[i]
train_n <- jobs$train_n[i]
test_n  <- jobs$test_n[i]
train_file <- train_file_for(series, train_n)
test_file  <- test_file_for(series, test_n)

out_file <- file.path(OUT_DIR,
  sprintf("tape_highres_%s_train%09d_test%09d.txt", series, train_n, test_n))

cat(sprintf("mode:   %s\nseries: %s\ntrain:  %s (n=%d)\ntest:   %s (n=%d)\nout:    %s\n",
            ADAPTIVE_MODE, series, basename(train_file), train_n,
            basename(test_file), test_n, out_file))

# ---- load + process (NOT timed) ---------------------------------------------
simudata  <- load_train(train_file)
real_bulk <- load_test(test_file)

cat(sprintf("train: %d samples x %d genes | test: %d genes x %d samples\n",
            nrow(simudata$X), ncol(simudata$X),
            nrow(real_bulk), ncol(real_bulk)))

processed <- tape_process(simudata, real_bulk,
                          variance_threshold = VARIANCE_THRESHOLD,
                          scaler = SCALER)

n_train_samples <- nrow(processed$train_x)
n_test_samples  <- nrow(processed$test_x)
n_genes         <- ncol(processed$train_x)
n_celltypes     <- ncol(processed$train_y)

rm(simudata, real_bulk); invisible(gc())

rss_after_prep  <- current_rss_mb()
peak_after_prep <- peak_rss_mb()
reset_ok <- reset_peak_rss()
gpu_reset()
invisible(gc(reset = TRUE, full = TRUE))

# ---- T_train ----------------------------------------------------------------
cat("\n=== training ===\n"); flush(stdout())
status <- "ok"
train_started <- Sys.time()
cpu_before <- proc.time()

model <- tryCatch(
  tape_train(processed$train_x, processed$train_y,
             batch_size = BATCH_SIZE, epochs = EPOCHS, seed = SEED),
  error = function(e) { status <<- paste0("train error: ", conditionMessage(e)); NULL })

t_train <- as.numeric(difftime(Sys.time(), train_started, units = "secs"))
peak_train <- peak_rss_mb(); gpu_train <- gpu_peak_mb()

# ---- T_inference (includes the adaptive stage) ------------------------------
t_inference <- NA_real_
if (!is.null(model)) {
  cat("\n=== inference (adaptive =", ADAPTIVE_MODE, ") ===\n"); flush(stdout())
  infer_started <- Sys.time()
  result <- tryCatch(
    tape_predict(model, processed$test_x,
                 genename   = processed$genename,
                 celltypes  = processed$celltypes,
                 samplename = processed$samplename,
                 adaptive   = TRUE,
                 mode       = ADAPTIVE_MODE,
                 chunk_size = CHUNK_SIZE),
    error = function(e) { status <<- paste0("predict error: ",
                                            conditionMessage(e)); NULL })
  t_inference <- as.numeric(difftime(Sys.time(), infer_started, units = "secs"))
  if (!is.null(result)) status <- sprintf("ok (%d samples predicted)",
                                          nrow(result$pred))
  rm(result)                              # predictions are not exported
}

cpu_after <- proc.time()
t_total <- if (is.na(t_inference)) t_train else t_train + t_inference

peak_total_rss <- suppressWarnings(max(c(peak_after_prep, peak_rss_mb()), na.rm = TRUE))
gpu_total <- gpu_peak_mb()
gc_peak <- gc_peak_mb()

rm(model); invisible(gc()); gpu_reset()

cat("\nstatus:", status, "\n")

# ---- write measurements -----------------------------------------------------
lines <- c(
  paste0("method: TAPE (R, quasar) | adaptive mode = ", ADAPTIVE_MODE),
  paste0("status: ", status),
  "units: time in milliseconds, memory in MiB (1 MiB = 1024 KiB, as sacct reports)",
  "note: preprocessing (tape_process) is excluded from all reported times",
  "note: the adaptive stage runs inside tape_predict(), so target-dependent",
  "      adaptation is re-run per test size and counted as inference",
  paste0("adaptive_mode: ", ADAPTIVE_MODE),
  paste0("series: ", series),
  paste0("train_file: ", basename(train_file)),
  paste0("test_file: ", basename(test_file)),
  sprintf("n_train_samples: %d", n_train_samples),
  sprintf("n_test_samples: %d", n_test_samples),
  sprintf("n_genes: %d", n_genes),
  sprintf("n_celltypes: %d", n_celltypes),
  sprintf("epochs: %d", EPOCHS),
  sprintf("batch_size: %d", BATCH_SIZE),
  sprintf("variance_threshold: %g", VARIANCE_THRESHOLD),
  paste0("scaler: ", SCALER),
  sprintf("chunk_size: %d", CHUNK_SIZE),
  sprintf("seed: %d", SEED),
  paste0("cuda_available: ", torch::cuda_is_available()),
  "",
  sprintf("t_train_ms: %.3f", t_train * 1000),
  sprintf("t_inference_ms: %.3f", t_inference * 1000),
  sprintf("t_total_ms: %.3f", t_total * 1000),
  sprintf("t_train_seconds: %.3f", t_train),
  sprintf("t_inference_seconds: %.3f", t_inference),
  sprintf("t_total_seconds: %.3f", t_total),
  sprintf("user_cpu_ms: %.3f", unname((cpu_after - cpu_before)[["user.self"]]) * 1000),
  sprintf("system_cpu_ms: %.3f", unname((cpu_after - cpu_before)[["sys.self"]]) * 1000),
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
  paste0("finished_at: ", format(Sys.time(), "%Y-%m-%d %H:%M:%S"))
)

writeLines(lines, out_file)
cat("\n"); cat(lines, sep = "\n"); cat("\n")
cat("wrote ", out_file, "\n", sep = "")