#!/usr/bin/env Rscript
# =============================================================================
# scaden_time_ram.R
#
# Runtime / memory benchmark for the Scaden R implementation that lives in
# quasar. Predictions are discarded; only timings and memory are written.
#
# Two scaling experiments (task -> condition):
#
#   tasks  0-9   TRAINING-SIZE : train size varies, test fixed at 1,000
#   tasks 10-19  TEST-SIZE     : test size varies, train fixed at 10,000
#   task  20     REFERENCE     : 10,000 train / 1,000 test
#
# Three times are recorded per run:
#   T_train      scaden()           training the m256/m512/m1024 ensemble
#   T_inference  scaden_predict()   predicting the test samples
#   T_total      T_train + T_inference
#
# scaden_process() is run but NEVER counted: preprocessing time is excluded
# from all three figures by design.
#
# Units: time in milliseconds, memory in MiB.
#
#   Rscript scaden_time_ram.R <task_id>
#   Rscript scaden_time_ram.R list
# =============================================================================

rm(list = ls())
options(stringsAsFactors = FALSE)

suppressPackageStartupMessages({
  library(torch)
  library(coro)
  library(Matrix)
})

# ---- source quasar (scaden, scaden_process, scaden_predict live here) -------
QUASAR_R_DIR <- paste0(
  "/mnt/ceph-hdd/cold/nhr_ni_starter_26854/",
  "bulk_deconvolution/code/quasar_method/quasar_workflow/R"
)
quasar_files <- list.files(QUASAR_R_DIR, pattern = "\\.[Rr]$", full.names = TRUE)
if (!length(quasar_files)) stop("No R files found in: ", QUASAR_R_DIR)
invisible(lapply(quasar_files, source))

required <- c("scaden", "scaden_process", "scaden_predict")
missing <- required[!vapply(required, exists, logical(1), mode = "function")]
if (length(missing))
  stop("The sourced QUASAR files do not define: ", paste(missing, collapse = ", "))

# ---- paths ------------------------------------------------------------------
BASE <- paste0("/mnt/ceph-hdd/cold/nhr_ni_starter_26854/",
               "bulk_deconvolution/data/data_derived/dengue/time_ram")
TRAIN_DIR <- file.path(BASE, "train_time_ram")
TEST_DIR  <- file.path(BASE, "test_time_ram")
STD_TRAIN <- file.path(BASE, "train_bulk_n10000_trainstandard.rds")
STD_TEST  <- file.path(BASE, "test_bulk_n1000_teststandard.rds")

OUT_DIR <- paste0("/mnt/ceph-hdd/cold/nhr_ni_starter_26854/",
                  "bulk_deconvolution/proportion_decon_benchmark/",
                  "run_time_ram_usage/output/scaden")
dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)

TRAIN_SIZES <- c(1000, 1668, 2783, 4642, 7743, 12915, 21544, 35938, 59948, 100000)
TEST_SIZES  <- c(100, 278, 774, 2154, 5995, 16681, 46416, 129155, 359381, 1000000)

STD_TRAIN_N <- 10000L
STD_TEST_N  <- 1000L

# ---- settings (from the reference Scaden run) -------------------------------
env_num <- function(name, default) {
  v <- Sys.getenv(name, unset = ""); if (nzchar(v)) as.numeric(v) else default
}
VAR_CUTOFF     <- env_num("SCADEN_VAR_CUTOFF", 0.1)
BATCH_SIZE     <- as.integer(env_num("SCADEN_BATCH_SIZE", 128))
LEARNING_RATE  <- env_num("SCADEN_LEARNING_RATE", 1e-4)
EPOCHS         <- as.integer(env_num("SCADEN_EPOCHS", 20))
SEED           <- as.integer(env_num("SCADEN_SEED", 0))

DEVICE <- if (torch::cuda_is_available()) torch::torch_device("cuda") else
                                          torch::torch_device("cpu")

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
# gc() column 6 is already MiB
gc_peak_mb <- function() sum(gc(full = TRUE)[, 6])

gpu_peak_mb <- function() {
  if (!torch::cuda_is_available()) return(NA_real_)
  tryCatch(as.numeric(torch::cuda_max_memory_allocated()) / 1024^2,
           error = function(e) NA_real_)
}
gpu_reset <- function() {
  if (!torch::cuda_is_available()) return(invisible(NULL))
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

#' Training pseudobulk: expression AND ground-truth proportions are required,
#' because Scaden is supervised. A bare expression matrix cannot be used.
load_train <- function(path) {
  if (!file.exists(path)) stop("Training file not found: ", path)
  obj <- readRDS(path)

  if (!is.list(obj) || is.null(obj$bulk_expression_profiles) ||
      is.null(obj$ground_truth_proportions)) {
    stop("\n", path, "\nholds no ground-truth proportions, but Scaden is a ",
         "supervised method and cannot be trained without them.\n",
         "Regenerate the training pseudobulks saving the whole simulation ",
         "result (bulk_expression_profiles AND ground_truth_proportions), ",
         "not just the expression matrix.")
  }

  expr <- as_numeric_matrix(obj$bulk_expression_profiles, "training expression")
  prop <- as_numeric_matrix(obj$ground_truth_proportions, "training proportions")

  # expression is genes x samples, proportions samples x cell types
  if (nrow(prop) != ncol(expr) && ncol(prop) == ncol(expr)) prop <- t(prop)
  if (nrow(prop) != ncol(expr))
    stop("training expression and proportions disagree on sample count")
  if (!is.null(rownames(prop)) && setequal(rownames(prop), colnames(expr)))
    prop <- prop[colnames(expr), , drop = FALSE]
  rownames(prop) <- colnames(expr)

  list(expression = expr, proportions = prop)
}

load_test <- function(path) {
  if (!file.exists(path)) stop("Test file not found: ", path)
  obj <- readRDS(path)
  if (is.list(obj) && !is.null(obj$bulk_expression_profiles))
    obj <- obj$bulk_expression_profiles
  as_numeric_matrix(obj, "test expression")            # genes x samples
}

# ---- task table -------------------------------------------------------------
jobs <- rbind(
  data.frame(series = "training_size", train_n = TRAIN_SIZES, test_n = STD_TEST_N,
             stringsAsFactors = FALSE),
  data.frame(series = "test_size", train_n = STD_TRAIN_N, test_n = TEST_SIZES,
             stringsAsFactors = FALSE),
  data.frame(series = "reference", train_n = STD_TRAIN_N, test_n = STD_TEST_N,
             stringsAsFactors = FALSE)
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
  jobs$train_file <- mapply(train_file_for, jobs$series, jobs$train_n)
  jobs$test_file  <- mapply(test_file_for,  jobs$series, jobs$test_n)
  print(jobs[, c("task_id", "series", "train_n", "test_n")], row.names = FALSE)
  quit(save = "no", status = 0)
}
if (!length(args)) stop("usage: Rscript scaden_time_ram.R <task_id|list>")

task <- as.integer(args[[1]])
i <- which(jobs$task_id == task)
if (!length(i)) stop("task id ", task, " out of range (0-", max(jobs$task_id), ")")

series  <- jobs$series[i]
train_n <- jobs$train_n[i]
test_n  <- jobs$test_n[i]
train_file <- train_file_for(series, train_n)
test_file  <- test_file_for(series, test_n)

out_file <- file.path(OUT_DIR,
  sprintf("scaden_%s_train%09d_test%09d.txt", series, train_n, test_n))

cat(sprintf("series:  %s\ntrain:   %s (n=%d)\ntest:    %s (n=%d)\nout:     %s\ndevice:  %s\n",
            series, basename(train_file), train_n,
            basename(test_file), test_n, out_file, as.character(DEVICE)))

# ---- load + preprocess (NOT timed) ------------------------------------------
training <- load_train(train_file)
test_expr <- load_test(test_file)

cat(sprintf("train: %d genes x %d samples | test: %d genes x %d samples\n",
            nrow(training$expression), ncol(training$expression),
            nrow(test_expr), ncol(test_expr)))

processed <- scaden_process(
  sim_data  = list(train_x = t(training$expression), train_y = training$proportions),
  bulk_data = test_expr,
  mode      = "scaden",
  var_cutoff = VAR_CUTOFF,
  top_var_genes = NULL,
  verbose   = TRUE
)

n_train_samples <- nrow(processed$train_x)
n_test_samples  <- nrow(processed$test_x)
n_genes         <- ncol(processed$train_x)
n_celltypes     <- ncol(processed$train_y)

rm(training, test_expr); invisible(gc())

rss_after_prep  <- current_rss_mb()
peak_after_prep <- peak_rss_mb()
reset_ok <- reset_peak_rss()
gpu_reset()
invisible(gc(reset = TRUE, full = TRUE))

# ---- T_train ----------------------------------------------------------------
cat("\n=== training ===\n"); flush(stdout())
train_started <- Sys.time()
cpu_before <- proc.time()

status <- "ok"
fit <- tryCatch(
  scaden(train_x = processed$train_x, train_y = processed$train_y,
         lr = LEARNING_RATE, batch_size = BATCH_SIZE, epochs = EPOCHS,
         seed = SEED, device = DEVICE),
  error = function(e) { status <<- paste0("train error: ", conditionMessage(e)); NULL })

t_train <- as.numeric(difftime(Sys.time(), train_started, units = "secs"))
peak_train <- peak_rss_mb(); gpu_train <- gpu_peak_mb()

# ---- T_inference ------------------------------------------------------------
t_inference <- NA_real_
if (!is.null(fit)) {
  cat("\n=== inference ===\n"); flush(stdout())
  infer_started <- Sys.time()
  pred <- tryCatch(
    scaden_predict(fit = fit, test_x = processed$test_x, device = DEVICE),
    error = function(e) { status <<- paste0("predict error: ", conditionMessage(e)); NULL })
  t_inference <- as.numeric(difftime(Sys.time(), infer_started, units = "secs"))
  if (!is.null(pred)) status <- sprintf("ok (%d samples predicted)",
                                        nrow(pred$average_output))
  rm(pred)                                    # predictions are not exported
}

cpu_after <- proc.time()
t_total <- if (is.na(t_inference)) t_train else t_train + t_inference

peak_total_rss <- suppressWarnings(max(c(peak_after_prep, peak_rss_mb()), na.rm = TRUE))
gpu_total <- gpu_peak_mb()
gc_peak <- gc_peak_mb()

rm(fit); invisible(gc()); gpu_reset()

cat("\nstatus:", status, "\n")

# ---- write measurements -----------------------------------------------------
lines <- c(
  "method: Scaden (R, quasar)",
  paste0("status: ", status),
  "units: time in milliseconds, memory in MiB (1 MiB = 1024 KiB, as sacct reports)",
  "note: preprocessing (scaden_process) is excluded from all reported times",
  paste0("series: ", series),
  paste0("train_file: ", basename(train_file)),
  paste0("test_file: ", basename(test_file)),
  sprintf("n_train_samples: %d", n_train_samples),
  sprintf("n_test_samples: %d", n_test_samples),
  sprintf("n_genes: %d", n_genes),
  sprintf("n_celltypes: %d", n_celltypes),
  sprintf("epochs: %d", EPOCHS),
  sprintf("batch_size: %d", BATCH_SIZE),
  sprintf("learning_rate: %g", LEARNING_RATE),
  sprintf("var_cutoff: %g", VAR_CUTOFF),
  sprintf("seed: %d", SEED),
  paste0("device: ", as.character(DEVICE)),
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