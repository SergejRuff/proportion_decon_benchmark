#!/usr/bin/env Rscript
# =============================================================================
# dissect_r_time_ram.R
#
# Runtime / memory benchmark for the DISSECT R implementation in quasar.
# Predictions are discarded; only timings and memory are written.
#
# Two scaling experiments (task -> condition):
#   tasks  0-9   TRAINING-SIZE : train size varies, test fixed at 1,000
#   tasks 10-19  TEST-SIZE     : test size varies, train fixed at 10,000
#   task  20     REFERENCE     : 10,000 train / 1,000 test
#
# Three times are recorded per run:
#   T_train      dissect_prop_train()    ensemble training
#   T_inference  dissect_prop_predict()  scoring + ensembling
#   T_total      T_train + T_inference
#
# dissect_process() is run but NEVER counted: preprocessing is excluded from
# all three figures.
#
# dissect_prop() trains and predicts inside one loop and returns only the
# averaged tables, so the two halves are defined separately in this file.
#
# Units: time in milliseconds, memory in MiB.
#
#   Rscript dissect_r_time_ram.R <task_id>
#   Rscript dissect_r_time_ram.R list
# =============================================================================

rm(list = ls())
options(stringsAsFactors = FALSE)

suppressPackageStartupMessages({
  library(torch)
  library(Matrix)
})

QUASAR_R_DIR <- paste0(
  "/mnt/ceph-hdd/cold/nhr_ni_starter_26854/",
  "bulk_deconvolution/code/quasar_method/quasar_workflow/R"
)
quasar_files <- list.files(QUASAR_R_DIR, pattern = "\\.[Rr]$", full.names = TRUE)
if (!length(quasar_files)) stop("No R files found in: ", QUASAR_R_DIR)
invisible(lapply(quasar_files, source))

required <- c("dissect_process", "dissect_resolve_device",
              "dissect_normalize_per_batch_torch")
missing <- required[!vapply(required, exists, logical(1), mode = "function")]
if (length(missing))
  stop("The sourced QUASAR files do not define: ", paste(missing, collapse = ", "))

# ============================================================================ #
#  dissect_prop(), split into a training half and an inference half            #
#                                                                              #
#  dissect_prop() trains and predicts inside one per-model loop and returns    #
#  only the averaged tables, so neither half can be timed from outside and     #
#  inference cannot be repeated. The two halves below are transcribed from it: #
#  same model definition, seeding, shuffle-buffer sampler, mixing, loss        #
#  schedule and prediction block. dissect_prop() itself is left untouched.     #
# ============================================================================ #

#' Train the DISSECT fraction ensemble.
#'
#' Returns the trained models together with everything dissect_prop_predict()
#' needs: the resolved device, the normalisation choice, the activations and
#' the cell type and sample names.
dissect_prop_train <- function(processed,
                               test_dataset_type = "bulk",
                               n_hidden_layers = 4,
                               hidden_units = c(512, 256, 128, 64),
                               hidden_activation = "relu6",
                               output_activation = "softmax",
                               loss = "kldivergence",
                               n_steps = 5000,
                               lr = 1e-5,
                               batch_size = 64,
                               dropout = NULL,
                               alpha_range = c(0.1, 0.9),
                               normalization_per_batch = "log1p-MinMax",
                               models = c(1, 2, 3, 4, 5),
                               mix = "srm",
                               device = c("auto", "cpu", "cuda"),
                               cuda_index = NULL,
                               model_dir = NULL,
                               verbose = TRUE) {

  self <- NULL

  backend <- dissect_resolve_device(
    device = device, cuda_index = cuda_index,
    verbose = verbose, stage = "proportion training"
  )
  device_obj <- backend$device

  X_real_train <- processed$X_real_train
  X_sim <- processed$X_sim
  y_sim <- processed$y_sim

  use_sig_matrix <- !is.null(processed$reference) && is.null(processed$sim_data)

  n_features <- ncol(X_sim)
  n_celltypes <- ncol(y_sim)
  n_rows <- nrow(X_sim)

  if (n_rows < 1L) stop("No rows available for training")
  if (length(hidden_units) != n_hidden_layers)
    stop("hidden_units must have length n_hidden_layers")
  if (!is.null(dropout) && length(dropout) != n_hidden_layers)
    stop("dropout must have length n_hidden_layers when provided")
  if (nrow(X_real_train) != n_rows)
    stop("X_real_train and X_sim must have the same number of rows after processing")
  if (!(mix %in% c("srm", "rrm"))) stop("mix must be one of 'srm' or 'rrm'")
  if (!(loss %in% c("kldivergence", "l2", "l1")))
    stop("loss must be one of 'kldivergence', 'l2', 'l1'")
  if (!is.null(normalization_per_batch) &&
      normalization_per_batch != "log1p-MinMax")
    stop("Only 'log1p-MinMax' or NULL are supported for normalization_per_batch")

  X_real_train_t <- torch_tensor(X_real_train, dtype = torch_float32(), device = device_obj)
  X_sim_t <- torch_tensor(X_sim, dtype = torch_float32(), device = device_obj)
  y_sim_t <- torch_tensor(y_sim, dtype = torch_float32(), device = device_obj)

  apply_hidden_activation <- function(x) {
    if (identical(hidden_activation, "relu6")) torch_clamp(nnf_relu(x), max = 6)
    else nnf_relu(x)
  }

  apply_output_activation <- function(x) {
    if (identical(output_activation, "softmax")) nnf_softmax(x, dim = 2)
    else if (identical(output_activation, "sigmoid")) torch_sigmoid(x)
    else if (identical(output_activation, "tanh")) torch_tanh(x)
    else if (identical(output_activation, "relu")) nnf_relu(x)
    else if (identical(output_activation, "linear") || is.null(output_activation)) x
    else stop("Unsupported output_activation: ", output_activation)
  }

  do_norm <- function(x) {
    if (is.null(normalization_per_batch)) x else dissect_normalize_per_batch_torch(x)
  }

  DissectNet <- nn_module(
    initialize = function() {
      self$hidden <- nn_module_list()
      self$drop <- nn_module_list()

      in_features <- n_features
      for (i in seq_len(n_hidden_layers)) {
        lin <- nn_linear(in_features, hidden_units[i])
        nn_init_xavier_uniform_(lin$weight)
        nn_init_zeros_(lin$bias)
        self$hidden$append(lin)
        if (is.null(dropout)) self$drop$append(nn_dropout(p = 0))
        else self$drop$append(nn_dropout(p = dropout[i]))
        in_features <- hidden_units[i]
      }

      self$out <- nn_linear(in_features, n_celltypes)
      nn_init_xavier_uniform_(self$out$weight)
      nn_init_zeros_(self$out$bias)
    },
    forward_hidden = function(x) {
      for (i in seq_len(n_hidden_layers)) {
        x <- self$hidden[[i]](x)
        x <- apply_hidden_activation(x)
        if (!is.null(dropout)) x <- self$drop[[i]](x)
      }
      x
    },
    forward_scores = function(x) {
      x <- self$forward_hidden(x)
      self$out(x)
    },
    forward = function(x) {
      scores <- self$forward_scores(x)
      apply_output_activation(scores)
    }
  )

  trained <- vector("list", length(models))

  for (m in seq_along(models)) {
    model_seed <- m - 1L
    set.seed(model_seed)
    torch_manual_seed(model_seed)

    model <- DissectNet()
    model <- model$to(device = device_obj)

    optimizer <- optim_adam(model$parameters, lr = lr, eps = 1e-7)
    model$train()

    shuffle_buffer <- min(1000L, n_rows)
    buffer <- seq_len(shuffle_buffer)
    next_source <- if (shuffle_buffer < n_rows) shuffle_buffer + 1L else 1L

    next_stream_index <- function() {
      out <- next_source
      next_source <<- next_source + 1L
      if (next_source > n_rows) next_source <<- 1L
      out
    }

    next_batch_idx <- function(bs) {
      out <- integer(bs)
      for (k in seq_len(bs)) {
        pick <- sample.int(length(buffer), 1L)
        out[k] <- buffer[pick]
        buffer[pick] <<- next_stream_index()
      }
      out
    }

    if (verbose) cat(sprintf("Model %d/%d training\n", m, length(models)))

    for (step in seq_len(n_steps)) {
      step_idx <- step - 1L

      batch_idx <- next_batch_idx(batch_size)

      x_sim <- X_sim_t[batch_idx, ]
      y_sim_batch <- y_sim_t[batch_idx, ]
      x_real <- X_real_train_t[batch_idx, ]

      alpha_val <- runif(1, alpha_range[1], alpha_range[2])
      alpha <- torch_tensor(alpha_val, dtype = torch_float32(), device = device_obj)

      if (mix == "rrm") {
        shuf_idx <- sample.int(x_real$size(1), x_real$size(1), replace = FALSE)
        x_real_s <- x_real[shuf_idx, ]
        x_mix <- alpha * x_real + (1 - alpha) * x_real_s
      } else {
        x_mix <- alpha * x_real + (1 - alpha) * x_sim
      }

      x_real_n <- do_norm(x_real)
      x_sim_n <- do_norm(x_sim)
      x_mix_n <- do_norm(x_mix)
      if (mix == "rrm") x_real_s_n <- do_norm(x_real_s)

      if (step_idx == 0L) {
        invisible(model(x_sim_n))
        invisible(model(x_real_n))
        invisible(model(x_mix_n))
      }

      optimizer$zero_grad()

      y_hat_sim <- model(x_sim_n)
      y_hat_real <- model(x_real_n)
      y_hat_mix <- model(x_mix_n)

      if (loss == "kldivergence") {
        y_true_c <- torch_clamp(y_sim_batch, min = 1e-7, max = 1)
        y_pred_c <- torch_clamp(y_hat_sim, min = 1e-7, max = 1)
        reg_loss <- torch_mean(torch_sum(
          y_true_c * (torch_log(y_true_c) - torch_log(y_pred_c)), dim = 2))
      } else if (loss == "l2") {
        reg_loss <- torch_mean((y_sim_batch - y_hat_sim)^2)
      } else {
        reg_loss <- torch_mean(torch_abs(y_sim_batch - y_hat_sim))
      }

      if (mix == "rrm") {
        y_hat_real_s <- model(x_real_s_n)
        y_mix_target <- alpha * y_hat_real + (1 - alpha) * y_hat_real_s
      } else {
        y_mix_target <- alpha * y_hat_real + (1 - alpha) * y_hat_sim
      }

      if (loss == "l1") {
        cons_loss <- torch_mean(torch_abs(y_mix_target - y_hat_mix))
      } else {
        cons_loss <- torch_mean((y_mix_target - y_hat_mix)^2)
      }

      if (step_idx < 2000L) {
        total_loss <- reg_loss
      } else if (step_idx < 4000L) {
        lambda <- 15
        if (use_sig_matrix || identical(test_dataset_type, "spatial_sparse")) lambda <- 0.15
        total_loss <- reg_loss + lambda * cons_loss
      } else {
        lambda <- 10
        if (use_sig_matrix || identical(test_dataset_type, "spatial_sparse")) lambda <- 0.10
        total_loss <- reg_loss + lambda * cons_loss
      }

      total_loss$backward()
      optimizer$step()

      if (backend$using_cuda) torch::cuda_synchronize()
    }

    if (backend$using_cuda) torch::cuda_synchronize()

    trained[[m]] <- model
  }

  fit <- list(
    models = trained,
    n_models = length(models),
    backend = backend,
    normalization_per_batch = normalization_per_batch,
    celltypes = processed$celltypes,
    sample_names = processed$sample_names,
    n_features = n_features,
    n_celltypes = n_celltypes,
    hidden_units = hidden_units,
    n_hidden_layers = n_hidden_layers,
    hidden_activation = hidden_activation,
    output_activation = output_activation,
    dropout = dropout
  )

  if (!is.null(model_dir)) {
    dir.create(model_dir, recursive = TRUE, showWarnings = FALSE)
    for (m in seq_along(trained)) {
      torch::torch_save(trained[[m]]$state_dict(),
                        file.path(model_dir, sprintf("dissect_model_%d.pt", m)))
    }
    saveRDS(fit[setdiff(names(fit), c("models", "backend"))],
            file.path(model_dir, "dissect_fit_meta.rds"))
    if (verbose) cat("Saved", length(trained), "models to", model_dir, "\n")
  }

  fit
}


#' Predict cell-type proportions with a trained DISSECT ensemble.
#'
#' Returns the averaged fractions and pre-activation scores, plus the
#' per-model tables.
dissect_prop_predict <- function(fit, processed, verbose = TRUE) {

  device_obj <- fit$backend$device

  X_real_test <- processed$X_real_test
  sample_names <- processed$sample_names
  celltypes <- processed$celltypes

  X_real_test_t <- torch_tensor(X_real_test, dtype = torch_float32(), device = device_obj)

  do_norm <- function(x) {
    if (is.null(fit$normalization_per_batch)) x
    else dissect_normalize_per_batch_torch(x)
  }

  ensemble_preds <- vector("list", fit$n_models)
  ensemble_scores <- vector("list", fit$n_models)

  for (m in seq_len(fit$n_models)) {
    model <- fit$models[[m]]
    model$eval()

    with_no_grad({
      x_test <- do_norm(X_real_test_t)
      pred <- model(x_test)
      score <- model$forward_scores(x_test)

      if (fit$backend$using_cuda) torch::cuda_synchronize()

      pred_cpu <- pred$to(device = torch_device("cpu"))
      score_cpu <- score$to(device = torch_device("cpu"))

      ensemble_preds[[m]] <- as.matrix(pred_cpu)
      ensemble_scores[[m]] <- as.matrix(score_cpu)
    })

    if (verbose) cat(sprintf("Model %d/%d predicted\n", m, fit$n_models))
  }

  pred_ens <- Reduce("+", ensemble_preds) / length(ensemble_preds)
  score_ens <- Reduce("+", ensemble_scores) / length(ensemble_scores)

  pred_df <- as.data.frame(pred_ens)
  colnames(pred_df) <- celltypes
  rownames(pred_df) <- sample_names

  score_df <- as.data.frame(score_ens)
  colnames(score_df) <- celltypes
  rownames(score_df) <- sample_names

  list(
    fractions = pred_df,
    scores = score_df,
    per_model_fractions = ensemble_preds,
    per_model_scores = ensemble_scores,
    processed = processed
  )
}


# ---- paths ------------------------------------------------------------------
BASE <- paste0("/mnt/ceph-hdd/cold/nhr_ni_starter_26854/",
               "bulk_deconvolution/data/data_derived/dengue/time_ram")
TRAIN_DIR <- file.path(BASE, "train_time_ram")
TEST_DIR  <- file.path(BASE, "test_time_ram")
STD_TRAIN <- file.path(BASE, "train_bulk_n10000_trainstandard.rds")
STD_TEST  <- file.path(BASE, "test_bulk_n1000_teststandard.rds")

OUT_DIR <- paste0("/mnt/ceph-hdd/cold/nhr_ni_starter_26854/",
                  "bulk_deconvolution/proportion_decon_benchmark/",
                  "run_time_ram_usage/output/dissect_r")
dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)

TRAIN_SIZES <- c(1000, 1668, 2783, 4642, 7743, 12915, 21544, 35938, 59948, 100000)
TEST_SIZES  <- c(100, 278, 774, 2154, 5995, 16681, 46416, 129155, 359381, 1000000)
STD_TRAIN_N <- 10000L
STD_TEST_N  <- 1000L

# ---- settings (dissect_prop defaults) ---------------------------------------
env_num <- function(name, default) {
  v <- Sys.getenv(name, unset = ""); if (nzchar(v)) as.numeric(v) else default
}
env_chr <- function(name, default) {
  v <- Sys.getenv(name, unset = ""); if (nzchar(v)) v else default
}
N_STEPS     <- as.integer(env_num("DISSECT_N_STEPS", 5000))
LR          <- env_num("DISSECT_LR", 1e-5)
BATCH_SIZE  <- as.integer(env_num("DISSECT_BATCH_SIZE", 64))
N_MODELS    <- as.integer(env_num("DISSECT_N_MODELS", 5))
VAR_CUTOFF  <- env_num("DISSECT_VAR_CUTOFF", 0.1)
TEST_IN_MIX <- as.integer(env_num("DISSECT_TEST_IN_MIX", 1))
MIX         <- env_chr("DISSECT_MIX", "srm")
LOSS        <- env_chr("DISSECT_LOSS", "kldivergence")
DEVICE      <- env_chr("DISSECT_DEVICE", "auto")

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
gc_peak_mb <- function() sum(gc(full = TRUE)[, 6])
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

#' dissect_process() expects sim_data$X as SAMPLES x GENES with sim_data$props
#' as samples x cell types, and bulk as GENES x SAMPLES.
load_train <- function(path) {
  if (!file.exists(path)) stop("Training file not found: ", path)
  obj <- readRDS(path)
  if (!is.list(obj) || is.null(obj$bulk_expression_profiles) ||
      is.null(obj$ground_truth_proportions)) {
    stop("\n", path, "\nholds no ground-truth proportions, but DISSECT trains ",
         "its regression head supervised and cannot run without them.\n",
         "Regenerate the training pseudobulks saving the whole simulation ",
         "result, not just the expression matrix.")
  }
  expr <- as_numeric_matrix(obj$bulk_expression_profiles, "training expression")
  prop <- as_numeric_matrix(obj$ground_truth_proportions, "training proportions")

  if (nrow(prop) != ncol(expr) && ncol(prop) == ncol(expr)) prop <- t(prop)
  if (nrow(prop) != ncol(expr))
    stop("training expression and proportions disagree on sample count")
  if (!is.null(rownames(prop)) && setequal(rownames(prop), colnames(expr)))
    prop <- prop[colnames(expr), , drop = FALSE]
  rownames(prop) <- colnames(expr)

  list(X = t(expr), props = prop, celltype_names = colnames(prop))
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
if (!length(args)) stop("usage: Rscript dissect_r_time_ram.R <task_id|list>")

task <- as.integer(args[[1]])
i <- which(jobs$task_id == task)
if (!length(i)) stop("task id ", task, " out of range (0-", max(jobs$task_id), ")")

series  <- jobs$series[i]
train_n <- jobs$train_n[i]
test_n  <- jobs$test_n[i]
train_file <- train_file_for(series, train_n)
test_file  <- test_file_for(series, test_n)

out_file <- file.path(OUT_DIR,
  sprintf("dissect_r_%s_train%09d_test%09d.txt", series, train_n, test_n))

cat(sprintf("series: %s\ntrain:  %s (n=%d)\ntest:   %s (n=%d)\nout:    %s\n",
            series, basename(train_file), train_n,
            basename(test_file), test_n, out_file))

# ---- load + process (NOT timed) ---------------------------------------------
sim_data <- load_train(train_file)
bulk     <- load_test(test_file)

cat(sprintf("train: %d samples x %d genes | test: %d genes x %d samples\n",
            nrow(sim_data$X), ncol(sim_data$X), nrow(bulk), ncol(bulk)))

processed <- dissect_process(
  bulk = bulk,
  sim_data = sim_data,
  test_dataset_type = "bulk",
  duplicated = "first",
  normalize_simulated = "cpm",
  normalize_test = "cpm",
  var_cutoff = VAR_CUTOFF,
  test_in_mix = TEST_IN_MIX
)

n_train_samples <- nrow(processed$X_sim)
n_test_samples  <- nrow(processed$X_real_test)
n_genes         <- ncol(processed$X_sim)
n_celltypes     <- ncol(processed$y_sim)

rm(sim_data, bulk); invisible(gc())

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

fit <- tryCatch(
  dissect_prop_train(
    processed = processed,
    n_steps = N_STEPS,
    lr = LR,
    batch_size = BATCH_SIZE,
    models = seq_len(N_MODELS),
    mix = MIX,
    loss = LOSS,
    device = DEVICE,
    verbose = TRUE),
  error = function(e) { status <<- paste0("train error: ", conditionMessage(e)); NULL })

t_train <- as.numeric(difftime(Sys.time(), train_started, units = "secs"))
peak_train <- peak_rss_mb(); gpu_train <- gpu_peak_mb()

# ---- T_inference ------------------------------------------------------------
t_inference <- NA_real_
if (!is.null(fit)) {
  cat("\n=== inference ===\n"); flush(stdout())
  gpu_reset()
  infer_started <- Sys.time()
  result <- tryCatch(
    dissect_prop_predict(fit, processed, verbose = TRUE),
    error = function(e) { status <<- paste0("predict error: ",
                                            conditionMessage(e)); NULL })
  t_inference <- as.numeric(difftime(Sys.time(), infer_started, units = "secs"))
  if (!is.null(result)) status <- sprintf("ok (%d samples predicted)",
                                          nrow(result$fractions))
  rm(result)                              # predictions are not exported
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
  "method: DISSECT (R, quasar)",
  paste0("status: ", status),
  "units: time in milliseconds, memory in MiB (1 MiB = 1024 KiB, as sacct reports)",
  "note: preprocessing (dissect_process) is excluded from all reported times",
  sprintf("note: test_in_mix = %d, so only that many target samples enter the",
          TEST_IN_MIX),
  "      consistency term; raise it for the target to influence t_train",
  paste0("series: ", series),
  paste0("train_file: ", basename(train_file)),
  paste0("test_file: ", basename(test_file)),
  sprintf("n_train_samples: %d", n_train_samples),
  sprintf("n_test_samples: %d", n_test_samples),
  sprintf("n_genes: %d", n_genes),
  sprintf("n_celltypes: %d", n_celltypes),
  sprintf("n_models: %d", N_MODELS),
  sprintf("n_steps: %d", N_STEPS),
  sprintf("batch_size: %d", BATCH_SIZE),
  sprintf("learning_rate: %g", LR),
  sprintf("var_cutoff: %g", VAR_CUTOFF),
  sprintf("test_in_mix: %d", TEST_IN_MIX),
  paste0("mix: ", MIX),
  paste0("loss: ", LOSS),
  paste0("device_requested: ", DEVICE),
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