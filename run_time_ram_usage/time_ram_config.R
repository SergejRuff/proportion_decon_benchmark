# =============================================================================
# time_ram_config.R
#
# Shared settings for the HIV time/RAM benchmark. Every R script in
# run_time_ram_usage sources this file (working directory = run_time_ram_usage),
# so paths, the size grid, the repeats and their seeds are defined once.
# methods/time_ram_config.py mirrors it for the Python scripts.
# =============================================================================

TR_PROJ <- "/mnt/ceph-hdd/cold/nhr_ni_starter_26854/bulk_deconvolution"

HIV_FILE <- file.path(TR_PROJ, "data/data_derived/hiv_data/HIV_blood_processed.rds")

TR_DATA <- Sys.getenv("TR_DATA_ROOT", file.path(TR_PROJ, "data/data_derived/hiv_data/time_ram"))
TR_H5AD <- file.path(TR_DATA, "h5ad")
BENCHMARK_ID <- "size_scaling_v2"
TR_OUT <- Sys.getenv("TR_OUTPUT_ROOT", file.path(
  TR_PROJ, "proportion_decon_benchmark/run_time_ram_usage/output/hiv", BENCHMARK_ID))

SC_TRAIN_FILE <- file.path(TR_DATA, "train_hiv.RDS")
SC_TEST_FILE  <- file.path(TR_DATA, "test_hiv.RDS")
TRAIN_DIR     <- file.path(TR_DATA, "train_time_ram")
TEST_DIR      <- file.path(TR_DATA, "test_time_ram")

CELLTYPE_COLUMN <- "cell_type"
PATIENT_COLUMN  <- "subject_id"

# Ten sizes per series; only deep-learning methods vary training size.
# Fix test size at 1,000 or training size at 5,000, respectively.
TRAIN_SIZES <- c(100L, 250L, 500L, 1000L, 2000L, 3000L, 5000L, 7500L, 10000L, 20000L)
TEST_SIZES  <- c(10L, 25L, 50L, 100L, 250L, 500L, 1000L, 2000L, 3500L, 5000L)
STD_TRAIN_N <- 5000L
STD_TEST_N  <- 1000L

N_GENES        <- 10000L
CELLS_PER_BULK <- 100L

# every condition is run N_REPEATS times, repeat r with seed SEED_STRIDE * r
N_REPEATS   <- 5L
SEED_STRIDE <- 1000L

# existing results are kept and their runs skipped; OVERWRITE=1 in the
# environment (e.g. OVERWRITE=1 sbatch ...) recomputes them
OVERWRITE <- tolower(Sys.getenv("OVERWRITE", "FALSE")) %in% c("1", "true", "yes")

# a run counts as done when its result file reports status ok and carries the
# standardized metrics block; failed or incomplete runs are recomputed
result_done <- function(out_file, overwrite = OVERWRITE) {
  if (isTRUE(overwrite) || !file.exists(out_file)) return(FALSE)
  x <- readLines(out_file, warn = FALSE)
  status <- grep("^status: ", x, value = TRUE)
  done <- length(status) > 0L && grepl("^status: ok", status[1]) &&
    any(grepl("^method_id: ", x)) &&
    paste0("benchmark_id: ", BENCHMARK_ID) %in% x &&
    file.exists(measurement_path(out_file)) && file.exists(ram_trace_path(out_file)) &&
    file.exists(timing_path(out_file))
  if (done) cat("result already present, skipping (OVERWRITE=1 to rerun):", out_file, "\n")
  done
}

train_bulk_file <- function(n) file.path(TRAIN_DIR, sprintf("train_bulk_n%d.rds", n))
test_bulk_file  <- function(n) file.path(TEST_DIR,  sprintf("test_bulk_n%d.rds", n))

STD_TRAIN <- train_bulk_file(STD_TRAIN_N)
STD_TEST  <- test_bulk_file(STD_TEST_N)

repeat_seed <- function(rep) SEED_STRIDE * as.integer(rep)

method_out_dir <- function(method) {
  d <- file.path(TR_OUT, method)
  dir.create(d, recursive = TRUE, showWarnings = FALSE)
  d
}

# training-size series (test fixed at STD_TEST_N) and test-size series
# (train fixed at STD_TRAIN_N), for methods that train on pseudobulks
dl_conditions <- function() {
  rbind(
    data.frame(series = "training_size", train_n = TRAIN_SIZES, test_n = STD_TEST_N,
               stringsAsFactors = FALSE),
    data.frame(series = "test_size", train_n = STD_TRAIN_N, test_n = TEST_SIZES,
               stringsAsFactors = FALSE)
  )
}

# test-size series only, for methods that use the single-cell reference
reference_conditions <- function() {
  data.frame(series = "test_size", train_n = NA_integer_, test_n = TEST_SIZES,
             stringsAsFactors = FALSE)
}

# repeat-major order: tasks 0..(n-1) are repeat 1 of every condition, the next
# n tasks repeat 2, and so on, so a partial run already covers the whole grid
expand_repeats <- function(conditions) {
  n <- nrow(conditions)
  jobs <- conditions[rep(seq_len(n), times = N_REPEATS), , drop = FALSE]
  jobs$rep     <- rep(seq_len(N_REPEATS), each = n)
  jobs$seed    <- repeat_seed(jobs$rep)
  jobs$task_id <- seq_len(nrow(jobs)) - 1L
  rownames(jobs) <- NULL
  jobs
}

train_file_for <- function(series, n) {
  if (series == "training_size") train_bulk_file(n) else STD_TRAIN
}

test_file_for <- function(series, n) {
  if (series == "test_size") test_bulk_file(n) else STD_TEST
}

# "list" prints the task table and exits; otherwise the task id comes from the
# first argument or SLURM_ARRAY_TASK_ID
select_task <- function(jobs, args = commandArgs(trailingOnly = TRUE)) {
  if (length(args) && identical(tolower(args[[1]]), "list")) {
    print(jobs, row.names = FALSE)
    quit(save = "no", status = 0)
  }
  task <- if (length(args)) args[[1]] else Sys.getenv("SLURM_ARRAY_TASK_ID", "")
  task <- suppressWarnings(as.integer(task))
  if (is.na(task) || task < 0L || task >= nrow(jobs))
    stop("task id out of range (0-", nrow(jobs) - 1L, "); pass it or set SLURM_ARRAY_TASK_ID")
  as.list(jobs[jobs$task_id == task, , drop = FALSE])
}

condition_tag <- function(series, train_n, test_n, rep) {
  sprintf("%s_train%09d_test%09d_rep%d", series, as.integer(train_n),
          as.integer(test_n), as.integer(rep))
}

bulk_expression <- function(obj) {
  if (is.list(obj) && !is.null(obj$bulk_expression_profiles))
    obj <- obj$bulk_expression_profiles
  obj
}

# =============================================================================
# Runtime and RAM of the timed phases
#
# mem_sampler.sh records the resident memory of this process plus all of its
# child processes every MEM_INTERVAL seconds. Per phase (train, inference,
# total) the scripts report
#   runtime_s    wall time of the phase
#   peak_ram_mb  max(sampled peak, kernel VmHWM of the phase when available)
#   mean_ram_mb  arithmetic mean of sampled RAM during the phase
# and collect_results.R turns the 5 repeats into mean +- sd.
# =============================================================================

MEM_SAMPLER  <- normalizePath("mem_sampler.sh", mustWork = FALSE)
MEM_INTERVAL <- as.numeric(Sys.getenv("MEM_SAMPLE_INTERVAL", "0.25"))
if (!is.finite(MEM_INTERVAL) || MEM_INTERVAL <= 0)
  stop("MEM_SAMPLE_INTERVAL must be positive and finite")

epoch_now <- function() as.numeric(Sys.time())

mem_monitor_start <- function(out_file = NULL) {
  if (!file.exists(MEM_SAMPLER)) stop("memory sampler not found: ", MEM_SAMPLER)
  d <- tempfile("memmon_")
  dir.create(d, recursive = TRUE)
  trace <- if (is.null(out_file)) file.path(d, "samples.csv") else ram_trace_path(out_file)
  dir.create(dirname(trace), recursive = TRUE, showWarnings = FALSE)
  # Invalidate an older completion marker before replacing this run's trace.
  if (!is.null(out_file)) unlink(out_file)
  if (file.exists(trace)) unlink(trace)
  mon <- list(dir = d, samples = trace, stop = file.path(d, "stop"))
  system2("bash", shQuote(c(MEM_SAMPLER, Sys.getpid(), mon$samples, mon$stop, MEM_INTERVAL)),
          wait = FALSE, stdout = FALSE, stderr = FALSE)
  waited <- 0
  while ((!file.exists(mon$samples) || length(readLines(mon$samples, n = 2L, warn = FALSE)) < 2L) && waited < 10) {
    Sys.sleep(0.05); waited <- waited + 0.05
  }
  if (waited >= 10) {
    file.create(mon$stop)
    stop("Memory sampler produced no samples; model run was not started")
  }
  mon$started <- epoch_now()
  mon
}

mem_monitor_stop <- function(mon) {
  finished <- epoch_now()
  file.create(mon$stop)
  waited <- 0
  while (!file.exists(paste0(mon$stop, ".done")) && waited < 10 + 2 * MEM_INTERVAL) {
    Sys.sleep(0.05); waited <- waited + 0.05
  }
  samples <- tryCatch(
    utils::read.csv(mon$samples, colClasses = "numeric"),
    error = function(e) data.frame(t = numeric(), rss_kb = numeric()))
  names(samples) <- c("t", "rss_kb")
  samples <- samples[is.finite(samples$t) & is.finite(samples$rss_kb), , drop = FALSE]
  attr(samples, "started") <- mon$started
  attr(samples, "finished") <- finished
  attr(samples, "trace_file") <- mon$samples
  # Keep the stop signal in place if a slow sampler has not exited yet.
  if (file.exists(paste0(mon$stop, ".done"))) unlink(mon$dir, recursive = TRUE)
  samples
}

# samples inside any [from, to] window; a window shorter than the sampling
# interval falls back to the samples just before and after it
mem_window_stats <- function(samples, from, to) {
  keep <- !is.na(from) & !is.na(to)
  from <- from[keep]; to <- to[keep]
  if (!nrow(samples) || !length(from)) return(c(peak = NA_real_, mean = NA_real_, min = NA_real_, sd = NA_real_, n = 0))
  idx <- integer()
  for (w in seq_along(from)) {
    inside <- which(samples$t >= from[w] & samples$t <= to[w])
    if (!length(inside)) {
      before <- which(samples$t < from[w]); after <- which(samples$t > to[w])
      inside <- c(if (length(before)) max(before), if (length(after)) min(after))
    }
    idx <- c(idx, inside)
  }
  idx <- unique(idx)
  if (!length(idx)) return(c(peak = NA_real_, mean = NA_real_, min = NA_real_, sd = NA_real_, n = 0))
  rss <- samples$rss_kb[idx] / 1024
  c(peak = max(rss), mean = mean(rss), min = min(rss), sd = stats::sd(rss), n = length(idx))
}

finite_max <- function(...) {
  x <- suppressWarnings(max(c(...), na.rm = TRUE))
  if (is.finite(x)) x else NA_real_
}

# from / runtime_s may be vectors when a phase is split into several windows
phase_metrics <- function(samples, from, runtime_s, vmhwm_mb = NA_real_,
                          gpu_peak_mb = NA_real_) {
  ok <- !is.na(from) & !is.na(runtime_s)
  if (!any(ok))
    return(list(from = NA_real_, to = NA_real_, runtime_s = NA_real_,
                peak_ram_mb = NA_real_, mean_ram_mb = NA_real_,
                min_ram_mb = NA_real_, sd_ram_mb = NA_real_, n_samples = 0,
                gpu_peak_mb = gpu_peak_mb))
  from <- from[ok]; to <- from + runtime_s[ok]
  s <- mem_window_stats(samples, from, to)
  list(from = from, to = to, runtime_s = sum(runtime_s[ok]),
       peak_ram_mb = finite_max(s[["peak"]], vmhwm_mb),
       mean_ram_mb = unname(s[["mean"]]), min_ram_mb = unname(s[["min"]]),
       sd_ram_mb = unname(s[["sd"]]), n_samples = unname(s[["n"]]),
       gpu_peak_mb = gpu_peak_mb)
}

total_metrics <- function(samples, phases, gpu_peak_mb = NA_real_) {
  from <- unlist(lapply(phases, `[[`, "from"))
  to   <- unlist(lapply(phases, `[[`, "to"))
  ok   <- !is.na(from) & !is.na(to)
  s    <- mem_window_stats(samples, from[ok], to[ok])
  runtime <- sum(vapply(phases, function(p) p$runtime_s, numeric(1)), na.rm = TRUE)
  list(from = from[ok], to = to[ok],
       runtime_s = if (any(ok)) runtime else NA_real_,
       peak_ram_mb = finite_max(s[["peak"]], vapply(phases, function(p) p$peak_ram_mb, numeric(1))),
       mean_ram_mb = unname(s[["mean"]]), min_ram_mb = unname(s[["min"]]),
       sd_ram_mb = unname(s[["sd"]]), n_samples = unname(s[["n"]]),
       gpu_peak_mb = finite_max(gpu_peak_mb, vapply(phases, function(p) p$gpu_peak_mb, numeric(1))))
}

# the standardized block every result file carries; collect_results.R reads it
metric_lines <- function(method_id, series, train_n, test_n, phases) {
  fmt <- function(x, digits) if (is.na(x)) "NA" else formatC(x, format = "f", digits = digits)
  c("",
    "# ---- standardized metrics (collect_results.R) ----",
    paste0("method_id: ", method_id),
    paste0("benchmark_id: ", BENCHMARK_ID),
    paste0("benchmark_series: ", series),
    paste0("train_n: ", if (is.na(train_n)) "NA" else as.integer(train_n)),
    paste0("test_n: ", as.integer(test_n)),
    paste0("ram_sample_interval_s: ", MEM_INTERVAL),
    unlist(lapply(names(phases), function(p) {
      m <- phases[[p]]
      c(paste0(p, "_runtime_s: ",   fmt(m$runtime_s, 3)),
        paste0(p, "_peak_ram_mb: ", fmt(m$peak_ram_mb, 1)),
        paste0(p, "_mean_ram_mb: ", fmt(m$mean_ram_mb, 1)),
        paste0(p, "_ram_samples: ", as.integer(m$n_samples)),
        paste0(p, "_gpu_peak_mb: ", fmt(m$gpu_peak_mb, 1)))
    }), use.names = FALSE))
}

# One file per task: arrays never append to a shared CSV.
measurement_path <- function(out_file) {
  file.path(dirname(out_file), "measurements", paste0(tools::file_path_sans_ext(basename(out_file)), ".csv"))
}
ram_trace_path <- function(out_file) {
  file.path(dirname(out_file), "ram_samples", paste0(tools::file_path_sans_ext(basename(out_file)), ".csv"))
}
timing_path <- function(out_file) {
  file.path(dirname(out_file), "timing_windows", paste0(tools::file_path_sans_ext(basename(out_file)), ".csv"))
}

atomic_write_csv <- function(x, path) {
  dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
  tmp <- tempfile("measurement_", tmpdir = dirname(path))
  on.exit(unlink(tmp), add = TRUE)
  utils::write.csv(x, tmp, row.names = FALSE, na = "NA", fileEncoding = "UTF-8")
  if (!file.rename(tmp, path)) stop("Cannot write ", path)
}

write_measurements <- function(out_file, lines, phases, samples) {
  fields <- lines[grepl("^[A-Za-z0-9_]+: ", lines)]
  kv <- stats::setNames(sub("^[^:]+: ", "", fields), sub(":.*$", "", fields))
  get <- function(key, fallback = NA_character_) {
    value <- unname(kv[key]); if (is.na(value)) fallback else value
  }
  start <- attr(samples, "started"); end <- attr(samples, "finished")
  whole <- phase_metrics(samples, start, end - start)
  whole$peak_ram_mb <- finite_max(whole$peak_ram_mb,
    vapply(phases, function(x) x$peak_ram_mb, numeric(1)),
    suppressWarnings(as.numeric(kv[grepl("^peak_rss_after_.*_mb$", names(kv))])))
  whole$gpu_peak_mb <- finite_max(vapply(phases, function(x) x$gpu_peak_mb, numeric(1)))
  names(phases)[names(phases) == "total"] <- "model_total"
  phases$whole_run <- whole
  windows <- do.call(rbind, lapply(names(phases), function(phase) {
    m <- phases[[phase]]
    valid <- is.finite(m$from) & is.finite(m$to)
    if (!any(valid)) return(NULL)
    data.frame(phase = phase, window = seq_len(sum(valid)),
               started_epoch_s = m$from[valid], finished_epoch_s = m$to[valid],
               runtime_s = m$to[valid] - m$from[valid])
  }))
  atomic_write_csv(windows, timing_path(out_file))
  series <- get("benchmark_series")
  integer_field <- function(key) {
    value <- get(key)
    if (is.na(value) || value == "NA") NA_integer_ else as.integer(value)
  }
  train_n <- integer_field("train_n"); test_n <- integer_field("test_n")
  rows <- lapply(names(phases), function(phase) {
    m <- phases[[phase]]
    data.frame(
      benchmark_id = BENCHMARK_ID, method_id = get("method_id"),
      run_id = tools::file_path_sans_ext(basename(out_file)), series = series,
      train_n = train_n, test_n = test_n,
      varying_n = if (series == "training_size") train_n else test_n,
      rep = integer_field("repeat"), seed = integer_field("seed"),
      run_scope = get("phase", "both"), phase = phase, status = get("status"),
      ok = startsWith(get("status", ""), "ok"),
      runtime_s = m$runtime_s, runtime_ms = m$runtime_s * 1000,
      peak_ram_mib = m$peak_ram_mb, mean_ram_mib = m$mean_ram_mb,
      min_ram_mib = m$min_ram_mb, sd_ram_mib = m$sd_ram_mb,
      ram_samples = m$n_samples, gpu_peak_mib = m$gpu_peak_mb,
      run_started_epoch_s = start, run_finished_epoch_s = end,
      ram_sample_interval_s = MEM_INTERVAL, host = get("host"),
      slurm_job = get("slurm_job"), slurm_task = get("slurm_task"),
      cpus = get("cpus"), cuda_visible_devices = Sys.getenv("CUDA_VISIBLE_DEVICES", ""),
      finished_at = get("finished_at"),
      ram_trace_file = file.path("ram_samples", basename(ram_trace_path(out_file))),
      timing_file = file.path("timing_windows", basename(timing_path(out_file))),
      details_file = basename(out_file), stringsAsFactors = FALSE
    )
  })
  atomic_write_csv(do.call(rbind, rows), measurement_path(out_file))
  # Write the completion marker only after the CSV and the persistent trace exist.
  writeLines(lines, out_file)
  invisible(rows)
}
