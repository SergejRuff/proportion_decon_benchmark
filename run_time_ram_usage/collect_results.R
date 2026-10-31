#!/usr/bin/env Rscript
# Collect saved CSVs and estimate scaling without running any model.
# Rscript run_time_ram_usage/collect_results.R [--merge-ram-traces]
# TR_OUTPUT_ROOT optionally selects a copied result directory.
options(stringsAsFactors = FALSE)
script_arg <- grep("^--file=", commandArgs(), value = TRUE)
script_dir <- dirname(normalizePath(sub("^--file=", "", script_arg[1])))
source(file.path(script_dir, "time_ram_config.R"))
source(file.path(script_dir, "scaling_analysis.R"))
args <- commandArgs(trailingOnly = TRUE)
if (any(!args %in% "--merge-ram-traces")) stop("Unknown argument. Use --merge-ram-traces or no arguments.")

METHODS <- data.frame(
  method_id = c("bayesprism", "music", "mead", "rnasieve",
    "scaden_python", "scaden_r", "dissect_python", "dissect_r",
    "omicstweezer_python", "omicstweezer_r", "tape_overall_python", "tape_overall_r",
    "tape_highres_python", "tape_highres_r"),
  type = c(rep("reference", 4), rep("deep_learning", 10)))
expected <- do.call(rbind, lapply(seq_len(nrow(METHODS)), function(i) {
  jobs <- expand_repeats(if (METHODS$type[i] == "reference") reference_conditions() else dl_conditions())
  data.frame(method_id = METHODS$method_id[i], jobs)
}))
RESULT_DIR <- file.path(TR_OUT, "results")
dir.create(RESULT_DIR, recursive = TRUE, showWarnings = FALSE)
write_result <- function(x, name) {
  atomic_write_csv(x, file.path(RESULT_DIR, name))
  cat(sprintf("%s: %d rows\n", name, nrow(x)))
}
required <- c("benchmark_id", "method_id", "run_id", "series", "train_n", "test_n",
  "varying_n", "rep", "seed", "run_scope", "phase", "status", "ok", "runtime_s",
  "runtime_ms", "peak_ram_mib", "mean_ram_mib", "min_ram_mib", "sd_ram_mib",
  "ram_samples", "gpu_peak_mib", "run_started_epoch_s", "run_finished_epoch_s",
  "ram_sample_interval_s", "ram_trace_file", "timing_file", "details_file")
numeric_cols <- c("train_n", "test_n", "varying_n", "rep", "seed", "runtime_s",
  "runtime_ms", "peak_ram_mib", "mean_ram_mib", "min_ram_mib", "sd_ram_mib",
  "ram_samples", "gpu_peak_mib", "run_started_epoch_s", "run_finished_epoch_s",
  "ram_sample_interval_s")
pieces <- list()
for (mid in METHODS$method_id) {
  files <- sort(list.files(file.path(TR_OUT, mid, "measurements"), "\\.csv$", full.names = TRUE))
  for (f in files) {
    d <- tryCatch(read.csv(f, check.names = FALSE), error = function(e) {
      warning("Cannot read ", f, ": ", conditionMessage(e)); NULL
    })
    if (is.null(d) || !nrow(d)) next
    if (!all(required %in% names(d))) stop("Missing measurement columns: ", f)
    if (any(d$benchmark_id != BENCHMARK_ID) || any(d$method_id != mid)) {
      warning("Ignoring wrong benchmark or method: ", f); next
    }
    for (nm in numeric_cols) d[[nm]] <- suppressWarnings(as.numeric(d[[nm]]))
    d$ok <- tolower(as.character(d$ok)) %in% c("true", "1") & startsWith(d$status, "ok")
    d$source_csv <- file.path(mid, "measurements", basename(f))
    # The .txt marker is written last; its absence means a run is still writing,
    # or a rerun was interrupted. Keep rows but exclude them from analysis.
    d$files_complete <- file.exists(file.path(TR_OUT, mid, d$details_file)) &
      file.exists(file.path(TR_OUT, mid, d$ram_trace_file)) &
      file.exists(file.path(TR_OUT, mid, d$timing_file))
    # Repetitions beyond N_REPEATS remain in raw exports, but not in summaries
    # or slopes, so older five-repeat runs can share this output directory.
    d$in_design <- run_key(d) %in% run_key(expected) &
      d$seed == repeat_seed(d$rep) &
      d$varying_n == ifelse(d$series == "training_size", d$train_n, d$test_n)
    d$analysis_eligible <- d$ok & d$files_complete & d$in_design & d$run_scope == "both"
    d$analysis_eligible[is.na(d$analysis_eligible)] <- FALSE
    pieces[[length(pieces) + 1L]] <- d
  }
}
if (length(pieces)) {
  # Allow auxiliary metadata columns to be added by individual runners.
  all_cols <- unique(unlist(lapply(pieces, names)))
  runs <- do.call(rbind, lapply(pieces, function(d) {
    for (nm in setdiff(all_cols, names(d))) d[[nm]] <- NA
    d[all_cols]
  }))
  runs <- runs[order(runs$method_id, runs$series, runs$varying_n, runs$rep, runs$phase), ]
} else {
  runs <- as.data.frame(setNames(rep(list(character()), length(required)), required))
  for (nm in numeric_cols) runs[[nm]] <- numeric()
  runs$source_csv <- character()
  runs$files_complete <- runs$in_design <- runs$analysis_eligible <- logical()
}
valid <- runs[runs$analysis_eligible, , drop = FALSE]
if (anyDuplicated(paste(run_key(valid), valid$phase)))
  stop("Duplicate successful measurements for the same method/condition/repetition/phase.")
write_result(runs, "all_measurements.csv")
for (mid in unique(runs$method_id))
  atomic_write_csv(runs[runs$method_id == mid, ], file.path(TR_OUT, mid, "measurements.csv"))

whole <- valid[valid$phase == "whole_run" & is.finite(valid$runtime_ms) &
                 is.finite(valid$peak_ram_mib) & valid$ram_samples > 0, , drop = FALSE]
expected$ok <- run_key(expected) %in% run_key(whole)
missing <- expected[!expected$ok, , drop = FALSE]
observed <- runs[runs$phase == "whole_run" & runs$run_scope == "both", , drop = FALSE]
idx <- match(run_key(missing), run_key(observed))
missing$status <- ifelse(is.na(idx), "no completed measurement CSV", observed$status[idx])
needs_reason <- !is.na(idx) & observed$ok[idx] %in% TRUE
missing$status[needs_reason] <- "incomplete files, missing RAM, or invalid design metadata"
write_result(missing, "missing_or_failed.csv")

# Every phase in a curve must belong to a successfully measured whole run.
valid <- valid[run_key(valid) %in% run_key(whole), , drop = FALSE]
write_result(condition_summary(valid), "condition_summary.csv")
precision <- as.numeric(Sys.getenv("SLOPE_RELATIVE_PRECISION", "0.10"))
scaling <- fit_scaling(valid, TRAIN_SIZES, TEST_SIZES, N_REPEATS, precision)
write_result(scaling$repeats, "repeat_slopes.csv")
write_result(scaling$slopes, "scaling_slopes.csv")

# Optional: merge raw traces one run at a time, without keeping all traces in RAM.
# Individual per-run traces always remain available, even without this export.
if ("--merge-ram-traces" %in% args) {
  target <- file.path(RESULT_DIR, "all_ram_samples.csv")
  tmp <- tempfile("ram_merge_", tmpdir = RESULT_DIR)
  template <- data.frame(method_id = character(), run_id = character(), series = character(),
    train_n = numeric(), test_n = numeric(), rep = integer(), seed = integer(),
    status = character(), epoch_s = numeric(), elapsed_s = numeric(),
    rss_kib = numeric(), rss_mib = numeric(), in_whole_run = logical())
  write.csv(template, tmp, row.names = FALSE)
  trace_runs <- runs[runs$phase == "whole_run" & runs$files_complete, , drop = FALSE]
  for (i in seq_len(nrow(trace_runs))) {
    r <- trace_runs[i, ]
    trace <- read.csv(file.path(TR_OUT, r$method_id, r$ram_trace_file))
    if (!nrow(trace)) next
    trace <- trace[is.finite(trace$epoch_s) & is.finite(trace$rss_kib), , drop = FALSE]
    if (!nrow(trace)) next
    out <- cbind(r[rep(1L, nrow(trace)), c("method_id", "run_id", "series", "train_n",
                  "test_n", "rep", "seed", "status")],
      epoch_s = trace$epoch_s, elapsed_s = trace$epoch_s - r$run_started_epoch_s,
      rss_kib = trace$rss_kib, rss_mib = trace$rss_kib / 1024,
      in_whole_run = trace$epoch_s >= r$run_started_epoch_s & trace$epoch_s <= r$run_finished_epoch_s)
    write.table(out, tmp, sep = ",", row.names = FALSE, col.names = FALSE,
                append = TRUE, na = "NA", qmethod = "double")
  }
  if (!file.rename(tmp, target)) stop("Cannot write ", target)
  cat("all_ram_samples.csv: merged raw RAM traces\n")
}
cat(sprintf("\nComplete whole runs: %d / %d. Results: %s\n", sum(expected$ok), nrow(expected), RESULT_DIR))
