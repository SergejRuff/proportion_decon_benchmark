#!/usr/bin/env Rscript
# =============================================================================
# collect_results.R
#
# Brings all HIV time/RAM measurements together. Every method run writes one
# text file into output/hiv/<method_id>/ whose standardized block holds, per
# phase, the runtime, the peak RAM and the time-averaged (mean) RAM:
#
#   reference-based methods (BayesPrism, MuSiC, MEAD, RNA-Sieve)
#       total
#   deep-learning methods (Scaden, DISSECT, OmicsTweezer, TAPE; Python and R)
#       train, inference, total  (total = train + inference)
#
# Over the 5 repeats (different seeds) of each condition this script reports
# mean and sd of runtime, peak RAM and mean RAM (and GPU peak where recorded).
#
# Output (output/hiv/results/):
#   runs.tsv              one row per run and phase, the raw repeat values
#   summary_long.tsv      mean, sd and n per method, condition and phase
#   summary_wide.tsv      one row per method and condition, "mean ± sd" text
#   missing_or_failed.tsv expected runs without a successful result file
#
#   Rscript collect_results.R        (working directory: run_time_ram_usage)
#
# Only base R is needed. Times are in seconds, memory in MiB.
# =============================================================================

rm(list = ls())
options(stringsAsFactors = FALSE)

source("time_ram_config.R")

RESULT_DIR <- file.path(TR_OUT, "results")
dir.create(RESULT_DIR, recursive = TRUE, showWarnings = FALSE)

METHODS <- data.frame(
  method_id = c("bayesprism", "music", "mead", "rnasieve",
                "scaden_python", "scaden_r", "dissect_python", "dissect_r",
                "omicstweezer_python", "omicstweezer_r",
                "tape_overall_python", "tape_overall_r",
                "tape_highres_python", "tape_highres_r"),
  method = c("BayesPrism", "MuSiC", "MEAD", "RNA-Sieve",
             "Scaden", "Scaden", "DISSECT", "DISSECT",
             "OmicsTweezer", "OmicsTweezer",
             "TAPE (overall)", "TAPE (overall)",
             "TAPE (high-resolution)", "TAPE (high-resolution)"),
  implementation = c("R", "R", "R", "Python",
                     "Python", "R", "Python", "R", "Python", "R",
                     "Python", "R", "Python", "R"),
  type = c(rep("reference", 4), rep("deep_learning", 10))
)

PHASES  <- c("train", "inference", "total")
METRICS <- c(runtime_s = "runtime_s", peak_ram_mib = "peak_ram_mb",
             mean_ram_mib = "mean_ram_mb", gpu_peak_mib = "gpu_peak_mb")

# ---- read one result file ---------------------------------------------------
read_kv <- function(f) {
  x <- readLines(f, warn = FALSE)
  x <- x[grepl("^[A-Za-z0-9_]+: ", x)]
  keys <- sub(":.*$", "", x)
  vals <- sub("^[^:]+: ", "", x)
  keep <- !duplicated(keys)
  stats::setNames(as.list(vals[keep]), keys[keep])
}

as_num <- function(x) suppressWarnings(as.numeric(if (is.null(x)) NA else x))

parse_run <- function(f, method_id) {
  kv <- read_kv(f)
  if (is.null(kv$method_id)) return(NULL)                  # pre-HIV format
  if (!is.null(kv$phase) && kv$phase != "both") return(NULL)  # split train/predict runs

  out <- data.frame(
    method_id = method_id,
    series    = kv$benchmark_series,
    train_n   = as_num(kv$train_n),
    test_n    = as_num(kv$test_n),
    rep       = as.integer(as_num(kv[["repeat"]])),
    seed      = as.integer(as_num(kv$seed)),
    status    = if (is.null(kv$status)) NA_character_ else kv$status,
    ok        = !is.null(kv$status) && grepl("^ok", kv$status),
    host      = if (is.null(kv$host)) NA_character_ else kv$host,
    file      = basename(f)
  )

  phase_rows <- lapply(PHASES, function(p) {
    vals <- vapply(METRICS, function(m) as_num(kv[[paste0(p, "_", m)]]), numeric(1))
    if (all(is.na(vals))) return(NULL)
    cbind(out, phase = p, as.data.frame(as.list(vals)),
          ram_samples = as_num(kv[[paste0(p, "_ram_samples")]]))
  })
  do.call(rbind, phase_rows)
}

# ---- collect ----------------------------------------------------------------
runs <- list()
skipped <- 0L
for (mid in METHODS$method_id) {
  files <- list.files(file.path(TR_OUT, mid), pattern = "\\.txt$", full.names = TRUE)
  for (f in files) {
    r <- tryCatch(parse_run(f, mid), error = function(e) {
      message("could not parse ", f, ": ", conditionMessage(e)); NULL })
    if (is.null(r)) skipped <- skipped + 1L else runs[[length(runs) + 1L]] <- r
  }
}

if (!length(runs)) stop("no result files with a standardized metrics block under ", TR_OUT)

runs <- do.call(rbind, runs)
runs <- merge(METHODS, runs, by = "method_id", sort = FALSE)
runs$phase <- factor(runs$phase, levels = PHASES)
runs <- runs[order(match(runs$method_id, METHODS$method_id), runs$series,
                   runs$train_n, runs$test_n, runs$phase, runs$rep), ]
rownames(runs) <- NULL

cat(sprintf("read %d result files (%d runs ok), skipped %d without a metrics block\n",
            length(unique(runs$file)), length(unique(runs$file[runs$ok])), skipped))

# ---- summary over repeats ---------------------------------------------------
key_cols <- c("method_id", "method", "implementation", "type", "series",
              "train_n", "test_n", "phase")

ok_runs <- runs[runs$ok, ]
# paste() keeps NA train_n (reference methods) as its own group
groups  <- split(ok_runs, do.call(paste, c(ok_runs[key_cols], sep = "|")))

summary_long <- do.call(rbind, lapply(groups, function(g) {
  row <- g[1, key_cols]
  row$n_repeats <- nrow(g)
  for (m in names(METRICS)) {
    v <- g[[m]]
    row[[paste0(m, "_mean")]] <- if (all(is.na(v))) NA_real_ else mean(v, na.rm = TRUE)
    row[[paste0(m, "_sd")]]   <- if (sum(!is.na(v)) < 2) NA_real_ else stats::sd(v, na.rm = TRUE)
  }
  row
}))
summary_long <- summary_long[order(match(summary_long$method_id, METHODS$method_id),
                                   summary_long$series, summary_long$train_n,
                                   summary_long$test_n, summary_long$phase), ]
rownames(summary_long) <- NULL

pm <- function(m, s, digits) {
  ifelse(is.na(m), NA_character_,
         ifelse(is.na(s), formatC(m, format = "f", digits = digits),
                paste(formatC(m, format = "f", digits = digits), "±",
                      formatC(s, format = "f", digits = digits))))
}

wide_keys <- c("method_id", "method", "implementation", "type", "series", "train_n", "test_n")
summary_wide <- unique(summary_long[wide_keys])
for (p in PHASES) {
  sp <- summary_long[summary_long$phase == p, ]
  if (!nrow(sp)) next
  idx <- match(do.call(paste, summary_wide[wide_keys]), do.call(paste, sp[wide_keys]))
  summary_wide[[paste0(p, "_n_repeats")]]    <- sp$n_repeats[idx]
  summary_wide[[paste0(p, "_runtime_s")]]    <- pm(sp$runtime_s_mean[idx],    sp$runtime_s_sd[idx], 2)
  summary_wide[[paste0(p, "_peak_ram_mib")]] <- pm(sp$peak_ram_mib_mean[idx], sp$peak_ram_mib_sd[idx], 1)
  summary_wide[[paste0(p, "_mean_ram_mib")]] <- pm(sp$mean_ram_mib_mean[idx], sp$mean_ram_mib_sd[idx], 1)
  summary_wide[[paste0(p, "_gpu_peak_mib")]] <- pm(sp$gpu_peak_mib_mean[idx], sp$gpu_peak_mib_sd[idx], 1)
}

# ---- completeness -----------------------------------------------------------
expected <- do.call(rbind, lapply(seq_len(nrow(METHODS)), function(i) {
  cond <- if (METHODS$type[i] == "reference") reference_conditions() else dl_conditions()
  jobs <- expand_repeats(cond)
  data.frame(method_id = METHODS$method_id[i], series = jobs$series,
             train_n = jobs$train_n, test_n = jobs$test_n, rep = jobs$rep,
             task_id = jobs$task_id)
}))

run_files <- unique(runs[c("method_id", "series", "train_n", "test_n", "rep", "status", "ok")])
key <- function(d) paste(d$method_id, d$series, d$train_n, d$test_n, d$rep)
expected$ok <- key(expected) %in% key(run_files[run_files$ok, ])

missing_or_failed <- expected[!expected$ok, setdiff(names(expected), "ok")]
missing_or_failed$status <- run_files$status[match(key(missing_or_failed), key(run_files))]
missing_or_failed$status[is.na(missing_or_failed$status)] <- "no result file"

# ---- write ------------------------------------------------------------------
write_tsv <- function(x, name) {
  f <- file.path(RESULT_DIR, name)
  utils::write.table(x, f, sep = "\t", quote = FALSE, row.names = FALSE, na = "NA",
                     fileEncoding = "UTF-8")
  cat(sprintf("wrote %-24s %6d rows  %s\n", name, nrow(x), f))
}

write_tsv(runs[, c("method_id", "method", "implementation", "type", "series",
                   "train_n", "test_n", "rep", "seed", "phase", "status", "ok",
                   names(METRICS), "ram_samples", "host", "file")], "runs.tsv")
write_tsv(summary_long, "summary_long.tsv")
write_tsv(summary_wide, "summary_wide.tsv")
write_tsv(missing_or_failed, "missing_or_failed.tsv")

cat("\nruns of the benchmark grid per method (ok / expected):\n")
n_exp <- table(factor(expected$method_id, levels = METHODS$method_id))
n_ok  <- table(factor(expected$method_id[expected$ok], levels = METHODS$method_id))
print(data.frame(method_id = METHODS$method_id, ok = as.integer(n_ok),
                 expected = as.integer(n_exp)), row.names = FALSE)
