#!/usr/bin/env Rscript
# =============================================================================
# music_time_ram.R
#
# Runs MuSiC on one HIV test pseudobulk file using train_hiv.RDS as the
# single-cell reference, and writes ONLY the runtime and memory measurements.
# The estimated proportions are deliberately discarded.
#
# Every test size is run N_REPEATS times, each repeat with its own seed
# (see time_ram_config.R), so mean and sd can be reported.
#
#   Rscript music_time_ram.R <task_id>
#   Rscript music_time_ram.R list
# =============================================================================

rm(list = ls())

suppressPackageStartupMessages({
  library(Seurat)
  library(SingleCellExperiment)
  library(Matrix)
  library(MuSiC)
})

source("time_ram_config.R")

# ---- settings ---------------------------------------------------------------
SC_FILE <- SC_TRAIN_FILE
OUT_DIR <- method_out_dir("music")

# ---- memory helpers ---------------------------------------------------------
# VmHWM is the kernel's peak resident set size for this process: the honest
# number for "RAM used", including allocations R's gc does not account for.
read_status_mb <- function(field) {
  status <- tryCatch(readLines("/proc/self/status", warn = FALSE),
                     error = function(e) character())
  line <- grep(paste0("^", field, ":"), status, value = TRUE)
  if (!length(line)) return(NA_real_)
  as.numeric(sub("[^0-9]*([0-9]+).*", "\\1", line[1])) / 1024   # kB -> MiB
}
peak_rss_mb    <- function() read_status_mb("VmHWM")
current_rss_mb <- function() read_status_mb("VmRSS")

# Resetting the high-water mark isolates the peak of the MuSiC call from the
# peak of loading the inputs. Silently ignored where the kernel disallows it.
reset_peak_rss <- function() {
  tryCatch({
    con <- file("/proc/self/clear_refs", "w")
    writeLines("5", con); close(con); TRUE
  }, error = function(e) FALSE)
}

# gc() column 6 is already MiB
gc_peak_mb <- function() sum(gc(full = TRUE)[, 6])

# ---- arguments --------------------------------------------------------------
jobs <- expand_repeats(reference_conditions())
job  <- select_task(jobs)

n_bulks <- job$test_n
rep_id  <- job$rep
SEED    <- job$seed
set.seed(SEED)

bulk_file <- test_bulk_file(n_bulks)
out_file  <- file.path(OUT_DIR, sprintf("music_test_n%09d_rep%d.txt", n_bulks, rep_id))

if (result_done(out_file)) quit(save = "no", status = 0)

# Whole-run measurement includes loading and preprocessing.
mon <- mem_monitor_start(out_file)

cat(sprintf("bulk: %s\nsc:   %s\nout:  %s\nrepeat: %d | seed: %d\n",
            bulk_file, SC_FILE, out_file, rep_id, SEED))
if (!file.exists(bulk_file)) stop("Bulk file not found: ", bulk_file)
if (!file.exists(SC_FILE))   stop("Reference not found: ", SC_FILE)

# ---- load -------------------------------------------------------------------
load_start <- Sys.time()

bulk_matrix <- as.matrix(bulk_expression(readRDS(bulk_file)))

single_cell <- readRDS(SC_FILE)
sce <- as.SingleCellExperiment(single_cell)
rm(single_cell); invisible(gc())

load_seconds <- as.numeric(difftime(Sys.time(), load_start, units = "secs"))

n_bulk_samples <- ncol(bulk_matrix)
n_genes_bulk   <- nrow(bulk_matrix)
n_cells        <- ncol(sce)
n_genes_sc     <- nrow(sce)
n_shared       <- length(intersect(rownames(bulk_matrix), rownames(sce)))
n_celltypes    <- length(unique(as.character(SummarizedExperiment::colData(sce)[[CELLTYPE_COLUMN]])))
n_patients     <- length(unique(as.character(SummarizedExperiment::colData(sce)[[PATIENT_COLUMN]])))

cat(sprintf("bulk: %d genes x %d samples | sc: %d genes x %d cells | shared: %d\n",
            n_genes_bulk, n_bulk_samples, n_genes_sc, n_cells, n_shared))

rss_after_load  <- current_rss_mb()
peak_after_load <- peak_rss_mb()
reset_ok <- reset_peak_rss()
invisible(gc(reset = TRUE, full = TRUE))

# ---- run MuSiC --------------------------------------------------------------
cat("running MuSiC\n"); flush(stdout())

started    <- Sys.time()
cpu_before <- proc.time()

status <- tryCatch({
  proportions <- MuSiC::music_prop(
    bulk.mtx = bulk_matrix,
    sc.sce   = sce,
    clusters = CELLTYPE_COLUMN,
    samples  = PATIENT_COLUMN
  )$Est.prop.weighted
  n_out <- if (is.null(dim(proportions))) NA_integer_ else nrow(proportions)
  rm(proportions)          # results are not exported
  sprintf("ok (%s rows estimated)", n_out)
}, error = function(e) paste0("error: ", conditionMessage(e)))

cpu_after       <- proc.time()
elapsed_seconds <- as.numeric(difftime(Sys.time(), started, units = "secs"))
user_seconds    <- unname((cpu_after - cpu_before)[["user.self"]])
system_seconds  <- unname((cpu_after - cpu_before)[["sys.self"]])
wall_cpu        <- unname((cpu_after - cpu_before)[["elapsed"]])

peak_music <- peak_rss_mb()

ram_samples <- mem_monitor_stop(mon)
phases <- list(total = phase_metrics(ram_samples, as.numeric(started), elapsed_seconds,
                                     vmhwm_mb = if (reset_ok) peak_music else NA_real_))
peak_total <- suppressWarnings(max(c(peak_after_load, peak_music), na.rm = TRUE))
gc_peak    <- gc_peak_mb()

cat("status:", status, "\n")

# ---- write measurements -----------------------------------------------------
lines <- c(
  "method: MuSiC",
  paste0("status: ", status),
  "units: time in milliseconds, memory in MiB (1 MiB = 1024 KiB, as sacct reports)",
  paste0("bulk_file: ", basename(bulk_file)),
  paste0("sc_file: ", basename(SC_FILE)),
  sprintf("repeat: %d", rep_id),
  sprintf("seed: %d", SEED),
  sprintf("n_bulk_samples: %d", n_bulk_samples),
  sprintf("n_genes_bulk: %d", n_genes_bulk),
  sprintf("n_genes_sc: %d", n_genes_sc),
  sprintf("n_genes_shared: %d", n_shared),
  sprintf("n_cells: %d", n_cells),
  sprintf("n_celltypes: %d", n_celltypes),
  sprintf("n_patients: %d", n_patients),
  "",
  sprintf("load_ms: %.3f", (load_seconds) * 1000),
  sprintf("elapsed_ms: %.3f", elapsed_seconds * 1000),
  sprintf("elapsed_seconds: %.3f", elapsed_seconds),
  sprintf("elapsed_minutes: %.3f", elapsed_seconds / 60),
  sprintf("user_cpu_ms: %.3f", (user_seconds) * 1000),
  sprintf("system_cpu_ms: %.3f", (system_seconds) * 1000),
  sprintf("wall_cpu_ms: %.3f", (wall_cpu) * 1000),
  "",
  sprintf("rss_after_load_mb: %.1f", rss_after_load),
  sprintf("peak_rss_after_load_mb: %.1f", peak_after_load),
  sprintf("peak_rss_music_mb: %.1f", peak_music),
  sprintf("peak_rss_total_mb: %.1f", peak_total),
  sprintf("gc_peak_mb: %.1f", gc_peak),
  paste0("peak_reset_supported: ", reset_ok),
  "",
  paste0("host: ", Sys.info()[["nodename"]]),
  paste0("slurm_job: ", Sys.getenv("SLURM_ARRAY_JOB_ID", "local")),
  paste0("slurm_task: ", Sys.getenv("SLURM_ARRAY_TASK_ID", "NA")),
  paste0("cpus: ", Sys.getenv("SLURM_CPUS_PER_TASK", "NA")),
  paste0("r_version: ", R.version.string),
  paste0("music_version: ", as.character(packageVersion("MuSiC"))),
  paste0("finished_at: ", format(Sys.time(), "%Y-%m-%d %H:%M:%S"))
)

lines <- c(lines, metric_lines("music", "test_size", NA, n_bulks, phases))

write_measurements(out_file, lines, phases, ram_samples)
cat("\n"); cat(lines, sep = "\n"); cat("\n")
cat("wrote ", out_file, "\n", sep = "")