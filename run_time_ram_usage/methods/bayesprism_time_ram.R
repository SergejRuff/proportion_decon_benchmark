#!/usr/bin/env Rscript
# =============================================================================
# bayesprism_time_ram.R
#
# Runs BayesPrism on one HIV test pseudobulk file using train_hiv.RDS as the
# single-cell reference, and writes ONLY the runtime and memory measurements.
# The posterior estimates are deliberately discarded.
#
# Every test size is run N_REPEATS times, each repeat with its own seed
# (see time_ram_config.R), so mean and sd can be reported.
#
#   Rscript bayesprism_time_ram.R <task_id>
#   Rscript bayesprism_time_ram.R list
# =============================================================================

rm(list = ls())

suppressPackageStartupMessages({
  library(BayesPrism)
  library(SingleCellExperiment)
  library(Seurat)
  library(Matrix)
})

source("time_ram_config.R")

# ---- settings ---------------------------------------------------------------
SC_FILE <- SC_TRAIN_FILE
OUT_DIR <- method_out_dir("bayesprism")

OUTLIER_CUT      <- 0.01
OUTLIER_FRACTION <- 0.1

N_CORES <- as.integer(Sys.getenv("SLURM_CPUS_PER_TASK", unset = "20"))
if (is.na(N_CORES) || N_CORES < 1L) N_CORES <- 20L

# ---- memory helpers ---------------------------------------------------------
# VmHWM is the kernel's peak resident set size: the honest number for
# "RAM used", including allocations R's gc does not account for.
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
    con <- file("/proc/self/clear_refs", "w")
    writeLines("5", con); close(con); TRUE
  }, error = function(e) FALSE)
}

# gc() column 6 is already MiB
gc_peak_mb <- function() sum(gc(full = TRUE)[, 6])

# ---- reference extraction ---------------------------------------------------
validate_and_extract_sc_data <- function(sc_object) {
  if (!inherits(sc_object, "SingleCellExperiment") && !inherits(sc_object, "Seurat"))
    stop("Single-cell reference must be SingleCellExperiment or Seurat object")
  if (inherits(sc_object, "SingleCellExperiment")) {
    list(expression = SingleCellExperiment::counts(sc_object),
         metadata   = as.data.frame(SummarizedExperiment::colData(sc_object)))
  } else {
    # input.type below is "count.matrix", so counts are used rather than the
    # normalised data layer.
    list(expression = sc_object[["RNA"]]$counts,
         metadata   = sc_object@meta.data)
  }
}

# ---- arguments --------------------------------------------------------------
jobs <- expand_repeats(reference_conditions())
job  <- select_task(jobs)

n_bulks <- job$test_n
rep_id  <- job$rep
SEED    <- job$seed
set.seed(SEED)

bulk_file <- test_bulk_file(n_bulks)
out_file  <- file.path(OUT_DIR, sprintf("bayesprism_test_n%09d_rep%d.txt", n_bulks, rep_id))

if (result_done(out_file)) quit(save = "no", status = 0)

# Whole-run measurement includes loading and preprocessing.
mon <- mem_monitor_start(out_file)

cat(sprintf("bulk:  %s\nsc:    %s\nout:   %s\ncores: %d\nrepeat: %d | seed: %d\n",
            bulk_file, SC_FILE, out_file, N_CORES, rep_id, SEED))
if (!file.exists(bulk_file)) stop("Bulk file not found: ", bulk_file)
if (!file.exists(SC_FILE))   stop("Reference not found: ", SC_FILE)

# ---- load + prepare (not part of the measured method time) ------------------
load_start <- Sys.time()

bulks <- as.matrix(bulk_expression(readRDS(bulk_file)))   # genes x samples

single_cell <- readRDS(SC_FILE)
extract_sc  <- validate_and_extract_sc_data(single_cell)
sc_exprs    <- extract_sc$expression            # genes x cells
meta        <- extract_sc$metadata
rm(single_cell); invisible(gc())

if (!CELLTYPE_COLUMN %in% colnames(meta))
  stop("metadata has no column '", CELLTYPE_COLUMN, "'")

common_genes <- intersect(rownames(bulks), rownames(sc_exprs))
if (length(common_genes) < 50)
  stop("only ", length(common_genes), " shared genes -- aborting")
bulks    <- bulks[common_genes, , drop = FALSE]
sc_exprs <- sc_exprs[common_genes, , drop = FALSE]

ct_col <- as.character(meta[[CELLTYPE_COLUMN]])
names(ct_col) <- colnames(sc_exprs)

# BayesPrism wants cells as rows and genes as columns
sc_exprs <- t(as.matrix(sc_exprs))
mixture  <- t(bulks)

n_bulk_samples <- nrow(mixture)
n_genes        <- ncol(mixture)
n_cells        <- nrow(sc_exprs)
n_celltypes    <- length(unique(ct_col))

rm(bulks, meta, extract_sc); invisible(gc())

load_seconds <- as.numeric(difftime(Sys.time(), load_start, units = "secs"))

cat(sprintf("mixture: %d samples x %d genes | reference: %d cells x %d genes, %d cell types\n",
            n_bulk_samples, n_genes, n_cells, ncol(sc_exprs), n_celltypes))

rss_after_load  <- current_rss_mb()
peak_after_load <- peak_rss_mb()
reset_ok <- reset_peak_rss()
invisible(gc(reset = TRUE, full = TRUE))

# ---- run BayesPrism ---------------------------------------------------------
cat("running BayesPrism\n"); flush(stdout())

started    <- Sys.time()
cpu_before <- proc.time()
prism_seconds <- run_seconds <- NA_real_

status <- tryCatch({
  t0 <- Sys.time()
  myPrism <- new.prism(
    reference        = sc_exprs,
    mixture          = mixture,
    input.type       = "count.matrix",
    cell.type.labels = ct_col,
    cell.state.labels = ct_col,
    key              = NULL,
    outlier.cut      = OUTLIER_CUT,
    outlier.fraction = OUTLIER_FRACTION
  )
  prism_seconds <<- as.numeric(difftime(Sys.time(), t0, units = "secs"))

  t1 <- Sys.time()
  bp_res <- run.prism(prism = myPrism, n.cores = N_CORES,
                      gibbs.control = list(seed = SEED))
  run_seconds <<- as.numeric(difftime(Sys.time(), t1, units = "secs"))

  rm(bp_res, myPrism)          # results are not exported
  "ok"
}, error = function(e) paste0("error: ", conditionMessage(e)))

cpu_after       <- proc.time()
elapsed_seconds <- as.numeric(difftime(Sys.time(), started, units = "secs"))
user_seconds    <- unname((cpu_after - cpu_before)[["user.self"]])
system_seconds  <- unname((cpu_after - cpu_before)[["sys.self"]])
child_user      <- unname((cpu_after - cpu_before)[["user.child"]])
child_system    <- unname((cpu_after - cpu_before)[["sys.child"]])

peak_bp    <- peak_rss_mb()

ram_samples <- mem_monitor_stop(mon)
phases <- list(total = phase_metrics(ram_samples, as.numeric(started), elapsed_seconds,
                                     vmhwm_mb = if (reset_ok) peak_bp else NA_real_))
peak_total <- suppressWarnings(max(c(peak_after_load, peak_bp), na.rm = TRUE))
gc_peak    <- gc_peak_mb()

cat("status:", status, "\n")

# ---- write measurements -----------------------------------------------------
lines <- c(
  "method: BayesPrism",
  paste0("status: ", status),
  "units: time in milliseconds, memory in MiB (1 MiB = 1024 KiB, as sacct reports)",
  paste0("bulk_file: ", basename(bulk_file)),
  paste0("sc_file: ", basename(SC_FILE)),
  sprintf("repeat: %d", rep_id),
  sprintf("seed: %d", SEED),
  sprintf("n_cores: %d", N_CORES),
  sprintf("outlier_cut: %s", OUTLIER_CUT),
  sprintf("outlier_fraction: %s", OUTLIER_FRACTION),
  sprintf("n_bulk_samples: %d", n_bulk_samples),
  sprintf("n_genes_shared: %d", n_genes),
  sprintf("n_cells: %d", n_cells),
  sprintf("n_celltypes: %d", n_celltypes),
  "",
  sprintf("load_ms: %.3f", (load_seconds) * 1000),
  sprintf("new_prism_ms: %.3f", (prism_seconds) * 1000),
  sprintf("run_prism_ms: %.3f", (run_seconds) * 1000),
  sprintf("elapsed_ms: %.3f", elapsed_seconds * 1000),
  sprintf("elapsed_seconds: %.3f", elapsed_seconds),
  sprintf("elapsed_minutes: %.3f", elapsed_seconds / 60),
  sprintf("user_cpu_ms: %.3f", (user_seconds) * 1000),
  sprintf("system_cpu_ms: %.3f", (system_seconds) * 1000),
  sprintf("child_user_cpu_ms: %.3f", (child_user) * 1000),
  sprintf("child_system_cpu_ms: %.3f", (child_system) * 1000),
  "",
  sprintf("rss_after_load_mb: %.1f", rss_after_load),
  sprintf("peak_rss_after_load_mb: %.1f", peak_after_load),
  sprintf("peak_rss_bayesprism_mb: %.1f", peak_bp),
  sprintf("peak_rss_total_mb: %.1f", peak_total),
  sprintf("gc_peak_mb: %.1f", gc_peak),
  paste0("peak_reset_supported: ", reset_ok),
  "note: peak_rss covers this process only; run.prism forks workers whose",
  "      resident memory is not included in VmHWM",
  "",
  paste0("host: ", Sys.info()[["nodename"]]),
  paste0("slurm_job: ", Sys.getenv("SLURM_ARRAY_JOB_ID", "local")),
  paste0("slurm_task: ", Sys.getenv("SLURM_ARRAY_TASK_ID", "NA")),
  paste0("cpus: ", Sys.getenv("SLURM_CPUS_PER_TASK", "NA")),
  paste0("r_version: ", R.version.string),
  paste0("bayesprism_version: ", as.character(packageVersion("BayesPrism"))),
  paste0("finished_at: ", format(Sys.time(), "%Y-%m-%d %H:%M:%S"))
)

lines <- c(lines, metric_lines("bayesprism", "test_size", NA, n_bulks, phases))

write_measurements(out_file, lines, phases, ram_samples)
cat("\n"); cat(lines, sep = "\n"); cat("\n")
cat("wrote ", out_file, "\n", sep = "")