#!/usr/bin/env Rscript
# =============================================================================
# mead_time_ram.R
#
# Runs MEAD on one HIV test pseudobulk file using train_hiv.RDS as the
# single-cell reference, and writes ONLY the runtime and memory measurements.
# The estimated proportions and CIs are deliberately discarded.
#
# 95% CI only.
#
# Every test size is run N_REPEATS times, each repeat with its own seed
# (see time_ram_config.R), so mean and sd can be reported.
#
#   Rscript mead_time_ram.R <task_id>
#   Rscript mead_time_ram.R list
# =============================================================================

rm(list = ls())

suppressPackageStartupMessages({
  library(MEAD)
  library(SingleCellExperiment)
  library(Seurat)
  library(Matrix)
})

source("time_ram_config.R")

# ---- settings ---------------------------------------------------------------
SC_FILE <- SC_TRAIN_FILE
OUT_DIR <- method_out_dir("mead")

CI_LEVEL        <- 0.95
N_PSEUDO        <- 3L     # bootstrap cells used to fill each short reference group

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

# ---- helpers carried over from the reference implementation -----------------
# collapse make.unique'd duplicate gene symbols (A1CF, A1CF.1, ...) into one row
collapse_dupe_genes <- function(m) {
  m    <- as.matrix(m)
  base <- sub("\\.[0-9]+$", "", rownames(m))
  if (!anyDuplicated(base)) { rownames(m) <- base; return(m) }
  message("  averaging ", nrow(m) - length(unique(base)),
          " duplicate gene rows -> ", length(unique(base)), " unique symbols")
  agg <- rowsum(m, group = base, na.rm = TRUE)
  agg / as.vector(table(base)[rownames(agg)])
}

# MEAD needs a complete cell_type x individual design with >= 2 cells per group.
complete_design_by_bootstrap <- function(sce, n_pseudo = 3L, seed = 0) {
  ind <- as.character(colData(sce)$individual)
  ct  <- as.character(colData(sce)$cell_type)
  tab <- table(cell_type = ct, individual = ind)

  set.seed(seed); adds <- list(); gi <- 0L
  for (k in rownames(tab)) for (i in colnames(tab)) {
    have <- tab[k, i]; if (have >= n_pseudo) next
    need <- n_pseudo - have
    pool <- which(ct == k & ind != i)
    if (length(pool) == 0L) {
      warning("  cannot complete (", k, " x ", i, "): no '", k, "' cells elsewhere"); next
    }
    pick <- pool[sample.int(length(pool), need, replace = TRUE)]
    a <- sce[, pick]
    colData(a)$individual <- i
    colData(a)$cell_type  <- k
    colnames(a) <- sprintf("pseudo_%s_%s_%02d", i, k, gi + seq_len(need)); gi <- gi + need
    adds[[length(adds) + 1L]] <- a
  }
  if (length(adds)) sce <- do.call(cbind, c(list(sce), adds))

  tab2 <- table(cell_type = as.character(colData(sce)$cell_type),
                individual = as.character(colData(sce)$individual))
  if (any(tab2 < 2L)) stop("design still incomplete after bootstrap (a group has <2 cells).")
  message("  added ", gi, " pseudo-cell(s); design complete: ",
          ncol(tab2), " individuals x ", nrow(tab2), " cell types")
  list(sce = sce, n_added = gi)
}

# MEAD returns a plain list in the vignette but an S4 object on some builds.
unwrap <- function(x) {
  if (isS4(x)) {
    sn <- methods::slotNames(x)
    return(setNames(lapply(sn, function(s) methods::slot(x, s)), sn))
  }
  as.list(x)
}

# ---- arguments --------------------------------------------------------------
jobs <- expand_repeats(reference_conditions())
job  <- select_task(jobs)

n_bulks <- job$test_n
rep_id  <- job$rep
SEED    <- job$seed
set.seed(SEED)

bulk_file <- test_bulk_file(n_bulks)
out_file  <- file.path(OUT_DIR, sprintf("mead_test_n%09d_rep%d.txt", n_bulks, rep_id))

if (result_done(out_file)) quit(save = "no", status = 0)

# Whole-run measurement includes loading and preprocessing.
mon <- mem_monitor_start(out_file)

cat(sprintf("bulk: %s\nsc:   %s\nout:  %s\nrepeat: %d | seed: %d\n",
            bulk_file, SC_FILE, out_file, rep_id, SEED))
if (!file.exists(bulk_file)) stop("Bulk file not found: ", bulk_file)
if (!file.exists(SC_FILE))   stop("Reference not found: ", SC_FILE)

# ---- load + prepare (not part of the measured method time) ------------------
load_start <- Sys.time()

expr <- collapse_dupe_genes(bulk_expression(readRDS(bulk_file)))

single_cell <- readRDS(SC_FILE)
single_cell$individual <- as.character(single_cell[[PATIENT_COLUMN]][, 1])
sce <- as.SingleCellExperiment(single_cell)
rm(single_cell); invisible(gc())

# MEAD assumes non-negative counts: drop non-finite gene rows
ok <- is.finite(rowSums(expr))
if (!all(ok)) {
  message("  dropping ", sum(!ok), " non-finite gene rows")
  expr <- expr[ok, , drop = FALSE]
}

common_genes <- intersect(rownames(expr), rownames(sce))
if (length(common_genes) < 50)
  stop("only ", length(common_genes), " shared genes -- aborting")
expr <- expr[common_genes, , drop = FALSE]
sce  <- sce[common_genes, ]

colData(sce)$cell_type  <- as.character(colData(sce)[[CELLTYPE_COLUMN]])
colData(sce)$individual <- as.character(colData(sce)$individual)
reducedDims(sce) <- list(); altExps(sce) <- list()

prep_start <- Sys.time()
completed      <- complete_design_by_bootstrap(sce, n_pseudo = N_PSEUDO, seed = SEED)
sce            <- completed$sce
n_pseudo_added <- completed$n_added
rm(completed)
design_seconds <- as.numeric(difftime(Sys.time(), prep_start, units = "secs"))

load_seconds <- as.numeric(difftime(Sys.time(), load_start, units = "secs"))

n_bulk_samples <- ncol(expr)
n_genes        <- nrow(expr)
n_cells        <- ncol(sce)
n_celltypes    <- length(unique(colData(sce)$cell_type))
n_individuals  <- length(unique(colData(sce)$individual))

cat(sprintf("bulk: %d genes x %d samples | ref: %d cells, %d cell types, %d individuals\n",
            n_genes, n_bulk_samples, n_cells, n_celltypes, n_individuals))

rss_after_load  <- current_rss_mb()
peak_after_load <- peak_rss_mb()
reset_ok <- reset_peak_rss()
invisible(gc(reset = TRUE, full = TRUE))
set.seed(SEED)

# ---- run MEAD ---------------------------------------------------------------
cat("running MEAD\n"); flush(stdout())

started    <- Sys.time()
cpu_before <- proc.time()
r01_seconds <- mead_seconds <- ci_seconds <- NA_real_

status <- tryCatch({
  t0 <- Sys.time()
  R01 <- get_R01(expr, alpha = 0.1)
  r01_seconds <<- as.numeric(difftime(Sys.time(), t0, units = "secs"))

  t1 <- Sys.time()
  fit <- MEAD(expr, sce, R01 = R01)
  mead_seconds <<- as.numeric(difftime(Sys.time(), t1, units = "secs"))

  F <- unwrap(fit)
  if (is.null(F$p_hat))
    stop("MEAD output has no 'p_hat' field; available: ", paste(names(F), collapse = ", "))

  t2 <- Sys.time()
  ci95 <- tryCatch(unwrap(get_ci(fit)), error = function(e) NULL)
  ci_seconds <<- as.numeric(difftime(Sys.time(), t2, units = "secs"))

  n_out <- ncol(as.matrix(F$p_hat))
  rm(fit, R01, F, ci95)          # results are not exported
  sprintf("ok (%s samples estimated)", n_out)
}, error = function(e) paste0("error: ", conditionMessage(e)))

cpu_after       <- proc.time()
elapsed_seconds <- as.numeric(difftime(Sys.time(), started, units = "secs"))
user_seconds    <- unname((cpu_after - cpu_before)[["user.self"]])
system_seconds  <- unname((cpu_after - cpu_before)[["sys.self"]])
wall_cpu        <- unname((cpu_after - cpu_before)[["elapsed"]])

peak_mead  <- peak_rss_mb()

ram_samples <- mem_monitor_stop(mon)
phases <- list(total = phase_metrics(ram_samples, as.numeric(started), elapsed_seconds,
                                     vmhwm_mb = if (reset_ok) peak_mead else NA_real_))
peak_total <- suppressWarnings(max(c(peak_after_load, peak_mead), na.rm = TRUE))
gc_peak    <- gc_peak_mb()

cat("status:", status, "\n")

# ---- write measurements -----------------------------------------------------
lines <- c(
  "method: MEAD",
  paste0("status: ", status),
  "units: time in milliseconds, memory in MiB (1 MiB = 1024 KiB, as sacct reports)",
  paste0("bulk_file: ", basename(bulk_file)),
  paste0("sc_file: ", basename(SC_FILE)),
  sprintf("ci_level: %.2f", CI_LEVEL),
  sprintf("repeat: %d", rep_id),
  sprintf("seed: %d", SEED),
  sprintf("n_bulk_samples: %d", n_bulk_samples),
  sprintf("n_genes_shared: %d", n_genes),
  sprintf("n_cells: %d", n_cells),
  sprintf("n_celltypes: %d", n_celltypes),
  sprintf("n_individuals: %d", n_individuals),
  sprintf("n_pseudo_cells_added: %s", n_pseudo_added),
  "",
  sprintf("load_ms: %.3f", (load_seconds) * 1000),
  sprintf("design_completion_ms: %.3f", (design_seconds) * 1000),
  sprintf("get_R01_ms: %.3f", (r01_seconds) * 1000),
  sprintf("mead_ms: %.3f", (mead_seconds) * 1000),
  sprintf("get_ci_ms: %.3f", (ci_seconds) * 1000),
  sprintf("elapsed_ms: %.3f", elapsed_seconds * 1000),
  sprintf("elapsed_seconds: %.3f", elapsed_seconds),
  sprintf("elapsed_minutes: %.3f", elapsed_seconds / 60),
  sprintf("user_cpu_ms: %.3f", (user_seconds) * 1000),
  sprintf("system_cpu_ms: %.3f", (system_seconds) * 1000),
  sprintf("wall_cpu_ms: %.3f", (wall_cpu) * 1000),
  "",
  sprintf("rss_after_load_mb: %.1f", rss_after_load),
  sprintf("peak_rss_after_load_mb: %.1f", peak_after_load),
  sprintf("peak_rss_mead_mb: %.1f", peak_mead),
  sprintf("peak_rss_total_mb: %.1f", peak_total),
  sprintf("gc_peak_mb: %.1f", gc_peak),
  paste0("peak_reset_supported: ", reset_ok),
  "",
  paste0("host: ", Sys.info()[["nodename"]]),
  paste0("slurm_job: ", Sys.getenv("SLURM_ARRAY_JOB_ID", "local")),
  paste0("slurm_task: ", Sys.getenv("SLURM_ARRAY_TASK_ID", "NA")),
  paste0("cpus: ", Sys.getenv("SLURM_CPUS_PER_TASK", "NA")),
  paste0("r_version: ", R.version.string),
  paste0("mead_version: ", as.character(packageVersion("MEAD"))),
  paste0("finished_at: ", format(Sys.time(), "%Y-%m-%d %H:%M:%S"))
)

lines <- c(lines, metric_lines("mead", "test_size", NA, n_bulks, phases))

write_measurements(out_file, lines, phases, ram_samples)
cat("\n"); cat(lines, sep = "\n"); cat("\n")
cat("wrote ", out_file, "\n", sep = "")