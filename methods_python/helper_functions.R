library(MuSiC)
library(SingleCellExperiment)
library(data.table)
library(Matrix)

if(.Platform$OS.type == "unix"){
  os_prefix <- "/home/ag_bioinf/"
}else{
  os_prefix <- "G:/tiergenomik/AG_bioinf/"
}


# Source helper functions
quasar <- list.files(paste0(os_prefix,"research/Ruff_Sergej/13_QUASAR/analysis/code/quasar/quasar_workflow/R"), full.names = TRUE)
lapply(quasar, source)

ensure_dir <- function(path) {
  if (!dir.exists(path)) {
    dir.create(path, recursive = TRUE)
    message("Folder created: ", path)
  } else {
    message("Folder already exists: ", path)
  }
}




# Optional zero-based array selection; callers without a task keep all files.
bulk_task_indices <- function(bulk_files, task_id = NULL) {
  if (is.null(task_id)) return(seq_along(bulk_files))
  if (length(task_id) != 1L || !is.numeric(task_id) || is.na(task_id) ||
      !is.finite(task_id) || task_id != floor(task_id) ||
      task_id < 0L || task_id >= length(bulk_files)) {
    stop("Array index must be between 0 and ", length(bulk_files) - 1L)
  }
  task_id + 1L
}

run_music_bulk <- function(single_cell_path,
                           bulk_dir,
                           output_dir,
                           celltype_column,
                           patient_column,
                           base_name = "bulk_result",
                           overwrite = FALSE,
                           task_id = NULL) {


  if (!dir.exists(output_dir)) {
    dir.create(output_dir, recursive = TRUE)
  }


  task_tag <- if (is.null(task_id)) "" else paste0("_task", task_id)
  log_file <- file.path(output_dir, paste0("pseudobulk_results_log", task_tag, ".txt"))
  log_lines <- character()


  single_cell <- readRDS(single_cell_path)


  run_music <- function(bulk_matrix, single_cell, celltype_column, patient_column) {
    MuSiC::music_prop(
      bulk.mtx = bulk_matrix,
      sc.sce = as.SingleCellExperiment(single_cell),
      clusters = celltype_column,
      samples = patient_column
    )$Est.prop.weighted
  }


  bulk_files <- list.files(bulk_dir, pattern = "\\.rds$", full.names = TRUE)
  bulk_numbers <- as.numeric(gsub("\\D", "", basename(bulk_files)))  # Extract numbers
  bulk_files <- bulk_files[order(bulk_numbers)]                       # Sort numerically


  for (i in bulk_task_indices(bulk_files, task_id)) {
    bulk_file <- bulk_files[i]
    result_name <- paste0(base_name, "_", i, "_music_result.rds")
    output_file <- file.path(output_dir, result_name)
    if (file.exists(output_file) && !isTRUE(overwrite)) {
      message("Skipping ", basename(bulk_file), ": output already exists")
      next
    }
    message("Processing: ", bulk_file)

    bulk_matrix <- readRDS(bulk_file)
    #bulk_matrix <- bulk_matrix$bulk_expression_profiles_sum
    bulk_matrix <- bulk_matrix$bulk_expression_profiles


    result <- run_music(bulk_matrix, single_cell, celltype_column, patient_column)


    saveRDS(result, output_file)


    log_msg <- paste0("Saving ", basename(bulk_file), " ----> ", result_name)
    message(log_msg)
    log_lines <- c(log_lines, log_msg)
  }


  if (isTRUE(overwrite) || !file.exists(log_file)) writeLines(log_lines, log_file)
  message("[INFO] Log of saved pseudobulk results written to: ", log_file)
  message("All files processed and saved to: ", output_dir)
}


validate_and_extract_sc_data <- function(sc_object) {
  if (!inherits(sc_object, "SingleCellExperiment") && !inherits(sc_object, "Seurat")) {
    stop("Single-cell reference must be SingleCellExperiment or Seurat object")
  }

  if (inherits(sc_object, "SingleCellExperiment")) {
    list(
      expression = SingleCellExperiment::counts(sc_object),
      metadata = SummarizedExperiment::colData(sc_object)
    )
  } else {
    list(
      expression = sc_object[["RNA"]]$data,
      metadata = sc_object@meta.data
    )
  }
}

prepare_bayesprism_reference <- function(sccounts,
                                         celltype   = NULL,
                                         gene.group = c("Rb", "Mrp", "MALAT1",
                                                        "other_Rb", "chrM",
                                                        "chrX", "chrY"),
                                         exp.cells  = 5,
                                         verbose    = TRUE) {
 
  # Validate and extract single-cell reference
  extract_sc <- validate_and_extract_sc_data(sccounts)
  sc_exprs <- extract_sc$expression
  meta     <- extract_sc$metadata
 
  sc_exprs <- as.matrix(sc_exprs)          # genes x cells
 
  # Cell type mapping
  ct_col <- meta[[celltype]]
  if (is.null(ct_col)) {
    stop("Cell type column not found in metadata: ", celltype)
  }
  ct_col <- as.character(ct_col)
  names(ct_col) <- colnames(sc_exprs)
 
  # BayesPrism: cells as rows, genes as columns
  sc_exprs <- t(sc_exprs)                  # cells x genes
 
  if (verbose) {
    message("[BayesPrism] Reference before cleanup: ",
            nrow(sc_exprs), " cells x ", ncol(sc_exprs), " genes")
  }
 
  # ---- cleanup.genes -------------------------------------------------------
  # Removes ribosomal, mitochondrial, MALAT1 and sex-chromosome transcripts,
  # and genes expressed in fewer than `exp.cells` cells.
  # select.gene.type() is deliberately omitted here: the reference has already
  # been restricted to protein-coding genes.
  sc_exprs <- cleanup.genes(input      = sc_exprs,
                            input.type = "count.matrix",
                            species    = "hs",
                            gene.group = gene.group,
                            exp.cells  = exp.cells)
 
  if (verbose) {
    message("[BayesPrism] Reference after cleanup.genes(exp.cells = ",
            exp.cells, "): ", nrow(sc_exprs), " cells x ", ncol(sc_exprs), " genes")
    chk <- colnames(sc_exprs)
    message("[BayesPrism]   remaining MT-: ",        sum(grepl("^MT-|^mt-", chk)),
            " | RPL/RPS: ",                          sum(grepl("^RPL[0-9]|^RPS[0-9]", chk)),
            " | MRPL/MRPS: ",                        sum(grepl("^MRPL[0-9]|^MRPS[0-9]", chk)),
            " | MALAT1: ",                           "MALAT1" %in% chk)
  }
 
  if (ncol(sc_exprs) == 0) {
    stop("cleanup.genes() removed all genes from the reference.")
  }
 
  # cleanup.genes only drops columns, so the cell order is unchanged
  stopifnot(identical(rownames(sc_exprs), names(ct_col)))
 
  invisible(gc())
 
  list(reference = sc_exprs, labels = ct_col)
}
 
# ============================================================================ #
# Fit one bulk matrix                                                          #
# ============================================================================ #
fit_bulks_bayesPrism <- function(bulks,
                                 sccounts   = NULL,
                                 celltype   = NULL,
                                 prepared   = NULL,
                                 n.cores    = 20,
                                 gene.group = c("Rb", "Mrp", "MALAT1",
                                                "other_Rb", "chrM",
                                                "chrX", "chrY"),
                                 exp.cells  = 5,
                                 verbose    = TRUE) {
 
  # Reuse a prepared reference if given, otherwise build it from sccounts
  if (is.null(prepared)) {
    if (is.null(sccounts)) {
      stop("Either `sccounts` or `prepared` must be supplied.")
    }
    prepared <- prepare_bayesprism_reference(sccounts   = sccounts,
                                             celltype   = celltype,
                                             gene.group = gene.group,
                                             exp.cells  = exp.cells,
                                             verbose    = verbose)
  }
 
  sc_exprs <- prepared$reference          # cells x genes
  ct_col   <- prepared$labels
 
  bulks <- as.matrix(bulks)               # genes x samples
  mixture <- t(bulks)                     # samples x genes
 
  # ---- align reference and mixture on shared genes -------------------------
  shared_genes <- intersect(colnames(sc_exprs), colnames(mixture))
 
  if (verbose) {
    message("[BayesPrism] Shared genes reference/mixture: ", length(shared_genes),
            " (reference ", ncol(sc_exprs), ", mixture ", ncol(mixture), ")")
  }
 
  if (length(shared_genes) == 0) {
    stop("No shared genes between the cleaned reference and the mixture. ",
         "Check that both use the same gene identifiers.")
  }
 
  sc_ref  <- sc_exprs[, shared_genes, drop = FALSE]
  mixture <- mixture[, shared_genes, drop = FALSE]
 
  myPrism <- new.prism(
    reference        = sc_ref,
    mixture          = mixture,
    input.type       = "count.matrix",
    cell.type.labels = ct_col,
    cell.state.labels = ct_col,
    key              = NULL,
    outlier.cut      = 0.01,
    outlier.fraction = 0.1
  )
 
  bp.res <- run.prism(prism = myPrism, n.cores = n.cores)
 
  return(bp.res)
}
 
# ============================================================================ #
# Loop over bulk files                                                         #
# ============================================================================ #
run_bayesprism_bulk <- function(single_cell_path,
                                bulk_dir,
                                output_dir,
                                base_name        = "bulk_result",
                                celltype         = NULL,
                                select_gene_file = NULL,
                                n.cores          = 20,
                                gene.group       = c("Rb", "Mrp", "MALAT1",
                                                     "other_Rb", "chrM",
                                                     "chrX", "chrY"),
                                exp.cells        = 5,
                                save_fractions   = TRUE,
                                overwrite        = FALSE,
                                task_id          = NULL) {
 
  if (!dir.exists(output_dir)) dir.create(output_dir, recursive = TRUE)
 
  task_tag <- if (is.null(task_id)) "" else paste0("_task", task_id)
  log_file <- file.path(output_dir, paste0("bayesprism_results_log", task_tag, ".txt"))
  log_lines <- character()
 
  # Load reference like in Quasar
  ref <- readRDS(single_cell_path)
 
  if (!is.null(select_gene_file)) {
    message("[INFO] Loading selected genes from: ", select_gene_file)
    select_genes <- readRDS(select_gene_file)
    genes_vec <- select_genes$genes
    message("[INFO] Using ", length(genes_vec), " selected genes for BayesPrism run.")
    ref <- ref[genes_vec, ]
  }
 
  if ("Seurat" %in% class(ref)) {
    # Seurat v4 objects only: v5 assays have no @counts slot, so this is a no-op there
    try({
      if (inherits(ref@assays$RNA, "Assay") && !is.matrix(ref@assays$RNA@counts)) {
        message("[INFO] Converting ref@assays$RNA@counts to matrix...")
        ref@assays$RNA@counts <- as.matrix(ref@assays$RNA@counts)
      }
    }, silent = TRUE)
  }
 
  # ---- clean the reference ONCE, not per bulk file -------------------------
  message("[INFO] Preparing BayesPrism reference (cleanup.genes, exp.cells = ",
          exp.cells, ") ...")
  prepared <- prepare_bayesprism_reference(sccounts   = ref,
                                           celltype   = celltype,
                                           gene.group = gene.group,
                                           exp.cells  = exp.cells,
                                           verbose    = TRUE)
 
  log_lines <- c(log_lines,
                 paste0("Reference after cleanup.genes(exp.cells=", exp.cells, "): ",
                        nrow(prepared$reference), " cells x ",
                        ncol(prepared$reference), " genes"))
 
  genes_file <- file.path(output_dir, paste0("bayesprism_reference_genes_used", task_tag, ".csv"))
  if (isTRUE(overwrite) || !file.exists(genes_file)) {
    write.csv(data.frame(gene = colnames(prepared$reference)),
              file = genes_file, row.names = FALSE)
  }
 
  rm(ref); invisible(gc())
 
  # Get bulk files
  bulk_files   <- list.files(bulk_dir, pattern = "\\.rds$", full.names = TRUE)
  bulk_numbers <- as.numeric(gsub("\\D", "", basename(bulk_files)))
  bulk_files   <- bulk_files[order(bulk_numbers)]
  bulk_numbers <- bulk_numbers[order(bulk_numbers)]
 
  for (i in bulk_task_indices(bulk_files, task_id)) {
    bulk_file <- bulk_files[i]
    run_num   <- bulk_numbers[i]
    result_name <- paste0(base_name, "_", run_num, "_bayesprism_result.rds")
    if (file.exists(file.path(output_dir, result_name)) && !isTRUE(overwrite)) {
      message("Skipping ", basename(bulk_file), ": output already exists")
      next
    }
    message("[BayesPrism] Processing: ", bulk_file)
 
    test_mat <- readRDS(bulk_file)
 
    if (!is.null(select_gene_file)) {
      bulk_e <- test_mat$bulk_expression_profiles[genes_vec, , drop = FALSE]
 
      # Guard against zero matches
      if (nrow(bulk_e) == 0) {
        warn_msg <- paste0("[WARN] No matching genes found in bulk file ",
                           basename(bulk_file), " - skipping.")
        warning(warn_msg)
        log_lines <- c(log_lines, warn_msg)
        next
      }
    } else {
      bulk_e <- test_mat$bulk_expression_profiles
    }
 
    bulk_e <- as.matrix(bulk_e)  # Only now convert to matrix
 
    bp_res <- fit_bulks_bayesPrism(bulks    = bulk_e,
                                   prepared = prepared,
                                   celltype = celltype,
                                   n.cores  = n.cores,
                                   verbose  = TRUE)
 
    saveRDS(bp_res, file.path(output_dir, result_name))
    log_lines <- c(log_lines,
                   paste0("Saving ", basename(bulk_file), " ----> ", result_name))
 
    if (save_fractions) {
      preds <- get.fraction(bp            = bp_res,
                            which.theta   = "final",
                            state.or.type = "type")
 
      pred_name <- paste0(base_name, "_", run_num, "_bayesprism_fractions.rds")
      pred_file <- file.path(output_dir, pred_name)
      if (isTRUE(overwrite) || !file.exists(pred_file)) saveRDS(preds, pred_file)
      csv_file <- file.path(output_dir,
                            paste0(base_name, "_", run_num, "_bayesprism_fractions.csv"))
      if (isTRUE(overwrite) || !file.exists(csv_file)) {
        write.csv(as.data.frame(preds), csv_file)
      }
 
      log_lines <- c(log_lines,
                     paste0("Saving ", basename(bulk_file), " ----> ", pred_name))
    }
 
    rm(bp_res, test_mat, bulk_e); invisible(gc())
  }
 
  if (isTRUE(overwrite) || !file.exists(log_file)) writeLines(log_lines, log_file)
  message("[INFO] Log written to: ", log_file)
  message("[DONE] BayesPrism run complete: ", output_dir)
}

# fit_bulks_bayesPrism <- function(bulks, sccounts, celltype = NULL) {
#   # Validate and extract single-cell reference
#   extract_sc <- validate_and_extract_sc_data(sccounts)
#   sc_exprs <- extract_sc$expression
#   meta <- extract_sc$metadata

#   sc_exprs <- as.matrix(sc_exprs)
#   bulks    <- as.matrix(bulks)

#   # Cell type mapping
#   ct_col <- meta[[celltype]]
#   names(ct_col) <- colnames(sc_exprs)

#   # BayesPrism: cells as rows, genes as columns
#   sc_exprs <- t(sc_exprs)

#   myPrism <- new.prism(
#     reference = sc_exprs,
#     mixture = t(bulks),
#     input.type = "count.matrix",
#     cell.type.labels = ct_col,
#     cell.state.labels = ct_col,
#     key = NULL,
#     outlier.cut = 0.01,
#     outlier.fraction = 0.1
#   )

#   bp.res <- run.prism(prism = myPrism, n.cores = 20)
#   return(bp.res)
# }


# run_bayesprism_bulk <- function(single_cell_path,
#                                 bulk_dir,
#                                 output_dir,
#                                 base_name = "bulk_result",
#                                 celltype = NULL,
#                                 select_gene_file = NULL) {
#   if (!dir.exists(output_dir)) dir.create(output_dir, recursive = TRUE)

#   log_file  <- file.path(output_dir, "bayesprism_results_log.txt")
#   log_lines <- character()

#   # Load reference like in Quasar
#   ref <- readRDS(single_cell_path)

#   if (!is.null(select_gene_file)) {
#     message("[INFO] Loading selected genes from: ", select_gene_file)
#     select_genes <- readRDS(select_gene_file)
#     genes_vec <- select_genes$genes
#     message("[INFO] Using ", length(genes_vec), " selected genes for BayesPrism run.")
#     ref <- ref[genes_vec, ]
#   }

#   if ("Seurat" %in% class(ref)) {
#     if (!is.matrix(ref@assays$RNA@counts)) {
#       message("[INFO] Converting ref@assays$RNA@counts to matrix...")
#       ref@assays$RNA@counts <- as.matrix(ref@assays$RNA@counts)
#     }
#   }

#   # Get bulk files
#   bulk_files   <- list.files(bulk_dir, pattern = "\\.rds$", full.names = TRUE)
#   bulk_numbers <- as.numeric(gsub("\\D", "", basename(bulk_files)))
#   bulk_files   <- bulk_files[order(bulk_numbers)]
#   bulk_numbers <- bulk_numbers[order(bulk_numbers)]

#   for (i in seq_along(bulk_files)) {
#     bulk_file <- bulk_files[i]
#     run_num   <- bulk_numbers[i]
#     message("[BayesPrism] Processing: ", bulk_file)

#     test_mat <- readRDS(bulk_file)

#     if (!is.null(select_gene_file)) {
#       bulk_e <- test_mat$bulk_expression_profiles[genes_vec, , drop = FALSE]

#       # Guard against zero matches
#       if (nrow(bulk_e) == 0) {
#         warn_msg <- paste0("[WARN] No matching genes found in bulk file ", basename(bulk_file), " — skipping.")
#         warning(warn_msg)
#         log_lines <- c(log_lines, warn_msg)
#         next
#       }
#     } else {
#       bulk_e <- test_mat$bulk_expression_profiles
#     }

#     bulk_e <- as.matrix(bulk_e)  # Only now convert to matrix

#     bp_res <- fit_bulks_bayesPrism(bulk_e, ref, celltype)

#     result_name <- paste0(base_name, "_", run_num, "_bayesprism_result.rds")
#     saveRDS(bp_res, file.path(output_dir, result_name))
#     log_lines <- c(log_lines, paste0("Saving ", basename(bulk_file), " ----> ", result_name))
#   }

#   writeLines(log_lines, log_file)
#   message("[INFO] Log written to: ", log_file)
#   message("[DONE] BayesPrism run complete: ", output_dir)
# }

run_quasar_scenario <- function(ref_path,
                                bulk_dir,
                                select_gene_file,
                                output_dir,
                                base_name,
                                ct_name,
                                patient_id_column,
                                n_bulk_samples,
                                cells_per_bulk,
                                b_iter,
                                bootstrap,
                                stratified,
                                scenario_name,
                                seed,
                                adjust_ref=TRUE,
                                overwrite=FALSE) {

  ref <- readRDS(ref_path)
  # select_genes <- readRDS(select_gene_file)
  # ref <- ref[select_genes$genes, ]

  if ("Seurat" %in% class(ref)) {
    if (!is.matrix(ref@assays$RNA@counts)) {
      message("[INFO] Converting ref@assays$RNA@counts to matrix...")
      ref@assays$RNA@counts <- as.matrix(ref@assays$RNA@counts)
    }
  }

  bulk_files <- list.files(bulk_dir, pattern = "\\.rds$", full.names = TRUE)
  bulk_numbers <- as.numeric(gsub("\\D", "", basename(bulk_files)))
  bulk_files <- bulk_files[order(bulk_numbers)]
  bulk_numbers <- bulk_numbers[order(bulk_numbers)]

  scenario_dir <- file.path(output_dir, scenario_name)
  # scenario_dir = paste0(scenario_dir,"_",adjust_ref)
  scenario_dir = paste0(scenario_dir)
  if (!dir.exists(scenario_dir)) dir.create(scenario_dir, recursive = TRUE)

  log_file <- file.path(scenario_dir, paste0("quasar_", scenario_name, "_log.txt"))
  log_lines <- character()

  for (i in seq_along(bulk_files)) {
    bulk_file <- bulk_files[i]
    run_num <- bulk_numbers[i]
    result_name <- paste0(
      base_name, "_", run_num, "_quasar_", scenario_name, "_result.rds"
    )
    if (file.exists(file.path(scenario_dir, result_name)) && !isTRUE(overwrite)) {
      message("Skipping ", basename(bulk_file), ": output already exists")
      next
    }

    # Unique seed per file
    file_seed <- as.integer(seed) + (i * 1000)

    message("[", scenario_name, "] Processing: ", bulk_file, " with seed ", file_seed)

    test_mat <- readRDS(bulk_file)
    bulk_e <- test_mat$bulk_expression_profiles

    quasar_args <- list(
      bulk_e = bulk_e,
      ref = ref,
      ct_name = ct_name,
      patient_id_column = patient_id_column,
      # bootstrap = bootstrap,
      n_bulk_samples = n_bulk_samples,
      cells_per_bulk = cells_per_bulk,
      # b_iter = b_iter,
      seed_num = file_seed#,
      # adjust_ref = adjust_ref
    )
    if (!is.null(stratified)) quasar_args$stratified <- stratified

    quasar_result <- do.call(quasar, quasar_args)

    saveRDS(quasar_result, file.path(scenario_dir, result_name))

    log_lines <- c(log_lines, paste0("Saving ", basename(bulk_file), " ----> ", result_name))
  }

  writeLines(log_lines, log_file)
  message("[INFO] Log for scenario '", scenario_name, "' written to: ", log_file)
  message("[DONE] Scenario '", scenario_name, "' complete: ", output_dir)
}

# --- Wrappers with adjust_ref included ---
run_quasar_bulk_no_bootstrap <- function(..., seed, adjust_ref) {
  run_quasar_scenario(...,
                      bootstrap = FALSE,
                      stratified = NULL,
                      scenario_name = "no_bootstrap",
                      seed = seed
  )
}

run_quasar_bulk_bootstrap_F <- function(..., seed, adjust_ref) {
  run_quasar_scenario(...,
                      bootstrap = TRUE,
                      stratified = FALSE,
                      scenario_name = "bootstrap_F",
                      seed = seed,
                      adjust_ref = adjust_ref
  )
}

run_quasar_bulk_bootstrap_T <- function(..., seed, adjust_ref) {
  run_quasar_scenario(...,
                      bootstrap = TRUE,
                      stratified = TRUE,
                      scenario_name = "bootstrap_T",
                      seed = seed,
                      adjust_ref = adjust_ref
  )
}









scaden_deconv_batch <- function(
    ref_path,
    select_gene_file,
    bulk_files,
    outdir,
    pythonpath,
    cell_type = "cell_type",
    nsamples = 1000,
    steps = 5000,
    seed_base = 123,
    verbose = TRUE,
    logging = FALSE,
    overwrite = FALSE
) {
  ## ---- Create output dir ----
  if (!dir.exists(outdir)) dir.create(outdir, recursive = TRUE)

  ## ---- Logging setup ----
  log_file <- file.path(outdir, paste0("scaden_log_", format(Sys.time(), "%Y%m%d_%H%M%S"), ".txt"))
  if (logging) {
    log_con <- file(log_file, open = "wt")
    sink(log_con, type = "output")
    sink(log_con, type = "message")
    on.exit({
      sink(type = "message")
      sink(type = "output")
      close(log_con)
      message("Log saved to: ", log_file)
    }, add = TRUE)
  }

  message("=== Scaden run started at ", format(Sys.time(), "%Y-%m-%d %H:%M:%S"), " ===")

  ## ---- Check Python executable ----
  if (!file.exists(pythonpath)) stop("Python path does not exist: ", pythonpath)

  ## ---- CLI helper ----
  run_scaden <- function(args) {
    message("\n[Scaden CLI] ", paste(args, collapse = " "))
    if (logging) {
      tmpfile <- tempfile()
      system2("scaden", args = args, stdout = tmpfile, stderr = tmpfile)
      cli_out <- readLines(tmpfile)
      cat(cli_out, sep = "\n", file = log_file, append = TRUE)
      cat(cli_out, sep = "\n")
      unlink(tmpfile)
    } else {
      system2("scaden", args = args, stdout = "", stderr = "")  # direct live streaming
    }
  }

  ## ---- Load reference ----
  if (verbose) message("Loading reference from: ", ref_path)
  ref <- readRDS(ref_path)

  ## ---- Load selected genes ----
  if (verbose) message("Loading selected genes from: ", select_gene_file)
  # select_genes <- readRDS(select_gene_file)
  # genes_to_keep <- select_genes$genes
  # if (verbose) message("Keeping ", length(genes_to_keep), " genes")

  ## ---- Get counts & filter ----
  expr_mat <- as.matrix(GetAssayData(ref, slot = "counts"))
  # expr_mat <- expr_mat[genes_to_keep, , drop = FALSE]

  ## ---- Variance check ----
  gene_vars <- apply(expr_mat, 1, var)
  high_var_genes <- sum(gene_vars > 0.1, na.rm = TRUE)
  message("Number of genes with variance > 0.1 in reference: ", high_var_genes)

  celltypes <- ref@meta.data[, cell_type]

  ## ---- Env vars ----
  Sys.setenv(PATH = paste(dirname(pythonpath), Sys.getenv("PATH"), sep = ":"))
  Sys.setenv(PYTHONHASHSEED = seed_base)

  predictions_list <- list()

  ## ---- Loop over bulks ----
  for (bulk_file in bulk_files) {
    bulk_name <- sub("\\..*$", "", basename(bulk_file))
    pred_file <- file.path(outdir, paste0("bulk_", bulk_name), "scaden_predictions.txt")
    if (file.exists(pred_file) && !isTRUE(overwrite)) {
      message("Skipping ", bulk_name, ": predictions already exist")
      predictions_list[[bulk_name]] <- read.delim(
        pred_file, header = TRUE, row.names = 1, check.names = FALSE
      )
      next
    }
    if (verbose) message("\nProcessing bulk: ", bulk_name)

    ## Load bulk RDS
    test_mat <- readRDS(bulk_file)

    bulk_e <- test_mat$bulk_expression_profiles

    ## Intersect genes with reference
    common_genes <- intersect(rownames(bulk_e), rownames(expr_mat))
    if (length(common_genes) == 0) stop("No common genes between bulk and reference")

    expr_mat_aligned <- expr_mat[common_genes, , drop = FALSE]
    bulk_e_aligned <- bulk_e[common_genes, , drop = FALSE]

    ## ---- Prepare reference dir ----
    ref_dir <- file.path(outdir, "reference")
    dir.create(ref_dir, recursive = TRUE, showWarnings = FALSE)
    ref_counts_file <- file.path(ref_dir, "ref_counts.txt")
    celltypes_file <- file.path(ref_dir, "ref_celltypes.txt")

    ## Mapping file for simplified names
    original_ids <- colnames(expr_mat_aligned)
    simple_ids <- paste0("sample_", seq_along(original_ids))
    mapping_file <- file.path(ref_dir, "sample_id_map.txt")
    data.table::fwrite(
      data.frame(SampleID = simple_ids, OriginalID = original_ids),
      mapping_file, sep = "\t", quote = FALSE, row.names = FALSE
    )

    ## Numeric-only ref_counts for Scaden
    ref_counts <- t(expr_mat_aligned)
    rownames(ref_counts) <- NULL  # remove sample IDs
    if (!all(sapply(ref_counts, is.numeric))) {
      stop("Reference counts contain non-numeric values")
    }
    data.table::fwrite(
      x = ref_counts,
      file = ref_counts_file,
      sep = "\t", quote = FALSE,
      col.names = TRUE
    )

    ## Celltypes file
    data.table::fwrite(
      data.frame(Celltype = celltypes),
      celltypes_file, sep = "\t", quote = FALSE,
      row.names = FALSE, col.names = TRUE
    )

    ## ---- Prepare bulk dirs ----
    bulk_dir <- file.path(outdir, paste0("bulk_", bulk_name))
    dir.create(bulk_dir, recursive = TRUE)
    pred_dir <- file.path(bulk_dir, "predictions"); dir.create(pred_dir, recursive = TRUE)
    model_dir <- file.path(bulk_dir, "scaden_model"); dir.create(model_dir, recursive = TRUE)

    ## Save bulk txt (genes as rows, samples as columns)
    if (!all(sapply(bulk_e_aligned, is.numeric))) {
      stop("Bulk data contains non-numeric values")
    }
    bulk_txt <- file.path(bulk_dir, "bulk_data.txt")
    data.table::fwrite(
      x = bulk_e_aligned,
      file = bulk_txt,
      sep = "\t", quote = FALSE,
      row.names = TRUE, col.names = TRUE
    )

    ## ---- Simulate pseudobulks ----
    run_scaden(c("simulate", "--data", ref_dir, "--pattern", "*_counts.txt", "-n", nsamples, "--cells", "200"))

    ## Detect h5ad from simulation
    sim_h5ad <- file.path(ref_dir, "ref.h5ad")
    if (!file.exists(sim_h5ad)) {
      if (file.exists("data.h5ad")) {
        file.rename("data.h5ad", sim_h5ad)
      } else {
        stop("Simulation did not produce an .h5ad file")
      }
    }

    ## ---- Process bulk ----
    processed_h5ad <- file.path(bulk_dir, "processed.h5ad")
    run_scaden(c("process", sim_h5ad, bulk_txt))
    # Scaden process outputs processed.h5ad in cwd or ref_dir
    if (file.exists("processed.h5ad")) {
      file.rename("processed.h5ad", processed_h5ad)
    } else if (file.exists(file.path(ref_dir, "processed.h5ad"))) {
      file.rename(file.path(ref_dir, "processed.h5ad"), processed_h5ad)
    }
    if (!file.exists(processed_h5ad)) stop("Processing failed — no processed.h5ad found")

    ## ---- Train model ----
    run_scaden(c("train", processed_h5ad, "--steps", steps, "--model_dir", model_dir))
    if (!file.exists(file.path(model_dir, "m256", "genes.txt"))) {
      stop("Training failed — genes.txt missing")
    }

    ## ---- Predict ----
    pred_file <- file.path(bulk_dir, "scaden_predictions.txt")
    run_scaden(c("predict", "--model_dir", model_dir, "--outname", pred_file, bulk_txt))
    if (!file.exists(pred_file)) stop("Prediction file missing")

    preds <- read.delim(pred_file, header = TRUE, row.names = 1, check.names = FALSE)
    predictions_list[[bulk_name]] <- preds
    file.copy(pred_file, file.path(pred_dir, basename(pred_file)), overwrite = overwrite)

    if (verbose) message("Bulk ", bulk_name, " finished successfully.")
  }

  message("=== Scaden run completed at ", format(Sys.time(), "%Y-%m-%d %H:%M:%S"), " ===")
  return(predictions_list)
}
