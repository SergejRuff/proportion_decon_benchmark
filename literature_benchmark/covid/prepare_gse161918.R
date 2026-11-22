#!/usr/bin/env Rscript
## Second COVID-19 literature cohort: GSE161918 bulk RNA-seq of PBMCs (NIH/NIAID cohort,
## doi:10.1016/j.cell.2021.02.018), batches B1 and B2/B3. Used like GSE152418: no per-sample truth,
## evaluated against the directions of composition changes reported for severe COVID-19 PBMCs.
## Groups from the study's clinical metadata (covid19.metadata.paper1.RData): COVID-19 samples with
## WHO-type severity (Moderate / Severe / Critical); healthy donors are the subjects without a COVID-19
## record (SHD*, AA*, IM*, HD_*_PBMC, CHI014). Buffy-coat preparations (HD_*_bc) are excluded.
## Same list layout as GSE152418_bulk.rds:
##   bulk_expression_profiles  genes x samples, raw counts, gene symbols
##   sample_metadata           one row per sample (rownames = sample names of the count matrix)
##   expected_changes          reported directions, with sources
## Usage:  Rscript prepare_gse161918.R [output_dir]
## Output: <output_dir>/GSE161918_bulk.rds  -> upload to <LIT_DATA_DIR>/covid/GSE161918_bulk.rds

args <- commandArgs(trailingOnly = TRUE)
OUT_DIR <- if (length(args)) args[[1]] else "/home/sergej/Schreibtisch/gse161918"
RAW_DIR <- file.path(OUT_DIR, "raw")
dir.create(RAW_DIR, recursive = TRUE, showWarnings = FALSE)

geo <- "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE161nnn/GSE161918/suppl/"
gh  <- "https://raw.githubusercontent.com/niaid/covid19-time-resolved/main/A1/input/"
files <- c(b1 = "GSE161918_B1bulkRNAseq_countmtx.csv.gz", b23 = "GSE161918_B2GSE161918_B3bulkRNAseq_countmtx.csv.gz",
           meta = "covid19.metadata.paper1.RData")
urls <- c(b1 = paste0(geo, files[["b1"]]), b23 = paste0(geo, files[["b23"]]), meta = paste0(gh, files[["meta"]]))
for (k in names(files)) {
  target <- file.path(RAW_DIR, files[[k]])
  if (!file.exists(target)) {
    status <- system2("curl", c("-fL", "--retry", "3", shQuote(urls[[k]]), "-o", shQuote(target)))
    if (status != 0L) stop("Download failed: ", urls[[k]])
  }
}

read_bulk <- function(path) {
  m <- as.matrix(read.csv(gzfile(path), row.names = 1, check.names = FALSE))
  storage.mode(m) <- "double"
  stopifnot(!anyDuplicated(rownames(m)), !anyDuplicated(colnames(m)), all(is.finite(m)), all(m >= 0))
  m
}
b1  <- read_bulk(file.path(RAW_DIR, files[["b1"]]))
b23 <- read_bulk(file.path(RAW_DIR, files[["b23"]]))
stopifnot(setequal(rownames(b1), rownames(b23)))
expr <- cbind(b1, b23[rownames(b1), , drop = FALSE])
batch <- setNames(ifelse(colnames(expr) %in% colnames(b1), "B1", "B2_B3"), colnames(expr))

clin <- new.env(parent = emptyenv())
load(file.path(RAW_DIR, files[["meta"]]), envir = clin)
demo <- clin$covid19.patient.demo
samp <- clin$covid19.samples
samp <- samp[samp$material_type == "PBMC", , drop = FALSE]
samp$sample_id <- paste(samp$subject_id, samp$visit, sep = "_")
timing <- unique(samp[, c("sample_id", "days_from_symptom_onset_to_sample_drawn")])
timing <- timing[!duplicated(timing$sample_id), , drop = FALSE]

s <- colnames(expr)
subject <- sub("^P(HGR)", "\\1", sub("_.*$", "", s))
is_covid <- subject %in% demo$subject_id
is_buffy <- grepl("_bc$", s)
healthy_id <- ifelse(grepl("^HD_", s), sub("_(PBMC|bc)$", "", s), sub("[-_].*$", "", sub("^CHI-", "CHI", s)))
md <- data.frame(sample = s, batch = unname(batch[s]),
                 donor_id = ifelse(is_covid, subject, healthy_id),
                 group = ifelse(is_covid, "COVID", "Healthy"),
                 severity = ifelse(is_covid, as.character(demo$severity[match(subject, demo$subject_id)]), "Healthy"),
                 timepoint = ifelse(is_covid & grepl("_T[0-9]+$", s), sub("^.*_", "", s), NA_character_))
sid <- paste(md$donor_id, md$timepoint, sep = "_")
md$days_since_symptom_onset <- timing$days_from_symptom_onset_to_sample_drawn[match(sid, timing$sample_id)]
rownames(md) <- md$sample
keep <- !is_buffy & md$severity %in% c("Healthy", "Moderate", "Severe", "Critical")
md <- md[keep, , drop = FALSE]
md$severity <- factor(md$severity, levels = c("Healthy", "Moderate", "Severe", "Critical"))
expr <- expr[rowSums(expr[, rownames(md), drop = FALSE]) > 0, rownames(md), drop = FALSE]

expected_changes <- data.frame(
  cell_type = c("CD4", "CD8", "NK", "Mono_Classical"),
  expected_direction = c("decrease", "decrease", "decrease", "increase"),
  comparison = "COVID-19 vs healthy PBMCs; stronger with severity",
  source = c("T-cell lymphopenia in severe COVID-19; scRNA-seq of PBMCs, Cell Discovery 2020 (doi:10.1038/s41421-020-00225-2)",
             "CD8 T cells reduced in COVID-19 PBMCs, particularly in severe cases; Cell Discovery 2020 (doi:10.1038/s41421-020-00225-2); Engineering 2021 (doi:10.1016/j.eng.2021.05.009)",
             "NK cells reduced in severe COVID-19 PBMCs; Cell Discovery 2020 (doi:10.1038/s41421-020-00225-2)",
             "CD14+ (classical) monocytes increased in severe COVID-19 PBMCs; Cell Discovery 2020 (doi:10.1038/s41421-020-00225-2); Engineering 2021 (doi:10.1016/j.eng.2021.05.009)"))

out <- list(bulk_expression_profiles = expr, sample_metadata = md, expected_changes = expected_changes,
            source = list(geo = "GSE161918", paper = "doi:10.1016/j.cell.2021.02.018", files = files,
                          gene_ids = "gene symbols as provided"))
path <- file.path(OUT_DIR, "GSE161918_bulk.rds")
saveRDS(out, path)
message(sprintf("Saved %s: %d genes x %d samples", path, nrow(expr), ncol(expr)))
print(table(md$severity))
cat("Donors per severity:\n"); print(tapply(md$donor_id, md$severity, function(d) length(unique(d))))
cat("Excluded samples:", paste(setdiff(s, rownames(md)), collapse = ", "), "\n")
