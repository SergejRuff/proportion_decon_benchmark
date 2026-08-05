rm(list = ls())

suppressPackageStartupMessages({
  library(methods)
})

music_dir <- "G:/tiergenomik/AG_bioinf/research/Ruff_Sergej/10_compare_deconvolution_methods/analysis/output_results_exports/covid/music_output03Jul2026"
bayes_dir <- "G:/tiergenomik/AG_bioinf/research/Ruff_Sergej/10_compare_deconvolution_methods/analysis/output_results_exports/covid/bayes_output_03Jul2026"

out_root  <- "G:/tiergenomik/AG_bioinf/research/Ruff_Sergej/10_compare_deconvolution_methods/analysis/code/methods_python/output/output_cov_pb"
music_out <- file.path(out_root, "music")
bayes_out <- file.path(out_root, "bayesprism")

dir.create(music_out, recursive = TRUE, showWarnings = FALSE)
dir.create(bayes_out, recursive = TRUE, showWarnings = FALSE)

get_idx <- function(f) as.integer(sub(".*covid_(\\d+)_.*", "\\1", basename(f)))

order_by_idx <- function(files) files[order(get_idx(files))]

extract_music <- function(x) {
  if (is.matrix(x) || is.data.frame(x)) return(as.matrix(x))
  if (is.list(x)) {
    for (nm in c("Est.prop.weighted", "Est.prop.allgene", "Est.prop")) {
      if (!is.null(x[[nm]])) return(as.matrix(x[[nm]]))
    }
    stop("no proportion element found in MuSiC result")
  }
  stop("unrecognised MuSiC result structure")
}

extract_bayes <- function(x) {
  th <- x@posterior.theta_f
  if (isVirtualClass(class(th)) || isS4(th)) {
    if (.hasSlot(th, "theta")) return(as.matrix(th@theta))
  }
  as.matrix(th)
}

write_props <- function(mat, file) {
  df <- data.frame(sample = rownames(mat), mat, check.names = FALSE,
                   stringsAsFactors = FALSE)
  write.table(df, file = file, sep = "\t", quote = FALSE,
              row.names = FALSE, col.names = TRUE)
  dim(mat)
}

music_files <- order_by_idx(list.files(music_dir, pattern = "_music_result\\.rds$",
                                       full.names = TRUE))

for (f in music_files) {
  i <- get_idx(f)
  m <- extract_music(readRDS(f))
  d <- write_props(m, file.path(music_out, sprintf("covid_%d_music.tsv", i)))
  cat(sprintf("music  %2d: %d x %d\n", i, d[1], d[2]))
}

bayes_files <- order_by_idx(list.files(bayes_dir, pattern = "_bayesprism_result\\.rds$",
                                       full.names = TRUE))

for (f in bayes_files) {
  i <- get_idx(f)
  m <- extract_bayes(readRDS(f))
  d <- write_props(m, file.path(bayes_out, sprintf("covid_%d_bayesprism.tsv", i)))
  cat(sprintf("bayes  %2d: %d x %d\n", i, d[1], d[2]))
  gc()
}

chk_m <- read.delim(file.path(music_out, "covid_1_music.tsv"), check.names = FALSE)
chk_b <- read.delim(file.path(bayes_out, "covid_1_bayesprism.tsv"), check.names = FALSE)

cat("\nmusic cols:    ", paste(colnames(chk_m)[-1], collapse = ", "), "\n")
cat("bayes cols:    ", paste(colnames(chk_b)[-1], collapse = ", "), "\n")
cat("same cell types:", setequal(colnames(chk_m)[-1], colnames(chk_b)[-1]), "\n")
cat("row sums ~1:   ",
    all(abs(rowSums(chk_m[-1]) - 1) < 1e-6),
    all(abs(rowSums(chk_b[-1]) - 1) < 1e-6), "\n")