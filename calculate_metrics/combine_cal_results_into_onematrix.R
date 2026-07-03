#!/usr/bin/env Rscript
rm(list=ls())
if(.Platform$OS.type == "unix"){
  os_prefix <- "/home/ag_bioinf/"
} else {
  os_prefix <- "G:/tiergenomik/AG_bioinf/"
}
library(openxlsx)
library(readxl)
library(dplyr)
library(tidyr)
library(ggplot2)
library(stringr)
library(forcats)
library(gt)
source(paste0(os_prefix,'research/Ruff_Sergej/10_compare_deconvolution_methods/analysis/code/calculate_metrics/help_met.R'))

date_str <- "14Jun2026"

make_metrics_path <- function(os_prefix, disease, method, date_str) {
  paste0(
    os_prefix,
    'research/Ruff_Sergej/10_compare_deconvolution_methods/analysis/output_results_exports/',
    disease, '/metrics/', method, '_metrics_', date_str, '/', method, '_metrics_', date_str, '.xlsx'
  )
}

# ------------------------------------------------------------------------------
# COVID
# ------------------------------------------------------------------------------

list_path_covid <- list(
  Music      = make_metrics_path(os_prefix, "covid", "music",    date_str),
  Scaden     = make_metrics_path(os_prefix, "covid", "scaden",   date_str),
  Bayesprism = make_metrics_path(os_prefix, "covid", "bayes",    date_str),
  Quasar     = make_metrics_path(os_prefix, "covid", "quasar",   date_str),
  Dissect    = make_metrics_path(os_prefix, "covid", "dissect",  date_str),
  Tape       = make_metrics_path(os_prefix, "covid", "tape",     date_str),
  Omicstweezer       = make_metrics_path(os_prefix, "covid", "omicstweezer",     date_str)
)

output_root_covid <- paste0(
  os_prefix,
  'research/Ruff_Sergej/10_compare_deconvolution_methods/analysis/output_results_exports/covid/metrics/combined_cal_matrix_',
  date_str
)

combined_covid <- combine_metrics_files(date_str, list_path_covid, "covid", output_root_covid)
plots_covid    <- generate_metrics_plots(combined_covid, "covid", date_str, digits_label = 4)

# ------------------------------------------------------------------------------
# Dengue
# ------------------------------------------------------------------------------

# list_path_dengue <- list(
#   Music      = make_metrics_path(os_prefix, "dengue", "music",    date_str),
#   Scaden     = make_metrics_path(os_prefix, "dengue", "scaden",   date_str),
#   Bayesprism = make_metrics_path(os_prefix, "dengue", "bayes",    date_str),
#   Quasar     = make_metrics_path(os_prefix, "dengue", "quasar",   date_str),
#   Dissect    = make_metrics_path(os_prefix, "dengue", "dissect",  date_str),
#   Tape       = make_metrics_path(os_prefix, "dengue", "tape",     date_str)
# )

# output_root_dengue <- paste0(
#   os_prefix,
#   'research/Ruff_Sergej/10_compare_deconvolution_methods/analysis/output_results_exports/dengue/metrics/combined_cal_matrix_',
#   date_str
# )

# combined_dengue <- combine_metrics_files(date_str, list_path_dengue, "dengue", output_root_dengue)
# plots_dengue    <- generate_metrics_plots(combined_dengue, "dengue", date_str, digits_label = 4)