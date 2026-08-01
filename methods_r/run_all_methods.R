rm(list=ls())

if(.Platform$OS.type == "unix"){
  os_prefix <- "/home/ag_bioinf/"
}else{
  os_prefix <- "G:/tiergenomik/AG_bioinf/"
}



# source(paste0(os_prefix,"research/Ruff_Sergej/10_compare_deconvolution_methods/analysis/code/methods/omicstweezer.R"))

source(paste0(os_prefix,'research/Ruff_Sergej/10_compare_deconvolution_methods/analysis/code/methods/music.R'))

# source(paste0(os_prefix,'research/Ruff_Sergej/10_compare_deconvolution_methods/analysis/code/methods/scaden.R'))

source(paste0(os_prefix,'research/Ruff_Sergej/10_compare_deconvolution_methods/analysis/code/methods/quasar.R'))

source(paste0(os_prefix,'research/Ruff_Sergej/10_compare_deconvolution_methods/analysis/code/methods/bayesprism.R'))

# source(paste0(os_prefix,'research/Ruff_Sergej/10_compare_deconvolution_methods/analysis/code/methods/tape.R'))

# source(paste0(os_prefix,'research/Ruff_Sergej/10_compare_deconvolution_methods/analysis/code/methods/dissect.R'))