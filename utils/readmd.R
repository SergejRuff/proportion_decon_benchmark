setwd("/home/sergej/Schreibtisch/program/proportion_decon_benchmark")

rmarkdown::render(
  "README.Rmd",
  output_format = "github_document",
  output_file = "README.md"
)