------------------------------------------------------------------------

## output: github_document

# QUASAR cell deconvolution analysis

This repository contains the analysis code used for the QUASAR cell
deconvolution paper:

> **\[Placeholder — paper title will be added when the manuscript is
> submitted to a journal or bioRxiv\]**

**Sergej Ruff¹, Whitney Tam¹, Cynthia Bullerjahn¹, Andreas Beineke²,
Michael Altenbuchinger³, Klaus Jung¹**\*

The code in this repository supports the analyses, benchmarking
experiments, method comparisons, uncertainty evaluations, implementation
comparisons, statistical tests, and generation of figures and tables
used in the manuscript.

## Associated publication

The manuscript associated with this repository is currently awaiting
publication.

**Paper title:** *\[Placeholder\]*

**Authors:** Sergej Ruff, Whitney Tam, Cynthia Bullerjahn, Andreas
Beineke, Michael Altenbuchinger, and Klaus Jung

**Publication:** `[JOURNAL / PREPRINT SERVER — TO BE ADDED]`

**Paper URL:** `[LINK TO PAPER — TO BE ADDED AFTER PUBLICATION]`

**DOI:** `[DOI — TO BE ADDED AFTER PUBLICATION]`

The publication information and permanent link will be added here once
the manuscript is publicly available.

## Citation

If you use code from this repository, adapt any of the analysis
workflows, or rely on results, benchmarking assumptions, evaluation
procedures, statistical tests, or methodological conclusions implemented
in this repository, please cite the associated QUASAR paper.

Until the final bibliographic information is available, the citation can
be represented as:

> Ruff S, Tam W, Bullerjahn C, Beineke A, Altenbuchinger M, Jung K.
> *\[Placeholder\].* `[Journal / preprint information to be added]`.
> `[DOI / URL to be added]`.

A complete citation and BibTeX entry will be added after publication.

``` bibtex
@article{Ruff_QUASAR_YEAR,
  author  = {Ruff, Sergej and Tam, Whitney and Bullerjahn, Cynthia and Beineke, Andreas and Altenbuchinger, Michael and Jung, Klaus},
  title   = {PLACEHOLDER},
  journal = {TO BE ADDED},
  year    = {TO BE ADDED},
  doi     = {TO BE ADDED},
  url     = {TO BE ADDED}
}
```

# Repository scope

The repository contains analysis code used for the QUASAR manuscript,
including workflows for:

- generation and processing of pseudobulk data;
- cell type deconvolution;
- benchmarking against existing deconvolution methods;
- evaluation of estimated cell type proportions;
- evaluation of confidence and prediction intervals;
- analysis of uncertainty estimates;
- comparison of R and Python implementations;
- assessment of variability across random seeds and model runs;
- calculation of benchmark metrics;
- statistical analyses;
- generation of manuscript figures and tables.

Individual scripts may require only a subset of the dependencies listed
below.

# Benchmark and manuscript analyses

The main analyses contained in the repository are summarized below.

The COVID-19 single-cell data used for the pseudobulk benchmarks were
obtained from the **CZ CELLxGENE single-cell data platform** and
downloaded on **22 May 2025**.

| Analysis | Purpose / experimental setup | Main code | Main output | Manuscript figure |
|----|----|----|----|----|
| COVID-19 pseudobulk benchmark with condition-matched reference | Main COVID-19 pseudobulk benchmark. Training/reference data and pseudobulk test data originate from the same biological condition. The method-specific R, Python, shell, and SLURM scripts for the evaluated deconvolution methods are located in this directory. | `methods_python/` | `methods_python/output/combined_matrix/` | Figure X |
| Aggregation and evaluation of condition-matched COVID-19 benchmark | Combines predictions from the individual methods, calculates the evaluation metrics, and generates the plots used for the condition-matched COVID-19 benchmark. | `calculate_metrics/combine_all_covid_results.R` | `methods_python/output/combined_matrix/` | Figure X |
| COVID-19 reference-mismatch benchmark | Uses the same pseudobulk test data as the main COVID-19 benchmark, but the training/reference data originate from non-infected donors. This introduces a biological mismatch between the reference or training data and the target bulk samples. | `methods_python/covid_healthy_mismatch/` | `methods_python/covid_healthy_mismatch/output/combined_matrix/` | Figure Y |
| Aggregation and evaluation of COVID-19 reference-mismatch benchmark | Combines predictions from the individual methods, calculates evaluation metrics, and generates the corresponding plots for the reference-mismatch benchmark. | `calculate_metrics/combine_results_mismatch.R` | `methods_python/covid_healthy_mismatch/output/combined_matrix/` | Figure Y |
| COVID-19 train/test split | Splits the COVID-19 single-cell data into the components used for generation of the training and test datasets. | `create_simdata/covid/train_test_split_cov.R` | Input data for subsequent simulation steps | — |
| COVID-19 pseudobulk test-data generation | Generates the pseudobulk test datasets used in both the condition-matched and reference-mismatch benchmarks. | `create_simdata/covid/sim_pseudobulk_cov.R` | COVID-19 pseudobulk test datasets | — |
| COVID-19 condition-matched training-data generation | Generates training data from the biological condition corresponding to the COVID-19 pseudobulk test data. | `create_simdata/covid/simtraindata.R` | Condition-matched training data | — |
| COVID-19 non-infected reference generation | Generates the training/reference data from non-infected donors used for the reference-mismatch benchmark. | `create_simdata/covid_healthy_msmatch/generate_healthy_ref.R` | Non-infected training/reference data | — |
| Real PBMC benchmark | Runs the evaluated deconvolution methods on real PBMC bulk-expression data for which cell type composition was independently measured by cytometry and used as ground truth. | `methods_python/run_meth_realbulk/` | Method-specific predictions and benchmark outputs | — |
| Training-data generation for the real PBMC benchmark | Generates the training data used by the deep-learning-based deconvolution methods for the real PBMC benchmark. | `methods_python/run_meth_realbulk/create_train_real.R` | Training data for deep-learning approaches | — |
| OmicsTweezer optimal-transport weight analysis | Evaluates OmicsTweezer using multiple optimal-transport weights to investigate the influence of the optimal-transport weighting parameter on the resulting estimates. | `methods_python/run_meth_realbulk/omics_ot_influence/` | Analysis-specific output | Supplementary Figure A |
| R implementations of deep-learning deconvolution methods | Contains the R implementations used to benchmark the translated deep-learning methods against their corresponding original Python implementations. | `methods_r/` | `methods_r/output/cov_seed/` | Used by several supplementary analyses |
| Repeated-run variability | Evaluates how strongly estimated cell type proportions vary when the same methods are repeatedly trained or executed with different random seeds. | `calculate_metrics/supmaterial_1_demonstrate_uncertainty.R` | `methods_r/output/cov_seed/` | Supplementary Figure K |
| R versus Python proportion agreement | Evaluates how closely the estimated proportions from the R implementations agree with the known ground truth and with predictions obtained from the corresponding original Python implementations. | `calculate_metrics/compare_r_python_otherbox.R` | Analysis-specific output | Figure P |
| R versus Python cross-model variability | Evaluates cross-model variability of estimated cell type proportions and compares the variability of the R implementations with that of the corresponding Python implementations. | `calculate_metrics/compare_r_python_seed_variability.R` | `methods_r/output/cov_seed/` | Supplementary Figure Q |
| R versus Python cell-type-specific expression agreement | Compares cell-type-specific expression estimates produced by the R implementations of TAPE and DISSECT with estimates from the corresponding original Python implementations. | `calculate_metrics/compare_expression_r_python.R` | Analysis-specific output | Supplementary Figure R |

The figure identifiers in this table are placeholders and should be
replaced with the final manuscript figure numbers before publication.

## COVID-19 method implementations

The `methods_python/` directory contains the method-specific code
required for the main COVID-19 pseudobulk benchmark.

The evaluated workflows include:

- BayesPrism;
- MuSiC;
- DISSECT;
- MEAD;
- OmicsTweezer;
- QUASAR;
- RNA-Sieve;
- Scaden;
- TAPE.

The directory contains R scripts, Python scripts, shell scripts, and
SLURM submission scripts depending on the requirements of the respective
method.

# Dependencies

The following table summarizes the dependencies used by the analysis
workflows.

| Dependency | Type | Used for | Requirement |
|----|----|----|----|
| R | Language | Main analysis environment | Required |
| `methods` | R standard package | S4 objects and slots | Required by relevant scripts |
| `stats` | R standard package | Correlations, probability distributions, and statistical calculations | Required |
| `tools` | R standard package | File extensions and utility functions | Required by relevant scripts |
| `utils` | R standard package | General R utilities | Required by relevant scripts |
| `Matrix` | R package | Sparse matrix representation and manipulation | Required by relevant scripts |
| `Seurat` | R package | Single-cell RNA-seq objects and data access | Required for single-cell workflows |
| `SeuratObject` | R package | Access to Seurat assay layers | Required by relevant scripts |
| `SingleCellExperiment` | Bioconductor package | Single-cell experiment representation | Required for several deconvolution workflows |
| `SummarizedExperiment` | Bioconductor package | Single-cell metadata access | Required by relevant workflows |
| `MuSiC` | Method-specific R package | MuSiC cell type deconvolution | Required for MuSiC analyses |
| `BayesPrism` | Method-specific R package | BayesPrism cell type deconvolution | Required for BayesPrism analyses |
| `MEAD` | Method-specific R package | MEAD deconvolution and uncertainty estimation | Required for MEAD analyses |
| `torch` | R package | Deep-learning models and tensor operations | Required for R deep-learning workflows |
| `coro` | R package | Iterators used with R torch workflows | Required for R deep-learning workflows |
| `data.table` | R package | Data manipulation and method workflows | Required by relevant scripts |
| `dplyr` | R package | Data manipulation and summaries | Required for analysis scripts |
| `tidyr` | R package | Data reshaping | Required for analysis scripts |
| `tibble` | R package | Tidy tabular data structures | Required for analysis scripts |
| `ggplot2` | R package | Figures and visualization | Required for plotting scripts |
| `patchwork` | R package | Combining ggplot figures | Required for relevant plotting scripts |
| `stringr` | R package | String processing | Required for analysis scripts |
| `forcats` | R package | Factor handling and ordering | Required for plotting scripts |
| `openxlsx` | R package | Reading and writing Excel workbooks | Required for metric export workflows |
| `readxl` | R package | Reading Excel workbooks | Required for relevant analysis workflows |
| `gt` | R package | Generation of formatted result tables | Required for table-generation scripts |
| `matrixStats` | R package | Efficient row-wise matrix statistics | Optional; relevant code contains a base-R fallback |
| `ragg` | R package | High-quality PNG rendering | Optional |
| `rmarkdown` | R package | Rendering this README | Required for README generation |
| `knitr` | R package | Processing R Markdown code chunks | Required for README generation |

## Standard R dependencies

Packages distributed with the standard R installation, including
`methods`, `stats`, `tools`, and `utils`, normally do not require
separate installation.

## General CRAN dependencies

The main CRAN dependencies can be installed with:

``` r
install.packages(c(
  "rmarkdown",
  "knitr",
  "Matrix",
  "Seurat",
  "SeuratObject",
  "torch",
  "coro",
  "data.table",
  "dplyr",
  "tidyr",
  "tibble",
  "ggplot2",
  "patchwork",
  "stringr",
  "forcats",
  "openxlsx",
  "readxl",
  "gt"
))
```

Optional packages used by some scripts can be installed with:

``` r
install.packages(c(
  "matrixStats",
  "ragg"
))
```

## Bioconductor dependencies

``` r
if (!requireNamespace("BiocManager", quietly = TRUE)) {
  install.packages("BiocManager")
}

BiocManager::install(c(
  "SingleCellExperiment",
  "SummarizedExperiment"
))
```

## Method-specific dependencies

The following deconvolution packages or software environments must
additionally be installed when the corresponding benchmark is run:

- **MuSiC**
- **BayesPrism**
- **MEAD**
- **Scaden**
- **OmicsTweezer**
- **DISSECT**
- **TAPE**
- **RNA-Sieve**
- **QUASAR**

These should be installed according to the installation instructions of
the corresponding upstream package or repository.

Individual scripts generally require only the software associated with
the particular deconvolution method being executed.

Additional Python dependencies may therefore be required by the
individual Python-based comparison methods.

# QUASAR dependency

The analysis workflows require functions provided by the **QUASAR R
package**.

The analysis scripts should use functions from the installed QUASAR
package rather than sourcing the QUASAR source code directly from a
local directory.

QUASAR can therefore be loaded using:

``` r
library(QUASAR)
```

Functions can alternatively be called explicitly through the package
namespace:

``` r
QUASAR::function_name(...)
```

Code that directly sources all files from a local QUASAR development
directory, for example:

``` r
quasar_files <- list.files(
  "/path/to/quasar/R",
  full.names = TRUE
)

lapply(quasar_files, source)
```

should be replaced by the corresponding functions from the installed
QUASAR package when reproducing the analyses.

Installation instructions and the exact QUASAR package version
corresponding to the manuscript will be added when the package is
publicly released.

# File paths

Some analysis scripts contain absolute file paths corresponding to the
workstation or HPC environments used during manuscript development.

These paths are specific to the original analysis environment and must
be replaced with paths appropriate for the local system before executing
the scripts.

Where possible, users should define a project root or
operating-system-specific path prefix rather than modifying every
individual file path.

# Contact

Questions concerning the analysis code or the QUASAR manuscript can be
directed to the authors.

**Corresponding author:** Klaus Jung **Contact information:**
`[TO BE ADDED]`
