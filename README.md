------------------------------------------------------------------------

## output: github_document

# QUASAR cell deconvolution analysis

This repository contains the analysis code used for the QUASAR cell
deconvolution paper:

> **placeholder - title of paper will be added when sumbitted to journal
> or bioarchivx**

\*\*Sergej Ruff<sup>1</sup>, Whitney Tam<sup>1</sup>, Cynthia
Bullerjahn<sup>1</sup>, Andreas Beineke<sup>2</sup>, Michael
Altenbuchinger<sup>3</sup>, Klaus Jung<sup>1\*</sup>\*\*

The code in this repository supports the analyses, benchmarking
experiments, method comparisons, uncertainty evaluations, implementation
comparisons, statistical tests, and generation of figures and tables
used in the manuscript.

## Associated publication

The manuscript associated with this repository is currently awaiting
publication.

**Paper title:** *placeholder*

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
> *placeholder.* `[Journal / preprint information to be added]`.
> `[DOI / URL to be added]`.

A complete citation and BibTeX entry will be added after publication.

``` bibtex
@article{Ruff_QUASAR_YEAR,
  author  = {Ruff, Sergej and Tam, Whitney and Bullerjahn, Cynthia and Beineke, Andreas and Altenbuchinger, Michael and Jung, Klaus},
  title   = {placeholder},
  journal = {TO BE ADDED},
  year    = {TO BE ADDED},
  doi     = {TO BE ADDED},
  url     = {TO BE ADDED}
}
```

## Repository scope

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

## Dependencies

The following table summarizes the dependencies used by the supplied
analysis workflows.

| Dependency | Type | Used for | Requirement |
|----|----|----|----|
| R | Language | Main analysis environment | Required |
| `methods` | R standard package | S4 objects and slots | Required by relevant scripts |
| `stats` | R standard package | Correlations, distributions, statistical calculations | Required |
| `tools` | R standard package | File extensions and utility functions | Required by relevant scripts |
| `utils` | R standard package | General R utilities | Required by relevant scripts |
| `Matrix` | R package | Sparse matrix representation and manipulation | Required by relevant scripts |
| `Seurat` | R package | Single-cell RNA-seq objects and data access | Required for single-cell workflows |
| `SeuratObject` | R package | Access to Seurat assay layers | Required by relevant scripts |
| `SingleCellExperiment` | Bioconductor package | Single-cell experiment representation | Required for several deconvolution workflows |
| `SummarizedExperiment` | Bioconductor package | Single-cell metadata access | Required by BayesPrism helper workflows |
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
| `matrixStats` | R package | Efficient row-wise matrix statistics | Optional; code contains a base-R fallback |
| `ragg` | R package | High-quality PNG rendering | Optional |

### Standard R dependencies

Packages distributed with the standard R installation, such as
`methods`, `stats`, `tools`, and `utils`, do not normally require
separate installation.

### General CRAN dependencies

The main CRAN dependencies can be installed with:

``` r
install.packages(c(
  "devtools",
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

### Bioconductor dependencies

``` r
if (!requireNamespace("BiocManager", quietly = TRUE)) {
  install.packages("BiocManager")
}

BiocManager::install(c(
  "SingleCellExperiment",
  "SummarizedExperiment"
))
```

### Method-specific dependencies

The following deconvolution packages or software environments must
additionally be installed when the corresponding benchmark is run:

- **MuSiC**
- **BayesPrism**
- **MEAD**
- **Scaden**

These should be installed according to the installation instructions of
the corresponding upstream method repository and, where applicable,
using the package versions used for the manuscript analyses.

Additional Python dependencies may be required by individual
Python-based comparison methods.

## QUASAR code

Several analysis scripts source functions from the QUASAR workflow
directly. Please use the necessary package function instead and remove
the code that sources quasar code.

Absolute paths used during manuscript development are specific to the
original analysis environment and should be replaced with paths
appropriate for the local system.

## Contact

Questions concerning the analysis code or the QUASAR manuscript can be
directed to the authors.

**Corresponding author:** Klaus Jung **Contact information:**
`[TO BE ADDED]`
