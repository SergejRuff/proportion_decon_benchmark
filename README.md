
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

# Manuscript analysis map

This map follows the numbering in manuscript version **v2-18** and its
accompanying **Additional file 1**. Figures S1-S22 and Tables S1-S2
refer to Additional file 1. Additional file 2 is the real-bulk
per-cell-type results workbook.

Paths are relative to the repository root. The tree identifies the
analysis entry points. The figure tables link each plot to its
generating script, plotting functions or script-level objects, and saved
output. Dated paths identify the outputs used for this manuscript
version. Rerunning date-based scripts creates a new dated directory.

[Repository tree](#repository-tree) · [Analysis
workflows](#analysis-workflows) · [Main figures](#main-figures) ·
[Supplementary figures](#supplementary-figures) · [Tables and supporting
results](#tables-and-supporting-results) · [Output locations and
reruns](#output-locations-and-reruns)

## Repository tree

Selected files relevant to the manuscript are shown below. Figure 1 and
Figure S22 will be stored in `other_plots/`; their source and export
files have not yet been added.

``` text
proportion_decon_benchmark/
├── create_simdata/                              # Reference processing and pseudobulk generation
│   ├── create_sim_helper_functions.R             # generate_multiple_pseudobulks()
│   ├── covid/                                   # Condition-matched data; Table S1 and Fig. S22
│   │   ├── 01_train_test_split_cov.R
│   │   ├── 03_simtraindata.R
│   │   ├── 04_sim_pseudobulk_cov.R
│   │   ├── 05_export_5had.R
│   │   └── 06_export_single_cell_refs.R
│   ├── covid_healthy_msmatch/                    # Healthy reference for Figs. S7-S10
│   │   ├── 01_generate_healthy_ref.R
│   │   └── 02_export_5had_healthy.R
│   └── process_real/                            # Real-bulk data and PBMC references; Table S2
│       └── new_process_sc_merge.R
├── methods_python/
│   ├── run_pbullk.sh                             # Submit condition-matched benchmark methods
│   ├── quasar_run.R                             # QUASAR pseudobulk deconvolution
│   ├── run_*.py                                 # Python comparison methods
│   ├── output/combined_matrix/                  # Fig. 2 and per-method metric workbooks
│   ├── covid_healthy_mismatch/                  # Healthy-reference/COVID-19-target benchmark
│   │   ├── run_all_mismatch.sh
│   │   ├── quasar_mismatch.R
│   │   ├── quasar_mismatch_noadapt.R
│   │   └── output/combined_matrix/              # Fig. S7 and per-method metric workbooks
│   ├── run_meth_realbulk/                       # Real-bulk deconvolution
│   │   ├── create_train_real.R
│   │   ├── export_train_test_h5ad.R
│   │   ├── run_all_real.sh
│   │   ├── run_quasar_real.R
│   │   ├── output/metrics_17Nov2026/
│   │   │   ├── figures/                         # Fig. 3
│   │   │   └── tables/                          # Additional file 2 and metric CSVs
│   │   ├── quasar_no_adapt/
│   │   │   ├── run_quasar_real_ablation.R
│   │   │   ├── plot_quasar_adaptation_heatmap.R  # Fig. 6
│   │   │   └── output/
│   │   ├── dissect_tape_baseline/
│   │   │   ├── dissect_baseline.py
│   │   │   ├── tape_realbulk_no_adaptation.py
│   │   │   ├── plot_domain_adaptation_heatmap.R  # Fig. S11
│   │   │   ├── plot_domain_adaptation_difference.R
│   │   │   ├── plot_alignment_decomposition.R    # Fig. S13
│   │   │   └── output/
│   │   ├── omics_ot_influence/
│   │   │   ├── omics_otsweep.py
│   │   │   ├── generate_plot.R                  # Fig. S12
│   │   │   └── output/                          # figure/, metrics/, and OT-weight predictions
│   │   └── xai/
│   │       ├── quasar_xai_markers.R              # Figs. S14-S16
│   │       ├── figures/
│   │       └── tables/
│   └── missing_rare_permutation_test/
│       ├── 00_make_base_data.R
│       ├── 02_make_missing_celltype_refs.R
│       ├── 03_make_rare_testsets.R
│       ├── 04_make_shift_testsets.R
│       ├── submit.sh                            # Submit robustness benchmark methods
│       ├── run_*.R / run_*.py
│       ├── calc_metrics_plot.R                  # Fig. S17
│       └── output/
├── calculate_metrics/                           # Metrics, uncertainty curves, and comparisons
│   ├── help_met.R                               # Shared metrics and summary-grid plotting
│   ├── combine_all_covid_results.R              # Fig. 2
│   ├── compute_metrics_realbulk.R               # Fig. 3 and real-bulk metric CSVs
│   ├── calc_picp_covid_pb.R                      # Fig. 4 and Fig. S5
│   ├── calc_picp_realbulk.R                      # Fig. 5 and Fig. S6
│   ├── combine_results_mismatch.R               # Fig. S7
│   ├── calc_picp_covid_mismatch.R                # Figs. S8-S10
│   ├── supmaterial_1_demonstrate_uncertainty_ab.R # Fig. S3
│   ├── compare_r_python_otherbox.R              # Fig. 8
│   ├── compare_r_python_seed_variability.R       # Fig. S19
│   ├── export_signature_matrices.R              # Expression ground truth for Fig. S20
│   ├── compare_expression_r_python.R            # Fig. S20; configured HPC output
│   └── output/                                  # Saved plots and supporting CSVs
├── methods_r/                                   # R/Python repeated-fit comparisons
│   ├── run_all_method_r.sh
│   ├── dissect_r/
│   ├── omics_tweezer_r/
│   ├── scaden_r_implementation/
│   └── tape_r/
├── run_ci_benchmark/
│   ├── create_simulated_data_linear.R
│   ├── run_quasar_ci.R
│   ├── plot_exact_ci.R                          # Fig. S4
│   └── output/
├── literature_benchmark/
│   ├── hiv/prepare_hiv.R
│   ├── covid/prepare_gse152418.R
│   ├── covid/prepare_gse161918.R
│   ├── run_quasar_literature.R
│   ├── plot_quasar_literature.R                 # Fig. 7 and Fig. S18
│   └── output/
├── run_time_ram_usage/
│   ├── split_hiv.R
│   ├── create_bulks.R
│   ├── convert_time_ram_to_h5ad.R
│   ├── time_ram_config.R
│   ├── mem_sampler.sh
│   ├── methods/RUN_ALL_TIMERAM.sh
│   ├── collect_results.R
│   ├── scaling_analysis.R
│   └── output/
│       ├── plot_runtime_ram.R                   # Fig. S21
│       ├── runtime_ram_summary.pdf
│       └── results/
├── other_plots/                                  # Planned home of Fig. 1 and Fig. S22 diagrams
│   ├── cov_correlation/                         # Fig. S1; script, helper functions, outputs
│   └── cov_umi_per_celltype/                     # Fig. S2; script, helper functions, outputs
├── README.Rmd                                   # Editable source of this page
└── utils/readmd.R                               # Render README.md for GitHub
```

## Analysis workflows

The usual order is **prepare data → run deconvolution → calculate
metrics and draw figures**. Plotting scripts generally read saved
predictions or fitted-model objects. They do not rerun all benchmark
methods.

The COVID-19 single-cell data were obtained from CZ CELLxGENE on 22 May
2025. Processed reference and benchmark datasets are distributed through
the [QuasarDeconData R
package](https://github.com/SergejRuff/QuasarDeconData). The scripts
retain the original workstation/HPC paths, which must be configured
before a rerun.

| Manuscript analysis | Preparation and deconvolution | Evaluation and outputs |
|----|----|----|
| Condition-matched COVID-19 benchmark | [01_train_test_split_cov.R](create_simdata/covid/01_train_test_split_cov.R) → [03_simtraindata.R](create_simdata/covid/03_simtraindata.R) and [04_sim_pseudobulk_cov.R](create_simdata/covid/04_sim_pseudobulk_cov.R). The latter scripts call `generate_multiple_pseudobulks()` in [create_sim_helper_functions.R](create_simdata/create_sim_helper_functions.R). Export with [05_export_5had.R](create_simdata/covid/05_export_5had.R) / [06_export_single_cell_refs.R](create_simdata/covid/06_export_single_cell_refs.R), then run [run_pbullk.sh](methods_python/run_pbullk.sh). | [combine_all_covid_results.R](calculate_metrics/combine_all_covid_results.R) → Figure 2 and [combined metrics](methods_python/output/combined_matrix). [calc_picp_covid_pb.R](calculate_metrics/calc_picp_covid_pb.R) → Figure 4 and Figure S5. |
| Healthy-reference/COVID-19-target mismatch | [01_generate_healthy_ref.R](create_simdata/covid_healthy_msmatch/01_generate_healthy_ref.R) → [02_export_5had_healthy.R](create_simdata/covid_healthy_msmatch/02_export_5had_healthy.R) → [run_all_mismatch.sh](methods_python/covid_healthy_mismatch/run_all_mismatch.sh). Reuse the condition-matched COVID-19 test pseudobulks. Run [quasar_mismatch_noadapt.R](methods_python/covid_healthy_mismatch/quasar_mismatch_noadapt.R) separately for the QUASAR no-adaptation comparison. | [combine_results_mismatch.R](calculate_metrics/combine_results_mismatch.R) → Figure S7. [calc_picp_covid_mismatch.R](calculate_metrics/calc_picp_covid_mismatch.R) → Figures S8-S10. |
| Real-bulk benchmark | [process_real/](create_simdata/process_real) prepares the reference and bulk data. [new_process_sc_merge.R](create_simdata/process_real/new_process_sc_merge.R) builds the processed PBMC reference. [create_train_real.R](methods_python/run_meth_realbulk/create_train_real.R) generates pseudobulks, followed by [export_train_test_h5ad.R](methods_python/run_meth_realbulk/export_train_test_h5ad.R) and [run_all_real.sh](methods_python/run_meth_realbulk/run_all_real.sh). | [compute_metrics_realbulk.R](calculate_metrics/compute_metrics_realbulk.R) → Figure 3 and [metric tables](methods_python/run_meth_realbulk/output/metrics_17Nov2026/tables). [calc_picp_realbulk.R](calculate_metrics/calc_picp_realbulk.R) → Figure 5 and Figure S6. |
| Domain adaptation on real bulk | [run_quasar_real_ablation.R](methods_python/run_meth_realbulk/quasar_no_adapt/run_quasar_real_ablation.R) runs the QUASAR ablations. [dissect_baseline.py](methods_python/run_meth_realbulk/dissect_tape_baseline/dissect_baseline.py) and [tape_realbulk_no_adaptation.py](methods_python/run_meth_realbulk/dissect_tape_baseline/tape_realbulk_no_adaptation.py) generate comparison baselines. [omics_otsweep.py](methods_python/run_meth_realbulk/omics_ot_influence/omics_otsweep.py) includes the OmicsTweezer zero-alignment baseline and weight sweep. | Figure 6 and Figures S11-S13. For the error decomposition, run [plot_domain_adaptation_difference.R](methods_python/run_meth_realbulk/dissect_tape_baseline/plot_domain_adaptation_difference.R) before [plot_alignment_decomposition.R](methods_python/run_meth_realbulk/dissect_tape_baseline/plot_alignment_decomposition.R). |
| Known-function confidence/prediction interval simulation | [create_simulated_data_linear.R](run_ci_benchmark/create_simulated_data_linear.R) → [run_quasar_ci.R](run_ci_benchmark/run_quasar_ci.R) (one global task ID per fit) → [plot_exact_ci.R](run_ci_benchmark/plot_exact_ci.R). The manuscript design uses `CI_LABEL_KAPPA=100` and `CI_TEST_CONCENTRATION=2` during data generation, with ten fits across three functions. | Figure S4 and [coverage/width tables](run_ci_benchmark/output). The simulation input directory is selected with `CI_DIR` and the plotted results directory with `CI_RESULTS_DIR`. |
| Real-bulk gene attribution | [run_quasar_real.R](methods_python/run_meth_realbulk/run_quasar_real.R) calls `quasar(..., shap = TRUE)`. [quasar_xai_markers.R](methods_python/run_meth_realbulk/xai/quasar_xai_markers.R) reads saved models containing attributions, selected with `QUASAR_MODEL_DIR`. | Figures S14-S16 and [marker/ranking tables](methods_python/run_meth_realbulk/xai/tables). Figures are saved under `XAI_OUT_DIR/figures/` and tables under `XAI_OUT_DIR/tables/`. |
| Robustness benchmark | [00_make_base_data.R](methods_python/missing_rare_permutation_test/00_make_base_data.R) → [02_make_missing_celltype_refs.R](methods_python/missing_rare_permutation_test/02_make_missing_celltype_refs.R), [03_make_rare_testsets.R](methods_python/missing_rare_permutation_test/03_make_rare_testsets.R), and [04_make_shift_testsets.R](methods_python/missing_rare_permutation_test/04_make_shift_testsets.R) → [submit.sh](methods_python/missing_rare_permutation_test/submit.sh). | [calc_metrics_plot.R](methods_python/missing_rare_permutation_test/calc_metrics_plot.R) → Figure S17. Inputs are controlled by `BENCH_DATA_ROOT` and `BENCH_PRED_ROOT`. |
| HIV/COVID-19 disease cohorts | [prepare_hiv.R](literature_benchmark/hiv/prepare_hiv.R), [prepare_gse152418.R](literature_benchmark/covid/prepare_gse152418.R), and [prepare_gse161918.R](literature_benchmark/covid/prepare_gse161918.R) prepare the cohorts. [run_quasar_literature.R](literature_benchmark/run_quasar_literature.R) fits QUASAR and calculates gene attributions. | [plot_quasar_literature.R](literature_benchmark/plot_quasar_literature.R) → Figure 7, Figure S18, and [disease-cohort result tables](literature_benchmark/output). |
| R/Python implementation comparisons and fitting variability | [run_all_method_r.sh](methods_r/run_all_method_r.sh) submits the configured repeated-fit comparisons. Method-specific scripts are in [dissect_r/](methods_r/dissect_r), [omics_tweezer_r/](methods_r/omics_tweezer_r), [scaden_r_implementation/](methods_r/scaden_r_implementation), and [tape_r/](methods_r/tape_r). DISSECT Python and expression runs have separate launchers in `dissect_r/`. | Figure 8 and Figures S3, S19, and S20. Proportion comparisons read `methods_r/output/cov_seed/`. [export_signature_matrices.R](calculate_metrics/export_signature_matrices.R) prepares the expression ground truth used by [compare_expression_r_python.R](calculate_metrics/compare_expression_r_python.R). |
| Runtime and memory | [split_hiv.R](run_time_ram_usage/split_hiv.R) → [create_bulks.R](run_time_ram_usage/create_bulks.R) → [convert_time_ram_to_h5ad.R](run_time_ram_usage/convert_time_ram_to_h5ad.R) → [RUN_ALL_TIMERAM.sh](run_time_ram_usage/methods/RUN_ALL_TIMERAM.sh). [mem_sampler.sh](run_time_ram_usage/mem_sampler.sh) records host-memory usage. Shared settings are in [time_ram_config.R](run_time_ram_usage/time_ram_config.R). | [collect_results.R](run_time_ram_usage/collect_results.R) uses [scaling_analysis.R](run_time_ram_usage/scaling_analysis.R) to collect measurements and estimate slopes. [plot_runtime_ram.R](run_time_ram_usage/output/plot_runtime_ram.R) → Figure S21 and size/slope summaries. |

## Main figures

| Figure and analysis | Generating script and plotting code | Saved output |
|----|----|----|
| Figure 1: QUASAR framework | [other_plots/](other_plots)<br>Workflow diagram. Source and export files are to be added here. | Not yet stored in this repository. |
| Figure 2: Condition-matched COVID-19 accuracy | [combine_all_covid_results.R](calculate_metrics/combine_all_covid_results.R)<br>`evaluate_all_methods()`, `plot_metrics_summary_grid()`<br>The plotting function is defined in [help_met.R](calculate_metrics/help_met.R). | [covid_summary_grid.pdf](methods_python/output/combined_matrix/covid_plots_11Nov2026/covid_summary_grid.pdf) |
| Figure 3: Real-bulk accuracy | [compute_metrics_realbulk.R](calculate_metrics/compute_metrics_realbulk.R)<br>`evaluate_one()`, `jsd_box_plot()`, `bar_plot()`, `save_plot()` | [realbulk_summary_metrics.pdf](methods_python/run_meth_realbulk/output/metrics_17Nov2026/figures/realbulk_summary_metrics.pdf) |
| Figure 4: Pseudobulk interval coverage and width | [calc_picp_covid_pb.R](calculate_metrics/calc_picp_covid_pb.R)<br>`score_dataset()`, `picp_panel()`, `width_panel()` | [picp_covid_pb_overall.pdf](calculate_metrics/output/picp_covid_pb/picp_covid_pb_overall.pdf) |
| Figure 5: Real-bulk interval coverage and width | [calc_picp_realbulk.R](calculate_metrics/calc_picp_realbulk.R)<br>`grid_figure(MAIN_DATASETS)`, `picp_row()`, `width_row()` | [picp_width_realbulk_main.pdf](calculate_metrics/output/picp_realbulk/picp_width_realbulk_main.pdf) |
| Figure 6: QUASAR domain-adaptation ablation | [plot_quasar_adaptation_heatmap.R](methods_python/run_meth_realbulk/quasar_no_adapt/plot_quasar_adaptation_heatmap.R)<br>`celltype_metrics()`, `save_plot()`<br>Heatmap assembled in the script as `p`. | [realbulk_quasar_domain_adaptation_heatmap.pdf](methods_python/run_meth_realbulk/quasar_no_adapt/output/realbulk_quasar_domain_adaptation_heatmap.pdf) |
| Figure 7: Disease-associated composition changes | [plot_quasar_literature.R](literature_benchmark/plot_quasar_literature.R)<br>`panel_hiv_ratio()`, `panel_hiv_intervals()`, `panel_covid_severity()`, `panel_covid_intervals()` | [literature_validation_grid.pdf](literature_benchmark/output/literature_validation_grid.pdf) |
| Figure 8: R/Python prediction concordance and equivalence | [compare_r_python_otherbox.R](calculate_metrics/compare_r_python_otherbox.R)<br>`draw_figure()`, `truth_panel()`, `paired_panel()` | [r_python_comparison.pdf](calculate_metrics/output/r_python_comparison.pdf) |

## Supplementary figures

| Figure and analysis | Generating script and plotting code | Saved output |
|----|----|----|
| Figure S1: Similarity of reference cell-type expression | [plot_cov_correlation.R](other_plots/cov_correlation/plot_cov_correlation.R)<br>`celltype_mean_expression()`, `celltype_correlation()`, `plot_celltype_correlation()`<br>Functions in [cov_correlation_functions.R](other_plots/cov_correlation/cov_correlation_functions.R). | [cov_celltype_correlation.pdf](other_plots/cov_correlation/cov_celltype_correlation.pdf) |
| Figure S2: UMIs and detected genes per cell | [plot_cov_umi_per_celltype.R](other_plots/cov_umi_per_celltype/plot_cov_umi_per_celltype.R)<br>`cell_depth_table()`, `depth_summary()`, `plot_depth_panel()`<br>Functions in [cov_umi_functions.R](other_plots/cov_umi_per_celltype/cov_umi_functions.R). | [cov_umi_per_celltype.pdf](other_plots/cov_umi_per_celltype/cov_umi_per_celltype.pdf) |
| Figure S3: Prediction variability across random seeds | [supmaterial_1_demonstrate_uncertainty_ab.R](calculate_metrics/supmaterial_1_demonstrate_uncertainty_ab.R)<br>`index_method()`, `read_prediction()`<br>Plot assembled at script level as `p_a` / `figure_main`. | [uncertainty_plot.pdf](calculate_metrics/output/uncertainty_plot.pdf) |
| Figure S4: Known-function CI/PI simulation | [plot_exact_ci.R](run_ci_benchmark/plot_exact_ci.R)<br>`cover_with_zeros()`<br>Curves calculated in the script and assembled as `p_picp`, `p_width`, and `fig`. The manuscript figure uses the exact-function simulation. | [picp_width_ci_pi.pdf](run_ci_benchmark/output/picp_width_ci_pi.pdf) |
| Figure S5: Pseudobulk coverage by cell type | [calc_picp_covid_pb.R](calculate_metrics/calc_picp_covid_pb.R)<br>`picp_panel()` | [picp_covid_pb_per_celltype.pdf](calculate_metrics/output/picp_covid_pb/picp_covid_pb_per_celltype.pdf) |
| Figure S6: Coverage and width in the remaining real-bulk datasets | [calc_picp_realbulk.R](calculate_metrics/calc_picp_realbulk.R)<br>`grid_figure(SUPP_DATASETS)`, `picp_row()`, `width_row()` | [picp_width_realbulk_supplementary.pdf](calculate_metrics/output/picp_realbulk/picp_width_realbulk_supplementary.pdf) |
| Figure S7: Healthy-reference/COVID-19-target accuracy | [combine_results_mismatch.R](calculate_metrics/combine_results_mismatch.R)<br>`evaluate_all_methods()`, `plot_metrics_summary_grid()`<br>The plotting function is defined in [help_met.R](calculate_metrics/help_met.R). | [covid_summary_grid.pdf](methods_python/covid_healthy_mismatch/output/combined_matrix/covid_plots_19Nov2026/covid_summary_grid.pdf) |
| Figure S8: Overall coverage and width under condition mismatch | [calc_picp_covid_mismatch.R](calculate_metrics/calc_picp_covid_mismatch.R)<br>`picp_panel()`, `width_panel()` | [picp_covid_mismatch_overall.pdf](calculate_metrics/output/picp_covid_mismatch/picp_covid_mismatch_overall.pdf) |
| Figure S9: Coverage by cell type under condition mismatch | [calc_picp_covid_mismatch.R](calculate_metrics/calc_picp_covid_mismatch.R)<br>`picp_panel()` | [picp_covid_mismatch_per_celltype.pdf](calculate_metrics/output/picp_covid_mismatch/picp_covid_mismatch_per_celltype.pdf) |
| Figure S10: Interval width by cell type under condition mismatch | [calc_picp_covid_mismatch.R](calculate_metrics/calc_picp_covid_mismatch.R)<br>`width_panel()` | [width_covid_mismatch_per_celltype.pdf](calculate_metrics/output/picp_covid_mismatch/width_covid_mismatch_per_celltype.pdf) |
| Figure S11: Domain adaptation in the comparison methods | [plot_domain_adaptation_heatmap.R](methods_python/run_meth_realbulk/dissect_tape_baseline/plot_domain_adaptation_heatmap.R)<br>`celltype_metrics()`, `save_plot()`<br>Heatmap assembled in the script as `p`. | [realbulk_domain_adaptation_heatmap.pdf](methods_python/run_meth_realbulk/dissect_tape_baseline/output/realbulk_domain_adaptation_heatmap.pdf) |
| Figure S12: OmicsTweezer alignment-weight sweep | [generate_plot.R](methods_python/run_meth_realbulk/omics_ot_influence/generate_plot.R)<br>`pooled_metrics()`, `draw_figure()` | [omics_ot_sweep.pdf](methods_python/run_meth_realbulk/omics_ot_influence/output/figure/omics_ot_sweep.pdf) |
| Figure S13: Alignment effects on error variation and mean bias | [plot_alignment_decomposition.R](methods_python/run_meth_realbulk/dissect_tape_baseline/plot_alignment_decomposition.R)<br>`ggplot2::ggplot()`, `ggplot2::ggsave()`<br>Script-level panels `p_gain`, `p_spread`, and `p_levels`. First run [plot_domain_adaptation_difference.R](methods_python/run_meth_realbulk/dissect_tape_baseline/plot_domain_adaptation_difference.R) to create the per-sample differences CSV. | [realbulk_omicstweezer_alignment_decomposition.pdf](methods_python/run_meth_realbulk/dissect_tape_baseline/output/realbulk_omicstweezer_alignment_decomposition.pdf) |
| Figure S14: GSE107011 gene-attribution beeswarms | [quasar_xai_markers.R](methods_python/run_meth_realbulk/xai/quasar_xai_markers.R)<br>`dataset_figure()`, `beeswarm_panels()` | [GSE107011_xai_beeswarm_top20.pdf](methods_python/run_meth_realbulk/xai/figures/GSE107011_xai_beeswarm_top20.pdf) |
| Figure S15: GSE120502 gene-attribution beeswarms | [quasar_xai_markers.R](methods_python/run_meth_realbulk/xai/quasar_xai_markers.R)<br>`dataset_figure()`, `beeswarm_panels()` | [GSE120502_xai_beeswarm_top20.pdf](methods_python/run_meth_realbulk/xai/figures/GSE120502_xai_beeswarm_top20.pdf) |
| Figure S16: Marker recovery and attribution direction | [quasar_xai_markers.R](methods_python/run_meth_realbulk/xai/quasar_xai_markers.R)<br>`marker_heatmap()`, `recovery_panel()`<br>Panel A uses `value = "percentile"`, panel B uses `value = "effect"`, and panel C uses the recovery curves. | [xai_marker_benchmark.pdf](methods_python/run_meth_realbulk/xai/figures/xai_marker_benchmark.pdf) |
| Figure S17: Robustness to missing types, expression shifts, and rarity | [calc_metrics_plot.R](methods_python/missing_rare_permutation_test/calc_metrics_plot.R)<br>`plot_panel()`, `export_grid_plot()` | [grid_plot.pdf](methods_python/missing_rare_permutation_test/output/grid_plot.pdf) |
| Figure S18: Gene attributions in the disease cohorts | [plot_quasar_literature.R](literature_benchmark/plot_quasar_literature.R)<br>`beeswarm_pair()`, `beeswarm_data()` | [literature_shap_beeswarm.pdf](literature_benchmark/output/literature_shap_beeswarm.pdf) |
| Figure S19: R/Python differences relative to seed variability | [compare_r_python_seed_variability.R](calculate_metrics/compare_r_python_seed_variability.R)<br>`within_pairs()`, `cross_pairs()`, `styled_box()`, `draw_figure()` | [r_python_seed_var_plot.pdf](calculate_metrics/output/r_python_seed_var_plot.pdf) |
| Figure S20: R/Python cell-type-specific expression estimates | [compare_expression_r_python.R](calculate_metrics/compare_expression_r_python.R)<br>`draw_figure()`, `styled_box()` | No PDF in the active output folders.<br>Configured destination: `OUT_DIR/expression_r_python_comparison.pdf`, where `OUT_DIR = file.path(PROJ, "bulk_deconvolution/output/expression_r_impplots")`. |
| Figure S21: Runtime and memory scaling | [plot_runtime_ram.R](run_time_ram_usage/output/plot_runtime_ram.R)<br>`plot_runtime_ram()`, `curve_panel()`, `cost_panel()` | [runtime_ram_summary.pdf](run_time_ram_usage/output/runtime_ram_summary.pdf) |
| Figure S22: COVID-19 data-processing and benchmark workflow | [other_plots/](other_plots)<br>Workflow diagram. Source and export files are to be added here.<br>Related processing code is in [create_simdata/covid/](create_simdata/covid). | Not yet stored in this repository. |

Functions without a namespace are defined in the linked script unless a
helper file is named. Some scripts assemble plots directly rather than
exposing a plotting function. Their plot-object names are given above.
The PICP scripts call `quasar_picp_curve()` from the QUASAR code before
drawing coverage and width panels.

## Tables and supporting results

| Manuscript item | Source | Output or status |
|----|----|----|
| Additional file 1, Table S1: COVID-19 annotation harmonization | The cell-type recoding block in [01_train_test_split_cov.R](create_simdata/covid/01_train_test_split_cov.R) and the corresponding healthy-reference block in [01_generate_healthy_ref.R](create_simdata/covid_healthy_msmatch/01_generate_healthy_ref.R). | Annotation definitions are in the scripts. The formatted table is part of the supplementary document, with no separate table-export script in this repository. |
| Additional file 1, Table S2: PBMC reference annotation | `marker_sets`, `annotate_clusters()`, and `process_one()` in [new_process_sc_merge.R](create_simdata/process_real/new_process_sc_merge.R). | The formatted table is part of the supplementary document. The script saves processed references and diagnostic plots under its configured `ref_dir`. |
| Additional file 2: real-bulk per-cell-type Pearson correlation and RMSE | [compute_metrics_realbulk.R](calculate_metrics/compute_metrics_realbulk.R) generates [per_celltype_metrics.csv](methods_python/run_meth_realbulk/output/metrics_17Nov2026/tables/per_celltype_metrics.csv). | [per_celltype_pearson_rmse_top3.xlsx](methods_python/run_meth_realbulk/output/metrics_17Nov2026/tables/per_celltype_pearson_rmse_top3.xlsx). The workbook is stored here, but its formatting/export code is not present in this checkout. |
| Pseudobulk metric workbooks | `evaluate_method_dir()` / `evaluate_all_methods()` in the two COVID-19 aggregation scripts, with `combine_metrics_files()` in [help_met.R](calculate_metrics/help_met.R). | [Condition-matched per-method workbooks](methods_python/output/combined_matrix/per_method_11Nov2026), [mismatch per-method workbooks](methods_python/covid_healthy_mismatch/output/combined_matrix/per_method_19Nov2026), and the combined workbooks in their parent directories. |
| Gene-attribution results | `ranking_table()`, `marker_rank_table()`, `marker_summary()`, and `save_table()` in [quasar_xai_markers.R](methods_python/run_meth_realbulk/xai/quasar_xai_markers.R). | [xai_top50_genes.csv](methods_python/run_meth_realbulk/xai/tables/xai_top50_genes.csv), [xai_marker_ranks.csv](methods_python/run_meth_realbulk/xai/tables/xai_marker_ranks.csv), and [xai_marker_summary_all.csv](methods_python/run_meth_realbulk/xai/tables/xai_marker_summary_all.csv). |
| Runtime and memory summaries | `size_summary()` and `per_sample_cost()` in [plot_runtime_ram.R](run_time_ram_usage/output/plot_runtime_ram.R). | [runtime_ram_summary_by_size.csv](run_time_ram_usage/output/runtime_ram_summary_by_size.csv) and [runtime_ram_summary_per_sample_cost.csv](run_time_ram_usage/output/runtime_ram_summary_per_sample_cost.csv). Raw collected measurements are in [results/](run_time_ram_usage/output/results). |

## Output locations and reruns

The linked PDFs are the saved manuscript outputs in this repository.
Some were copied from the compute environment, so the configured
destination in a script can differ from the location of the saved PDF.
Companion PNG/TIFF files and metric tables are stored beside many of
these PDFs.

| Workflow | Destination when rerun |
|----|----|
| Condition-matched and mismatched accuracy | `OUT_ROOT/covid_plots_<date>/covid_summary_grid.pdf` and `OUT_ROOT/per_method_<date>/`. The saved manuscript runs use `11Nov2026` and `19Nov2026`, respectively. |
| Real-bulk accuracy | `methods_python/run_meth_realbulk/output/metrics_<date>/figures/` and `tables/`. The saved manuscript run uses `17Nov2026`. |
| Pseudobulk and real-bulk PICP | `PICP_OUT_DIR` selects the output directory. Each script defaults to the matching `calculate_metrics/output/picp_.../` folder in the original workstation checkout. |
| Known-function simulation | `plot_exact_ci.R` writes to `CI_RESULTS_DIR`. By default this is a `results_exact...` directory under `CI_DIR`. Set `CI_RESULTS_DIR` to the desired local output directory when reproducing Figure S4. |
| QUASAR real-bulk ablation | `QUASAR_ABLATION_DIR` selects predictions and `QUASAR_HEATMAP_OUT` selects the Figure 6 output directory. |
| Real-bulk attribution | `QUASAR_MODEL_DIR` selects saved fits. `XAI_OUT_DIR` contains `figures/` and `tables/`. |
| Robustness | `BENCH_EXPORT_ROOT/plots_<YYYY-MM-DD>/grid_plot.pdf`, with a numeric suffix for repeated exports on the same date. The saved manuscript copy is in `methods_python/missing_rare_permutation_test/output/`. |
| Disease cohorts | `LIT_OUT_DIR/figures/` and `LIT_OUT_DIR/tables/`. The manuscript copies are stored directly in `literature_benchmark/output/`. |
| R/Python expression comparison | `compare_expression_r_python.R` defines an HPC `PROJ` and `OUT_DIR`. Update those paths for a local run. Its PDF is not currently stored in the active output folders. |
| Runtime and memory | `TR_OUTPUT_ROOT/results/` receives collected measurements. `plot_runtime_ram.R` accepts the results directory as its first command-line argument and writes the figure and summary CSVs to its parent directory. |

Run each analysis only after configuring its input, QUASAR-source, and
output paths. Shell launchers submit SLURM jobs, while individual
plotting scripts require their saved inputs. The functions listed above
describe the code used for each figure, not independent commands that
can be called without loading the script inputs.

To rebuild this GitHub page after editing `README.Rmd`, run the
following from the repository root:

``` r
rmarkdown::render("README.Rmd", output_format = "github_document", output_file = "README.md")
```

The same render call is in [utils/readmd.R](utils/readmd.R). Rendering
this README executes only its setup chunk. It does not run
deconvolution, submit jobs, or regenerate manuscript figures.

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
