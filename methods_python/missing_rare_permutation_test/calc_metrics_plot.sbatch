#!/bin/bash
#SBATCH --job-name=mrp_metrics_plot
#SBATCH --partition=standard96s:shared
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=32G
#SBATCH --time=01:00:00
#SBATCH --output=/dev/null
#SBATCH --error=/dev/null

# Metrics + grid plot of the missing / rare / shift benchmark, directly on the HPC output.
#   sbatch calc_metrics_plot.sbatch
# Plots: /mnt/ceph-hdd/cold/nhr_ni_starter_26854/bulk_deconvolution/output/missing_rare_permutation_v2/metrics_plots/plots_<date>/
# Uses the r-torch container when it has the plotting packages, otherwise the Rscript on PATH.

set -euo pipefail

PROJ=/mnt/ceph-hdd/cold/nhr_ni_starter_26854
CODE=${PROJ}/bulk_deconvolution/proportion_decon_benchmark/methods_python/missing_rare_permutation_test
SIF=${PROJ}/bulk_deconvolution/code/container/r-torch.sif
LOGDIR=${CODE}/slurm_logs/metrics
mkdir -p "${LOGDIR}"

LOG=${LOGDIR}/${SLURM_JOB_NAME:-mrp_metrics_plot}-${SLURM_JOB_ID:-manual}.log
exec > "${LOG}" 2>&1

echo "Job:     ${SLURM_JOB_NAME:-mrp_metrics_plot} (${SLURM_JOB_ID:-manual})"
echo "Node:    $(hostname)"
echo "Started: $(date)"

CHECK='quit(status = as.integer(!all(vapply(c("ggplot2", "dplyr", "tidyr", "patchwork"), requireNamespace, logical(1), quietly = TRUE))))'

module load apptainer 2>/dev/null || true
if command -v apptainer >/dev/null 2>&1 && [[ -f "${SIF}" ]] && \
   apptainer exec --bind "${PROJ}:${PROJ}" "${SIF}" Rscript -e "${CHECK}"; then
  echo "Running inside ${SIF}"
  apptainer exec --bind "${PROJ}:${PROJ}" --pwd "${CODE}" "${SIF}" \
    env -u BASH_ENV bash --noprofile --norc -c "Rscript calc_metrics_plot.R"
elif command -v Rscript >/dev/null 2>&1 && Rscript -e "${CHECK}"; then
  echo "Running with $(command -v Rscript)"
  cd "${CODE}"
  Rscript calc_metrics_plot.R
else
  echo "ERROR: no R with ggplot2, dplyr, tidyr and patchwork found (container or PATH)" >&2
  exit 1
fi

echo "Finished: $(date)"
