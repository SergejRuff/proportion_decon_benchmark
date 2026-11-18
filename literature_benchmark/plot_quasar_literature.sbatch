#!/bin/bash
#SBATCH --job-name=plot_quasar_literature
#SBATCH --partition=standard96s:shared
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=32G
#SBATCH --time=01:00:00
#SBATCH --output=/dev/null
#SBATCH --error=/dev/null

# Plots for the literature validation; run after run_quasar_literature.sbatch has finished:
#   sbatch plot_quasar_literature.sbatch
# or chain it:  sbatch --dependency=afterok:<JOBID> plot_quasar_literature.sbatch
# Uses the r-torch container when it has ggplot2 + patchwork, otherwise the Rscript on PATH.

set -euo pipefail

PROJ=/mnt/ceph-hdd/cold/nhr_ni_starter_26854
CODE=${PROJ}/bulk_deconvolution/proportion_decon_benchmark/literature_benchmark
SIF=${PROJ}/bulk_deconvolution/code/container/r-torch.sif
LOGDIR=${CODE}/slurm_logs
mkdir -p "${LOGDIR}"

LOG=${LOGDIR}/${SLURM_JOB_NAME:-plot_quasar_literature}-${SLURM_JOB_ID:-manual}.log
exec > "${LOG}" 2>&1

echo "Job:     ${SLURM_JOB_NAME:-plot_quasar_literature} (${SLURM_JOB_ID:-manual})"
echo "Node:    $(hostname)"
echo "Started: $(date)"

CHECK='quit(status = as.integer(!all(vapply(c("ggplot2", "patchwork", "scales"), requireNamespace, logical(1), quietly = TRUE))))'

module load apptainer 2>/dev/null || true
if command -v apptainer >/dev/null 2>&1 && [[ -f "${SIF}" ]] && \
   apptainer exec --bind "${PROJ}:${PROJ}" "${SIF}" Rscript -e "${CHECK}"; then
  echo "Running inside ${SIF}"
  apptainer exec --bind "${PROJ}:${PROJ}" --pwd "${CODE}" "${SIF}" \
    env -u BASH_ENV bash --noprofile --norc -c "Rscript plot_quasar_literature.R"
elif command -v Rscript >/dev/null 2>&1 && Rscript -e "${CHECK}"; then
  echo "Running with $(command -v Rscript)"
  cd "${CODE}"
  Rscript plot_quasar_literature.R
else
  echo "ERROR: no R with ggplot2, patchwork and scales found (container or PATH)" >&2
  exit 1
fi

echo "Finished: $(date)"
