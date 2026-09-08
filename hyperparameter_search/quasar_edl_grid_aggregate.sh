#!/bin/bash
#SBATCH --job-name=quasar_edl_grid_agg
#SBATCH --partition=standard96:shared
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=32G
#SBATCH --time=01:00:00
#SBATCH --output=/dev/null
#SBATCH --error=/dev/null

set -euo pipefail

PROJ=/mnt/ceph-hdd/cold/nhr_ni_starter_26854
CODE=${PROJ}/bulk_deconvolution/proportion_decon_benchmark/hyperparameter_search
SIF=${PROJ}/bulk_deconvolution/code/container/r-torch.sif
LOGDIR=${PROJ}/bulk_deconvolution/output/quasar_edl_grid/logs

mkdir -p "${LOGDIR}"

LOG=${LOGDIR}/${SLURM_JOB_NAME}-${SLURM_JOB_ID}.log
exec > "${LOG}" 2>&1

module load apptainer

# Must match the run job, otherwise the grid is rebuilt with different levels
# and the tags will not line up with the result files on disk.
export QUASAR_GRID_MODE=${QUASAR_GRID_MODE:-screen}
export QUASAR_EDL_OUTPUT=${PROJ}/bulk_deconvolution/output/quasar_edl_grid
export QUASAR_NOMINAL=${QUASAR_NOMINAL:-0.95,0.90,0.80}
export QUASAR_COVERAGE_TOL=${QUASAR_COVERAGE_TOL:-0.02}
export QUASAR_N_EPOCHS=${QUASAR_N_EPOCHS:-80}
export QUASAR_N_ENSEMBLE=${QUASAR_N_ENSEMBLE:-3}

echo "Job:       ${SLURM_JOB_NAME} (${SLURM_JOB_ID})"
echo "Node:      $(hostname)"
echo "Started:   $(date)"
echo "-------------------------------------------------------------------"

apptainer exec \
  --bind "${PROJ}:${PROJ}" \
  --pwd "${CODE}" \
  "${SIF}" \
  bash -lc "Rscript quasar_edl_grid.R aggregate"

echo "-------------------------------------------------------------------"
echo "Finished:  $(date)"
