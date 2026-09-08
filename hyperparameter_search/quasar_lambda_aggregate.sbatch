#!/bin/bash
#SBATCH --job-name=quasar_ev_lambda_agg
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
LOGDIR=${PROJ}/bulk_deconvolution/output/quasar_ev_lambda

mkdir -p "${LOGDIR}"

LOG=${LOGDIR}/${SLURM_JOB_NAME}-${SLURM_JOB_ID}.log
exec > "${LOG}" 2>&1

module load apptainer

echo "Job:       ${SLURM_JOB_NAME} (${SLURM_JOB_ID})"
echo "Node:      $(hostname)"
echo "Started:   $(date)"
echo "-------------------------------------------------------------------"

apptainer exec \
  --bind "${PROJ}:${PROJ}" \
  --pwd "${CODE}" \
  "${SIF}" \
  bash -lc "Rscript quasar_ev_lambda-hyperparameter.R aggregate"

echo "-------------------------------------------------------------------"
echo "Finished:  $(date)"
