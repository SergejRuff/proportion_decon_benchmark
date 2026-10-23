#!/bin/bash
#SBATCH --job-name=scaden_10seeds
#SBATCH --partition=large96s
#SBATCH --cpus-per-task=16
#SBATCH --ntasks=1
#SBATCH --time=48:00:00
#SBATCH --array=0-9
#SBATCH --output=slurm_logs/%x-%A_%a.out
#SBATCH --error=slurm_logs/%x-%A_%a.err
# Optional extras — uncomment if needed:
##SBATCH --mem=64G
##SBATCH --mail-type=END,FAIL
##SBATCH --mail-user=sergej.ruff@tiho-hannover.de

set -euo pipefail

# ---------------------------------------------------------------------------
# Paths
# ---------------------------------------------------------------------------
CODE=/mnt/ceph-hdd/cold/nhr_ni_starter_26854/bulk_deconvolution/proportion_decon_benchmark/methods_r/scaden_r_implementation
SIF=/mnt/ceph-hdd/cold/nhr_ni_starter_26854/bulk_deconvolution/code/container/deconv-gpu.sif
PROJ=/mnt/ceph-hdd/cold/nhr_ni_starter_26854

# ---------------------------------------------------------------------------
# Environment
# ---------------------------------------------------------------------------
module load apptainer

echo "Job:        ${SLURM_JOB_NAME} (${SLURM_JOB_ID})"
echo "Array task: ${SLURM_ARRAY_TASK_ID}"
echo "Node:       $(hostname)"
echo "Device: CPU"
echo "CPUs:       ${SLURM_CPUS_PER_TASK}"
echo "Started:    $(date)"
echo "Code:       ${CODE}"
echo "Container:  ${SIF}"
echo "-------------------------------------------------------------------"

# ---------------------------------------------------------------------------
# Run Scaden
# ---------------------------------------------------------------------------
apptainer exec \
  --bind "${PROJ}:${PROJ}" \
  --pwd "${CODE}" \
  --env CUDA_VISIBLE_DEVICES=-1 \
  --env SLURM_ARRAY_TASK_ID="${SLURM_ARRAY_TASK_ID}" \
  --env OMP_NUM_THREADS="${SLURM_CPUS_PER_TASK}" \
  --env MKL_NUM_THREADS="${SLURM_CPUS_PER_TASK}" \
  --env OPENBLAS_NUM_THREADS="${SLURM_CPUS_PER_TASK}" \
  --env TF_NUM_INTRAOP_THREADS="${SLURM_CPUS_PER_TASK}" \
  --env TF_NUM_INTEROP_THREADS=1 \
  "${SIF}" \
  /opt/conda/envs/deconv/bin/python -u scaden_10seed_og.py

exit_code=$?

echo "-------------------------------------------------------------------"
echo "Finished:   $(date)"
echo "Exit code:  ${exit_code}"

exit "${exit_code}"
