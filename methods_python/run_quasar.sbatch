#!/bin/bash
#SBATCH --job-name=quasar_covid
#SBATCH --partition=grete:shared
#SBATCH --gpus=1
#SBATCH --cpus-per-task=16
#SBATCH --ntasks=1
#SBATCH --time=08:00:00
#SBATCH --output=slurm_logs/%x-%j.out
#SBATCH --error=slurm_logs/%x-%j.err

set -euo pipefail

# ---------------------------------------------------------------------
# Paths
# ---------------------------------------------------------------------
PROJ=/mnt/ceph-hdd/cold/nhr_ni_starter_26854
CODE=${PROJ}/bulk_deconvolution/proportion_decon_benchmark/methods_python
SIF=${PROJ}/bulk_deconvolution/code/container/r-torch.sif

SCRIPT=${CODE}/quasar_run.R

# ---------------------------------------------------------------------
# Setup
# ---------------------------------------------------------------------
mkdir -p ${CODE}/slurm_logs

echo "Job started on: $(hostname)"
echo "Date: $(date)"
echo "CUDA_VISIBLE_DEVICES=${CUDA_VISIBLE_DEVICES:-unset}"
echo "SIF=${SIF}"
echo "SCRIPT=${SCRIPT}"

module load cuda || true

# ---------------------------------------------------------------------
# GPU check inside container
# ---------------------------------------------------------------------
apptainer exec --nv \
  --bind ${PROJ}:${PROJ} \
  ${SIF} \
  Rscript -e 'library(torch); cat("torch CUDA available:", cuda_is_available(), "\n"); if (cuda_is_available()) print(cuda_device_count())'

# ---------------------------------------------------------------------
# Run Quasar
# ---------------------------------------------------------------------
apptainer exec --nv \
  --bind ${PROJ}:${PROJ} \
  ${SIF} \
  bash -lc "cd ${CODE} && Rscript ${SCRIPT}"

echo "Job finished on: $(date)"