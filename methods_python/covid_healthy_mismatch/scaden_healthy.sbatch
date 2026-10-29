#!/bin/bash
#SBATCH --job-name=scaden_mismatch_covid
#SBATCH --partition=grete:shared,grete-h100:shared
#SBATCH --gpus=1
# One full A100 or H100 per task; keep the GPU request with these partitions.
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --time=01:00:00
#SBATCH --array=0-9
#SBATCH --output=/dev/null
#SBATCH --error=/dev/null

set -euo pipefail

# Set TRUE to replace existing results; also accepts OVERWRITE=TRUE sbatch ...
export OVERWRITE="${OVERWRITE:-FALSE}"

# Keep numerical-library threads within the CPU allocation.
export OMP_NUM_THREADS="${SLURM_CPUS_PER_TASK:-1}"
export MKL_NUM_THREADS="${SLURM_CPUS_PER_TASK:-1}"
export OPENBLAS_NUM_THREADS="${SLURM_CPUS_PER_TASK:-1}"
export NUMEXPR_NUM_THREADS="${SLURM_CPUS_PER_TASK:-1}"
export TF_NUM_INTRAOP_THREADS="${SLURM_CPUS_PER_TASK:-1}"
export TF_NUM_INTEROP_THREADS=1

CODE=/mnt/ceph-hdd/cold/nhr_ni_starter_26854/bulk_deconvolution/proportion_decon_benchmark/methods_python/covid_healthy_mismatch
SIF=/mnt/ceph-hdd/cold/nhr_ni_starter_26854/bulk_deconvolution/code/container/deconv-gpu.sif
PROJ=/mnt/ceph-hdd/cold/nhr_ni_starter_26854
LOGDIR=${CODE}/slurm_logs

mkdir -p "${LOGDIR}"

LOG=${LOGDIR}/${SLURM_JOB_NAME}-${SLURM_ARRAY_JOB_ID}_${SLURM_ARRAY_TASK_ID}.log
exec > "${LOG}" 2>&1

module load cuda/12.6.2 apptainer

echo "Overwrite existing results: ${OVERWRITE}"
echo "Job:        ${SLURM_JOB_NAME} (${SLURM_ARRAY_JOB_ID}_${SLURM_ARRAY_TASK_ID})"
echo "Node:       $(hostname)"
echo "GPU(s):     ${CUDA_VISIBLE_DEVICES:-none}"
echo "CPUs:       ${SLURM_CPUS_PER_TASK}"
echo "Array task: ${SLURM_ARRAY_TASK_ID}"
echo "Started:    $(date)"
echo "Code:       ${CODE}"
echo "Container:  ${SIF}"
echo "-------------------------------------------------------------------"

nvidia-smi || true
apptainer exec --nv \
  --bind "${PROJ}:${PROJ}" \
  --env OVERWRITE="${OVERWRITE}" \
  --env OMP_NUM_THREADS="${OMP_NUM_THREADS}" \
  --env MKL_NUM_THREADS="${MKL_NUM_THREADS}" \
  --env OPENBLAS_NUM_THREADS="${OPENBLAS_NUM_THREADS}" \
  --env NUMEXPR_NUM_THREADS="${NUMEXPR_NUM_THREADS}" \
  --env TF_NUM_INTRAOP_THREADS="${TF_NUM_INTRAOP_THREADS}" \
  --env TF_NUM_INTEROP_THREADS="${TF_NUM_INTEROP_THREADS}" \
  --pwd "${CODE}" \
  "${SIF}" \
  /opt/conda/envs/deconv/bin/python -u scaden_healthy.py "${SLURM_ARRAY_TASK_ID}"

echo "-------------------------------------------------------------------"
echo "Finished:   $(date)"
