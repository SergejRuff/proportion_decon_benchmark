#!/bin/bash
#SBATCH --job-name=scaden_realdata
#SBATCH --partition=grete:shared
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=16
#SBATCH --time=48:00:00
#SBATCH --array=0-7
#SBATCH --output=/dev/null
#SBATCH --error=/dev/null

set -euo pipefail

# Set TRUE to replace existing results; also accepts OVERWRITE=TRUE sbatch ...
export OVERWRITE="${OVERWRITE:-FALSE}"

CODE=/mnt/ceph-hdd/cold/nhr_ni_starter_26854/bulk_deconvolution/proportion_decon_benchmark/methods_python/run_meth_realbulk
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
  --pwd "${CODE}" \
  "${SIF}" \
  /opt/conda/envs/deconv/bin/python -u scaden_realbulk.py "${SLURM_ARRAY_TASK_ID}"

echo "-------------------------------------------------------------------"
echo "Finished:   $(date)"
