#!/bin/bash
#SBATCH --job-name=tape_expr_prop_persample
#SBATCH --partition=large96s
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=16
#SBATCH --time=48:00:00
#SBATCH --array=0-9
#SBATCH --output=/dev/null
#SBATCH --error=/dev/null

set -euo pipefail

PROJ=/mnt/ceph-hdd/cold/nhr_ni_starter_26854
CODE=${PROJ}/bulk_deconvolution/proportion_decon_benchmark/methods_r/tape_r
SIF=${PROJ}/bulk_deconvolution/code/container/deconv-gpu.sif

OUTPUT_ROOT=${PROJ}/bulk_deconvolution/output/tape_cov_10seeds_expr_prop
LOG_DIR=${OUTPUT_ROOT}/slurm_logs/per_sample

mkdir -p "${OUTPUT_ROOT}" "${LOG_DIR}"

LOG_BASE=${SLURM_JOB_NAME}-${SLURM_ARRAY_JOB_ID}_${SLURM_ARRAY_TASK_ID}
exec > >(tee -a "${LOG_DIR}/${LOG_BASE}.out") \
    2> >(tee -a "${LOG_DIR}/${LOG_BASE}.err" >&2)

echo "Array job:    ${SLURM_ARRAY_JOB_ID}"
echo "Task ID:      ${SLURM_ARRAY_TASK_ID}"
echo "Node:         $(hostname)"
echo "Started:      $(date)"
echo "Code:         ${CODE}"
echo "Container:    ${SIF}"
echo "Output root:  ${OUTPUT_ROOT}"
echo "Device: CPU"

module load apptainer

apptainer exec \
  --bind "${PROJ}:${PROJ}" \
  --pwd "${CODE}" \
  --env CUDA_VISIBLE_DEVICES=-1 \
  --env SLURM_ARRAY_TASK_ID="${SLURM_ARRAY_TASK_ID}" \
  --env OMP_NUM_THREADS="${SLURM_CPUS_PER_TASK}" \
  --env MKL_NUM_THREADS="${SLURM_CPUS_PER_TASK}" \
  --env OPENBLAS_NUM_THREADS="${SLURM_CPUS_PER_TASK}" \
  "${SIF}" \
  env -u BASH_ENV bash --noprofile --norc -s <<'CONTAINER_SCRIPT'
set -euo pipefail
CONTAINER_PYTHON=/opt/conda/envs/deconv/bin/python

echo "Inside container"
echo "Python: ${CONTAINER_PYTHON}"
echo "SLURM_ARRAY_TASK_ID=${SLURM_ARRAY_TASK_ID}"
"${CONTAINER_PYTHON}" --version
"${CONTAINER_PYTHON}" - <<'PY_CHECK'
import torch
print("PyTorch version:", torch.__version__)
print("CUDA available:", torch.cuda.is_available())
print("Device selected:", "cuda" if torch.cuda.is_available() else "cpu")
PY_CHECK

"${CONTAINER_PYTHON}" -u run_tape_10seed_per_sample.py
CONTAINER_SCRIPT

echo "Finished: $(date)"
