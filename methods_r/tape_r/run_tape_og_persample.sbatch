#!/bin/bash
#SBATCH --job-name=tape_expr_prop_persample
#SBATCH --partition=grete:shared
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=16
#SBATCH --gpus=A100:1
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
echo "CUDA devices: ${CUDA_VISIBLE_DEVICES:-not set}"

module load cuda/12.6.2 apptainer

apptainer exec --nv \
    --bind "${PROJ}:${PROJ}" \
    --env SLURM_ARRAY_TASK_ID="${SLURM_ARRAY_TASK_ID}" \
    --pwd "${CODE}" \
    "${SIF}" \
    bash -lc '
        set -euo pipefail

        echo "Inside container"
        echo "Working directory: $(pwd)"
        echo "Python: $(which python)"
        python --version
        echo "SLURM_ARRAY_TASK_ID: ${SLURM_ARRAY_TASK_ID}"

        python - <<PY_CHECK
import torch
print("PyTorch version:", torch.__version__)
print("CUDA available:", torch.cuda.is_available())
if torch.cuda.is_available():
    print("CUDA device:", torch.cuda.get_device_name(0))
PY_CHECK

        python -u run_tape_10seed_per_sample.py
    '

echo "Finished: $(date)"
