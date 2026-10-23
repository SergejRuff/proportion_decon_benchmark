#!/bin/bash
#SBATCH --job-name=tape_cov_mismatch
#SBATCH --partition=large96s
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=16
#SBATCH --time=48:00:00
#SBATCH --array=0-9
#SBATCH --output=/dev/null
#SBATCH --error=/dev/null

set -euo pipefail

PROJ=/mnt/ceph-hdd/cold/nhr_ni_starter_26854
CODE=${PROJ}/bulk_deconvolution/proportion_decon_benchmark/methods_python/covid_healthy_mismatch
SIF=${PROJ}/bulk_deconvolution/code/container/deconv-gpu.sif

OUTPUT_ROOT=${PROJ}/bulk_deconvolution/output/tape_cov_mismatch_results
LOG_DIR=${OUTPUT_ROOT}/slurm_logs

mkdir -p "${OUTPUT_ROOT}" "${LOG_DIR}"

LOG_BASE=${SLURM_JOB_NAME}-${SLURM_ARRAY_JOB_ID}_${SLURM_ARRAY_TASK_ID}
exec > >(tee -a "${LOG_DIR}/${LOG_BASE}.out") \
     2> >(tee -a "${LOG_DIR}/${LOG_BASE}.err" >&2)

echo "Array job:  ${SLURM_ARRAY_JOB_ID}"
echo "Task ID:    ${SLURM_ARRAY_TASK_ID}"
echo "Node:       $(hostname)"
echo "Started:    $(date)"
echo "Code:       ${CODE}"
echo "Container:  ${SIF}"
echo "Output:     ${OUTPUT_ROOT}"
echo "CUDA:       ${CUDA_VISIBLE_DEVICES:-not set}"

#module load cuda/12.6.2 apptainer
module load apptainer
# apptainer exec --nv
apptainer exec  \
  --bind "${PROJ}:${PROJ}" \
  --env SLURM_ARRAY_TASK_ID="${SLURM_ARRAY_TASK_ID}" \
  --pwd "${CODE}" \
  "${SIF}" \
  env -u BASH_ENV bash --noprofile --norc -c '
        set -euo pipefail

        # Select the container environment without sourcing host startup files.
        CONTAINER_PYTHON=/opt/conda/envs/deconv/bin/python

        echo "Inside container"
        echo "Python: ${CONTAINER_PYTHON}"
        "${CONTAINER_PYTHON}" --version

        "${CONTAINER_PYTHON}" - <<PY_CHECK
import torch
print("PyTorch:", torch.__version__)
print("CUDA available:", torch.cuda.is_available())
if torch.cuda.is_available():
    print("CUDA device:", torch.cuda.get_device_name(0))
PY_CHECK

        "${CONTAINER_PYTHON}" -u tape_healthy.py
    '

echo "Finished: $(date)"
