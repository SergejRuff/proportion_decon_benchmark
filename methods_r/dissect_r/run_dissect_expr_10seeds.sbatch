#!/bin/bash
#SBATCH --job-name=dissect_expr_py_10seeds
#SBATCH --partition=grete:shared
#SBATCH --gpus=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=16
#SBATCH --time=48:00:00
#SBATCH --array=0-9
#SBATCH --output=/dev/null
#SBATCH --error=/dev/null

set -euo pipefail

PROJ=/mnt/ceph-hdd/cold/nhr_ni_starter_26854
CODE=${PROJ}/bulk_deconvolution/proportion_decon_benchmark/methods_python
SIF=${PROJ}/bulk_deconvolution/code/container/deconv-gpu.sif

OUTPUT_ROOT=${PROJ}/bulk_deconvolution/output/dissect_cov_10seeds_expr
LOG_DIR=${OUTPUT_ROOT}/slurm_logs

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

module load cuda apptainer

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
import tensorflow as tf
print("TensorFlow:", tf.__version__)
gpus = tf.config.list_physical_devices("GPU")
print("GPUs visible:", len(gpus))
for gpu in gpus:
    print("  ", gpu)

import scanpy, anndata, scipy
print("scanpy:", scanpy.__version__)
print("anndata:", anndata.__version__)
print("scipy:", scipy.__version__)

import dissect
print("dissect importable")
PY_CHECK

        python -u run_dissect_expr_10seeds.py
    '

echo "Finished: $(date)"
