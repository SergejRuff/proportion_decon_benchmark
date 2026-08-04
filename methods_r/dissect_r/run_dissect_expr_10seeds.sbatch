#!/bin/bash
#SBATCH --job-name=dissect_expr_py_10seeds
#SBATCH --partition=grete:shared
#SBATCH --gpus=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=16
#SBATCH --time=48:00:00
#SBATCH --array=0-9
#SBATCH --mem=180G
#SBATCH --output=/dev/null
#SBATCH --error=/dev/null

set -euo pipefail

PROJ=/mnt/ceph-hdd/cold/nhr_ni_starter_26854
CODE=${PROJ}/bulk_deconvolution/proportion_decon_benchmark/methods_r/dissect_r
SIF=${PROJ}/bulk_deconvolution/code/container/deconv-gpu.sif
DISSECT_SRC=${PROJ}/bulk_deconvolution/DISSECT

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
echo "DISSECT src:  ${DISSECT_SRC}"
echo "Output root:  ${OUTPUT_ROOT}"
echo "CUDA devices: ${CUDA_VISIBLE_DEVICES:-not set}"

if [ ! -f "${DISSECT_SRC}/dissect/__init__.py" ]; then
    echo "ERROR: ${DISSECT_SRC}/dissect/__init__.py not found."
    echo "PYTHONPATH must point at the directory containing the dissect package."
    ls -la "${DISSECT_SRC}" || true
    exit 1
fi

module load cuda apptainer

apptainer exec --nv \
--bind "${PROJ}:${PROJ}" \
--env SLURM_ARRAY_TASK_ID="${SLURM_ARRAY_TASK_ID}" \
--env PYTHONPATH="${DISSECT_SRC}" \
--pwd "${CODE}" \
"${SIF}" \
bash -c '
        set -euo pipefail

        echo "Inside container"
        echo "Working directory: $(pwd)"
        echo "Python: $(which python)"
        python --version
        echo "PYTHONPATH: ${PYTHONPATH}"
        echo "SLURM_ARRAY_TASK_ID: ${SLURM_ARRAY_TASK_ID}"

        python - <<PY_CHECK
import tensorflow as tf
print("TensorFlow:", tf.__version__)
gpus = tf.config.list_physical_devices("GPU")
print("GPUs visible:", len(gpus))
for gpu in gpus:
    print("  ", gpu)

import importlib.metadata as md
for pkg in ("scanpy", "anndata", "scipy"):
    print(f"{pkg}:", md.version(pkg))

import dissect.dissect_expr as m
print("dissect loaded from:", m.__file__)
PY_CHECK

        python -u run_dissect_expr_10seeds.py
    '

echo "Finished: $(date)"