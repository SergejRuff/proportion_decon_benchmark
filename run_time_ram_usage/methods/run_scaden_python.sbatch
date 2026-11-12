#!/bin/bash

#SBATCH --job-name=scaden_py_time_ram
#SBATCH --partition=grete:shared,grete-h100:shared
#SBATCH --gpus=1
#SBATCH --exclude=ggpu[135-136]
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --time=01:00:00
#SBATCH --array=0-59%8
#SBATCH --output=/dev/null
#SBATCH --error=/dev/null

# HIV pseudobulks (train 100 ... 20,000, test 10 ... 5,000), 3 repeats with different seeds:
#   TRAINING-SIZE : train size varies, test fixed at 1,000
#   TEST-SIZE     : test size varies, train fixed at 5,000
# tasks 0-19 are repeat 1 of all 20 conditions, 20-39 repeat 2, 40-59 repeat 3
# ("python methods/scaden_py_time_ram.py list" prints the table)
#
# Runs in the Scaden venv (TensorFlow 2.15.1) on the GPU, without the container.
# REQUIRE_GPU=TRUE (default) stops the task if TensorFlow sees no GPU, so no run
# is silently timed on the CPU.

set -uo pipefail

# Default TRUE: replace existing measurements. OVERWRITE=FALSE keeps completed runs.
export OVERWRITE="${OVERWRITE:-TRUE}"
REQUIRE_GPU="${REQUIRE_GPU:-TRUE}"
export REQUIRE_GPU


# =============================================================================
# Paths
# =============================================================================

PROJ=/mnt/ceph-hdd/cold/nhr_ni_starter_26854
ENVS=${PROJ}/bulk_deconvolution/venvs
PYTHON=${ENVS}/scaden/bin/python

CODE=${PROJ}/bulk_deconvolution/proportion_decon_benchmark/run_time_ram_usage

OUTPUT_ROOT="${TR_OUTPUT_ROOT:-${CODE}/output/hiv/size_scaling_v2}/scaden_python"

LOG_DIR=${OUTPUT_ROOT}/slurm_logs

mkdir -p "${OUTPUT_ROOT}" "${LOG_DIR}"


# =============================================================================
# Logging
# =============================================================================

LOG_BASE=${SLURM_JOB_NAME}-${SLURM_ARRAY_JOB_ID}-${SLURM_ARRAY_TASK_ID}

exec > >(tee -a "${LOG_DIR}/${LOG_BASE}.out") \
     2> >(tee -a "${LOG_DIR}/${LOG_BASE}.err" >&2)


# =============================================================================
# Scratch directory (Python uses $TMPDIR/scaden_py_time_ram)
# =============================================================================

if [[ -z "${TMPDIR:-}" || ! -d "${TMPDIR}" || ! -w "${TMPDIR}" ]]; then
    TMPDIR="/tmp/${USER}_${SLURM_ARRAY_JOB_ID}_${SLURM_ARRAY_TASK_ID}"
    mkdir -p "${TMPDIR}"
fi
export TMPDIR

export OMP_NUM_THREADS="${SLURM_CPUS_PER_TASK:-1}"
export MKL_NUM_THREADS="${SLURM_CPUS_PER_TASK:-1}"
export OPENBLAS_NUM_THREADS="${SLURM_CPUS_PER_TASK:-1}"
export SCADEN_EPOCHS="${SCADEN_EPOCHS:-}"
export SCADEN_NUM_STEPS="${SCADEN_NUM_STEPS:-5000}"
export SCADEN_KEEP_WORK="${SCADEN_KEEP_WORK:-0}"
export TF_CPP_MIN_LOG_LEVEL="${TF_CPP_MIN_LOG_LEVEL:-2}"

echo "Overwrite existing measurements: ${OVERWRITE}"
echo "Job:        ${SLURM_JOB_NAME} (${SLURM_ARRAY_JOB_ID} task ${SLURM_ARRAY_TASK_ID})"
echo "Node:       $(hostname)"
echo "GPU(s):     ${CUDA_VISIBLE_DEVICES:-none}"
echo "CPUs:       ${SLURM_CPUS_PER_TASK:-unset}"
echo "Started:    $(date)"
echo "Code:       ${CODE}"
echo "Python:     ${PYTHON}"
echo "Scratch:    ${TMPDIR}"
echo "-------------------------------------------------------------------"

if [[ "${CUDA_VISIBLE_DEVICES:-}" == MIG-* ]]; then
  echo "ERROR: got a MIG slice (${CUDA_VISIBLE_DEVICES}), not a full GPU; resubmit so the job lands on a full A100 or H100" >&2
  exit 1
fi

[[ -x "${PYTHON}" ]] || { echo "ERROR: Scaden venv not found: ${PYTHON}" >&2; exit 1; }

nvidia-smi || true


# =============================================================================
# GPU check
# =============================================================================

"${PYTHON}" -u - <<'PY_CHECK'
import os, sys
import tensorflow as tf
gpus = tf.config.list_physical_devices("GPU")
print("TensorFlow:", tf.__version__)
print("Visible GPUs:", gpus)
if not gpus and os.environ.get("REQUIRE_GPU", "TRUE").upper() == "TRUE":
    sys.exit("ERROR: TensorFlow sees no GPU; refusing to time Scaden on the CPU (set REQUIRE_GPU=FALSE to allow)")
PY_CHECK
check_code=$?
if ((check_code != 0)); then
  echo "GPU check failed (exit ${check_code}); stopping." >&2
  exit "${check_code}"
fi


# =============================================================================
# Run Scaden benchmark
# =============================================================================

cd "${CODE}" || exit 1

"${PYTHON}" -u methods/scaden_py_time_ram.py "${SLURM_ARRAY_TASK_ID}"

exit_code=$?


# =============================================================================
# Finish
# =============================================================================

echo "-------------------------------------------------------------------"
echo "Finished:   $(date)"
echo "Exit code:  ${exit_code}"
echo
echo "Measurements written:"

ls -la "${OUTPUT_ROOT}"/*.txt 2>/dev/null || true

exit "${exit_code}"
