#!/bin/bash

#SBATCH --job-name=dissect_time_ram
#SBATCH --partition=grete:shared,grete-h100:shared
#SBATCH --gpus=1
#SBATCH --exclude=ggpu[135-136]
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=16
#SBATCH --time=03:00:00
#SBATCH --array=0-59%8
#SBATCH --output=/dev/null
#SBATCH --error=/dev/null

# HIV pseudobulks (train 100 ... 20,000, test 10 ... 5,000), 3 repeats with different seeds:
#   TRAINING-SIZE : train size varies, test fixed at 1,000
#   TEST-SIZE     : test size varies, train fixed at 5,000
# tasks 0-19 are repeat 1 of all 20 conditions, 20-39 repeat 2, 40-59 repeat 3
#
# sbatch run_dissect_python_time.sbatch
# DISSECT_PHASE=train   sbatch run_dissect_python_time.sbatch
# DISSECT_PHASE=predict sbatch run_dissect_python_time.sbatch
#
# Runs in the DISSECT venv (TensorFlow 2.7) on the GPU, without the container,
# with CUDA 11.8 and cuDNN 8.9.7 for CUDA 11 from the module system.
# REQUIRE_GPU=TRUE (default) stops the task if TensorFlow sees no GPU, so no run
# is silently timed on the CPU.

set -uo pipefail

# Default TRUE: replace existing measurements. OVERWRITE=FALSE keeps completed runs.
export OVERWRITE="${OVERWRITE:-TRUE}"
REQUIRE_GPU="${REQUIRE_GPU:-TRUE}"
export REQUIRE_GPU

PROJ=/mnt/ceph-hdd/cold/nhr_ni_starter_26854
ENVS=${PROJ}/bulk_deconvolution/venvs
PYTHON=${ENVS}/dissect/bin/python

CODE=${PROJ}/bulk_deconvolution/proportion_decon_benchmark/run_time_ram_usage

DISSECT=${PROJ}/bulk_deconvolution/DISSECT

CUDA_MODULE="${CUDA_MODULE:-cuda/11.8.0}"
CUDNN_MODULE="${CUDNN_MODULE:-cudnn/8.9.7.29-11}"

PHASE=${DISSECT_PHASE:-both}

OUTPUT_ROOT="${TR_OUTPUT_ROOT:-${CODE}/output/hiv/size_scaling_v2}/dissect_python"

LOG_DIR=${OUTPUT_ROOT}/slurm_logs

mkdir -p \
    "${OUTPUT_ROOT}" \
    "${LOG_DIR}" \
    "${CODE}/experiments/hiv/dissect_python"

LOG_BASE=${SLURM_JOB_NAME}-${PHASE}-${SLURM_ARRAY_JOB_ID}-${SLURM_ARRAY_TASK_ID}

exec > >(tee -a "${LOG_DIR}/${LOG_BASE}.out") \
     2> >(tee -a "${LOG_DIR}/${LOG_BASE}.err" >&2)

module load "${CUDA_MODULE}" "${CUDNN_MODULE}" || { echo "ERROR: could not load ${CUDA_MODULE} ${CUDNN_MODULE}" >&2; exit 1; }

# GWDG modules populate LD_RUN_PATH for linking. TensorFlow wheels load CUDA
# dynamically, so those directories must also be on the runtime search path.
# Never expose toolkit stub libraries in place of the real NVIDIA driver.
IFS=: read -r -a module_library_dirs <<< "${LD_RUN_PATH:-}"
for ((i=${#module_library_dirs[@]}-1; i>=0; i--)); do
  library_dir=${module_library_dirs[i]}
  case "${library_dir}" in
    ""|*/stubs|*/stubs/) continue ;;
  esac
  if [[ -d "${library_dir}" ]]; then
    export LD_LIBRARY_PATH="${library_dir}${LD_LIBRARY_PATH:+:${LD_LIBRARY_PATH}}"
  fi
done

# Import DISSECT through its package namespace, including dissect.configs.config.
export PYTHONPATH="${DISSECT}:${CODE}/methods${PYTHONPATH:+:${PYTHONPATH}}"
export TF_CPP_MIN_LOG_LEVEL="${TF_CPP_MIN_LOG_LEVEL:-2}"
export DISSECT_N_STEPS="${DISSECT_N_STEPS:-0}"
export DISSECT_N_MODELS="${DISSECT_N_MODELS:-0}"
export DISSECT_KEEP_EXPERIMENT="${DISSECT_KEEP_EXPERIMENT:-0}"
export OMP_NUM_THREADS="${SLURM_CPUS_PER_TASK:-16}"
export MKL_NUM_THREADS="${SLURM_CPUS_PER_TASK:-16}"
export OPENBLAS_NUM_THREADS="${SLURM_CPUS_PER_TASK:-16}"

echo "Overwrite existing measurements: ${OVERWRITE}"
echo "Job:        ${SLURM_JOB_NAME} (${SLURM_ARRAY_JOB_ID} task ${SLURM_ARRAY_TASK_ID})"
echo "Node:       $(hostname)"
echo "Phase:      ${PHASE}"
echo "GPU(s):     ${CUDA_VISIBLE_DEVICES:-none}"
echo "CPUs:       ${SLURM_CPUS_PER_TASK:-unset}"
echo "Started:    $(date)"
echo "DISSECT:    ${DISSECT}"
echo "Python:     ${PYTHON}"
echo "Modules:    ${CUDA_MODULE} ${CUDNN_MODULE}"
echo "Library path: ${LD_LIBRARY_PATH:-unset}"
echo "-------------------------------------------------------------------"

if [[ "${CUDA_VISIBLE_DEVICES:-}" == MIG-* ]]; then
  echo "ERROR: got a MIG slice (${CUDA_VISIBLE_DEVICES}), not a full GPU; resubmit so the job lands on a full A100 or H100" >&2
  exit 1
fi

[[ -x "${PYTHON}" ]] || { echo "ERROR: DISSECT venv not found: ${PYTHON}" >&2; exit 1; }

nvidia-smi || true

# Show CUDA loader warnings during preflight, even if benchmark logs are quiet.
TF_CPP_MIN_LOG_LEVEL=0 "${PYTHON}" -u - <<'PY_CHECK'
import os, sys
import tensorflow as tf
print("TensorFlow:", tf.__version__)
print("TensorFlow build:", tf.sysconfig.get_build_info())
print("CUDA_VISIBLE_DEVICES:", repr(os.environ.get("CUDA_VISIBLE_DEVICES")))
gpus = tf.config.list_physical_devices("GPU")
print("Visible GPUs:", gpus)
if not gpus and os.environ.get("REQUIRE_GPU", "TRUE").upper() == "TRUE":
    if not tf.test.is_built_with_cuda():
        sys.exit("ERROR: this TensorFlow installation was built without CUDA support; use a CUDA-enabled TensorFlow build in the DISSECT venv")
    sys.exit("ERROR: TensorFlow sees no GPU; refusing to time DISSECT on the CPU (set REQUIRE_GPU=FALSE to allow)")

# Validate the same imports the benchmark needs before preparing any datasets.
import importlib
config_module = importlib.import_module("dissect.configs.config")
from dissect.dissect_frac import dissect_train, dissect_predict, load_datasets
print("DISSECT config:", config_module.__file__)
print("DISSECT ensemble models:", config_module.config["deconv_params"]["models"])
PY_CHECK
check_code=$?
if ((check_code != 0)); then
  echo "GPU/DISSECT preflight failed (exit ${check_code}); stopping." >&2
  exit "${check_code}"
fi

cd "${CODE}" || exit 1

"${PYTHON}" -u methods/dissect_time_ram.py \
    "${SLURM_ARRAY_TASK_ID}" \
    --phase "${PHASE}"

exit_code=$?

echo "-------------------------------------------------------------------"
echo "Finished:   $(date) | exit ${exit_code}"
echo
echo "Measurements written:"

ls -la "${OUTPUT_ROOT}"/*.txt 2>/dev/null || true

exit "${exit_code}"
