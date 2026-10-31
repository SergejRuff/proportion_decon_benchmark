#!/bin/bash

#SBATCH --job-name=scaden_py_time_ram
#SBATCH --partition=grete:shared,grete-h100:shared
#SBATCH --gpus=1
#SBATCH --exclude=ggpu[135-136]
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --time=01:00:00
#SBATCH --array=0-99%8
#SBATCH --output=/dev/null
#SBATCH --error=/dev/null

# HIV pseudobulks (train 100 ... 20,000, test 10 ... 5,000), 5 repeats with different seeds:
#   TRAINING-SIZE : train size varies, test fixed at 1,000
#   TEST-SIZE     : test size varies, train fixed at 5,000
# tasks 0-19 are repeat 1 of all 20 conditions, 20-39 repeat 2, ... 80-99 repeat 5
# ("python methods/scaden_py_time_ram.py list" prints the table)

set -uo pipefail

# Each array task runs ONE size/series/repetition; its time limit is per run.
# Keep completed repetitions; run missing/failed ones. TRUE replaces results.
export OVERWRITE="${OVERWRITE:-FALSE}"


# =============================================================================
# Paths
# =============================================================================

PROJ=/mnt/ceph-hdd/cold/nhr_ni_starter_26854

CODE=${PROJ}/bulk_deconvolution/proportion_decon_benchmark/run_time_ram_usage

SIF=${PROJ}/bulk_deconvolution/code/container/deconv-gpu.sif

OUTPUT_ROOT="${TR_OUTPUT_ROOT:-${CODE}/output/hiv/size_scaling_v2}/scaden_python"

LOG_DIR=${OUTPUT_ROOT}/slurm_logs

mkdir -p "${OUTPUT_ROOT}" "${LOG_DIR}"


# =============================================================================
# Logging
# =============================================================================

LOG_BASE=${SLURM_JOB_NAME}-${SLURM_ARRAY_JOB_ID}-${SLURM_ARRAY_TASK_ID}

exec > >(tee -a "${LOG_DIR}/${LOG_BASE}.out") \
     2> >(tee -a "${LOG_DIR}/${LOG_BASE}.err" >&2)


echo "Overwrite existing measurements: ${OVERWRITE}"
echo "Job:        ${SLURM_JOB_NAME} (${SLURM_ARRAY_JOB_ID} task ${SLURM_ARRAY_TASK_ID})"
echo "Node:       $(hostname)"
echo "GPU(s):     ${CUDA_VISIBLE_DEVICES:-none}"
echo "CPUs:       ${SLURM_CPUS_PER_TASK:-unset}"
echo "Started:    $(date)"
echo "Code:       ${CODE}"
echo "Container:  ${SIF}"
echo "Host TMPDIR:${TMPDIR:-unset}"
echo "-------------------------------------------------------------------"


# =============================================================================
# CUDA
# =============================================================================

module load cuda

if [[ "${CUDA_VISIBLE_DEVICES:-}" == MIG-* ]]; then
  echo "ERROR: got a MIG slice (${CUDA_VISIBLE_DEVICES}), not a full GPU; resubmit so the job lands on a full A100 or H100" >&2
  exit 1
fi

nvidia-smi || true


# =============================================================================
# Scratch directory
#
# Python uses:
#
# WORK_ROOT = Path(os.environ.get("TMPDIR", "/tmp")) / "scaden_py_time_ram"
#
# SLURM currently gives us something like:
#
#   /local/jobs/u25889_15632227
#
# This directory exists on the compute node, but is not automatically visible
# at the same location inside the Apptainer image.
#
# Bind the host scratch directory to /tmp inside the container.
# =============================================================================

HOST_TMPDIR="${TMPDIR:-/tmp}"

# Make sure the source directory actually exists and is writable.
if [[ ! -d "${HOST_TMPDIR}" || ! -w "${HOST_TMPDIR}" ]]; then

    echo "WARNING: SLURM TMPDIR is unavailable or not writable:"
    echo "         ${HOST_TMPDIR}"
    echo "Falling back to node /tmp."

    HOST_TMPDIR="/tmp/${USER}_${SLURM_ARRAY_JOB_ID}_${SLURM_ARRAY_TASK_ID}"

    mkdir -p "${HOST_TMPDIR}"
fi

echo "Scratch host:      ${HOST_TMPDIR}"
echo "Scratch container: /tmp"
echo "Python work root:  /tmp/scaden_py_time_ram/task${SLURM_ARRAY_TASK_ID}"
echo "-------------------------------------------------------------------"


# =============================================================================
# Run Scaden benchmark
#
# Important:
#
#   --bind "${HOST_TMPDIR}:/tmp"
#
# makes node-local scratch available as /tmp inside the container.
#
#   --env "TMPDIR=/tmp"
#
# makes Python resolve:
#
#   WORK_ROOT =
#       /tmp/scaden_py_time_ram
#
# and therefore task 9, for example, becomes:
#
#   /tmp/scaden_py_time_ram/task9
#
# Do NOT use "bash -lc" here. A login shell loads the user's .bashrc inside
# the container and caused the missing .bashrc_project / Lmod messages.
# =============================================================================

apptainer exec --nv \
  --env "OVERWRITE=${OVERWRITE}" \
  --env "OMP_NUM_THREADS=${SLURM_CPUS_PER_TASK:-1}" \
  --env "MKL_NUM_THREADS=${SLURM_CPUS_PER_TASK:-1}" \
  --env "OPENBLAS_NUM_THREADS=${SLURM_CPUS_PER_TASK:-1}" \
    --bind "${PROJ}:${PROJ}" \
    --bind "${HOST_TMPDIR}:/tmp" \
    --pwd "${CODE}" \
    --env "TMPDIR=/tmp" \
    --env "SCADEN_EPOCHS=${SCADEN_EPOCHS:-}" \
    --env "SCADEN_NUM_STEPS=${SCADEN_NUM_STEPS:-5000}" \
    --env "SCADEN_KEEP_WORK=${SCADEN_KEEP_WORK:-0}" \
    "${SIF}" \
    python -u methods/scaden_py_time_ram.py "${SLURM_ARRAY_TASK_ID}"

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
