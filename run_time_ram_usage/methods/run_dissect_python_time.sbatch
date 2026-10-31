#!/bin/bash

#SBATCH --job-name=dissect_time_ram
#SBATCH --partition=grete:shared,grete-h100:shared
#SBATCH --gpus=1
#SBATCH --exclude=ggpu[135-136]
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=16
#SBATCH --time=03:00:00
#SBATCH --array=0-99%8
#SBATCH --output=/dev/null
#SBATCH --error=/dev/null

# HIV pseudobulks (train 100 ... 20,000, test 10 ... 5,000), 5 repeats with different seeds:
#   TRAINING-SIZE : train size varies, test fixed at 1,000
#   TEST-SIZE     : test size varies, train fixed at 5,000
# tasks 0-19 are repeat 1 of all 20 conditions, 20-39 repeat 2, ... 80-99 repeat 5
#
# sbatch run_dissect_python_time.sbatch
# DISSECT_PHASE=train   sbatch run_dissect_python_time.sbatch
# DISSECT_PHASE=predict sbatch run_dissect_python_time.sbatch

set -uo pipefail

# Each array task runs ONE size/series/repetition; its time limit is per run.
# Keep completed repetitions; run missing/failed ones. TRUE replaces results.
export OVERWRITE="${OVERWRITE:-FALSE}"

PROJ=/mnt/ceph-hdd/cold/nhr_ni_starter_26854

CODE=${PROJ}/bulk_deconvolution/proportion_decon_benchmark/run_time_ram_usage

DISSECT=${PROJ}/bulk_deconvolution/DISSECT

SIF=${PROJ}/bulk_deconvolution/code/container/deconv-gpu.sif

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

echo "Overwrite existing measurements: ${OVERWRITE}"
echo "Job:        ${SLURM_JOB_NAME} (${SLURM_ARRAY_JOB_ID} task ${SLURM_ARRAY_TASK_ID})"
echo "Node:       $(hostname)"
echo "Phase:      ${PHASE}"
echo "GPU(s):     ${CUDA_VISIBLE_DEVICES:-none}"
echo "CPUs:       ${SLURM_CPUS_PER_TASK:-unset}"
echo "Started:    $(date)"
echo "DISSECT:    ${DISSECT}"
echo "Container:  ${SIF}"
echo "-------------------------------------------------------------------"

module load cuda

if [[ "${CUDA_VISIBLE_DEVICES:-}" == MIG-* ]]; then
  echo "ERROR: got a MIG slice (${CUDA_VISIBLE_DEVICES}), not a full GPU; resubmit so the job lands on a full A100 or H100" >&2
  exit 1
fi

nvidia-smi || true

apptainer exec --nv \
  --env "OVERWRITE=${OVERWRITE}" \
    --bind "${PROJ}:${PROJ}" \
    --pwd "${CODE}" \
    --env "PYTHONPATH=${DISSECT}:${DISSECT}/dissect:${CODE}/methods" \
    --env "TF_CPP_MIN_LOG_LEVEL=3" \
    --env "DISSECT_N_STEPS=${DISSECT_N_STEPS:-0}" \
    --env "DISSECT_N_MODELS=${DISSECT_N_MODELS:-0}" \
    --env "DISSECT_KEEP_EXPERIMENT=${DISSECT_KEEP_EXPERIMENT:-0}" \
    --env "OMP_NUM_THREADS=${SLURM_CPUS_PER_TASK:-16}" \
    --env "MKL_NUM_THREADS=${SLURM_CPUS_PER_TASK:-16}" \
    --env "OPENBLAS_NUM_THREADS=${SLURM_CPUS_PER_TASK:-16}" \
    "${SIF}" \
    python -u methods/dissect_time_ram.py \
        "${SLURM_ARRAY_TASK_ID}" \
        --phase "${PHASE}"

exit_code=$?

echo "-------------------------------------------------------------------"
echo "Finished:   $(date) | exit ${exit_code}"
echo
echo "Measurements written:"

ls -la "${OUTPUT_ROOT}"/*.txt 2>/dev/null || true

exit "${exit_code}"
