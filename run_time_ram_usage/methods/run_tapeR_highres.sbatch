#!/bin/bash
#SBATCH --job-name=tape_highres_time_ram
#SBATCH --partition=grete:shared
#SBATCH --gpus=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=16
#SBATCH --time=48:00:00
#SBATCH --array=0-20%4
#SBATCH --output=/dev/null
#SBATCH --error=/dev/null

# TAPE, adaptive mode = "high-resolution"
#
# tasks  0-9   TRAINING-SIZE : train size varies, test fixed at 1,000
# tasks 10-19  TEST-SIZE     : test size varies, train fixed at 10,000
# task  20     REFERENCE     : 10,000 train / 1,000 test

set -uo pipefail

PROJ=/mnt/ceph-hdd/cold/nhr_ni_starter_26854
CODE=${PROJ}/bulk_deconvolution/proportion_decon_benchmark/run_time_ram_usage
SIF=${PROJ}/bulk_deconvolution/code/container/r-torch.sif

OUTPUT_ROOT=${CODE}/output/tape_highres
LOG_DIR=${OUTPUT_ROOT}/slurm_logs

mkdir -p "${OUTPUT_ROOT}" "${LOG_DIR}"

LOG_BASE=${SLURM_JOB_NAME}-${SLURM_ARRAY_JOB_ID}-${SLURM_ARRAY_TASK_ID}
exec > >(tee -a "${LOG_DIR}/${LOG_BASE}.out") \
    2> >(tee -a "${LOG_DIR}/${LOG_BASE}.err" >&2)

echo "Job ID:      ${SLURM_ARRAY_JOB_ID} task ${SLURM_ARRAY_TASK_ID}"
echo "Node:        $(hostname)"
echo "Started:     $(date)"
echo "Adaptive:    high-resolution"
echo "Code:        ${CODE}"
echo "Container:   ${SIF}"
echo "Output root: ${OUTPUT_ROOT}"
echo "CPUs:        ${SLURM_CPUS_PER_TASK:-unset}"

module load cuda/12.6.2 apptainer

CUDA_HOME=$(dirname "$(dirname "$(which nvcc)")")
echo "CUDA_HOME=${CUDA_HOME}"

export APPTAINERENV_LD_LIBRARY_PATH="${CUDA_HOME}/lib64:${LD_LIBRARY_PATH:-}"
export APPTAINERENV_CUDA_HOME="${CUDA_HOME}"

apptainer exec --nv \
  --bind "${PROJ}:${PROJ}" \
  --bind "${CUDA_HOME}:${CUDA_HOME}" \
  --pwd "${CODE}" \
  "${SIF}" \
  env CUDA_HOME="${CUDA_HOME}" TASK_ID="${SLURM_ARRAY_TASK_ID}" \
      TAPE_EPOCHS="${TAPE_EPOCHS:-128}" \
      TAPE_BATCH_SIZE="${TAPE_BATCH_SIZE:-128}" \
      TAPE_SCALER="${TAPE_SCALER:-mms}" \
      TAPE_CHUNK_SIZE="${TAPE_CHUNK_SIZE:-16}" \
      bash -s <<'CONTAINER_SCRIPT'
set -uo pipefail

echo "Inside container"
Rscript -e 'library(torch); cat("CUDA available:", cuda_is_available(), "\n")'

Rscript methods/tapeR_highres_time_ram.R "${TASK_ID}"
CONTAINER_SCRIPT

status=$?

echo "Finished: $(date) | exit: ${status}"
echo
echo "Measurements written:"
ls -la "${OUTPUT_ROOT}"/*.txt 2>/dev/null || true

exit "${status}"