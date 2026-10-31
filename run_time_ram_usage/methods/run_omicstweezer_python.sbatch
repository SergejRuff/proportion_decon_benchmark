#!/bin/bash
#SBATCH --job-name=omicstweezer_time_ram
#SBATCH --partition=grete:shared,grete-h100:shared
#SBATCH --gpus=1
#SBATCH --exclude=ggpu[135-136]
#SBATCH --nodes=1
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
#
#   sbatch run_omicstweezer_python.sbatch                    # train + predict
#   OT_PHASE=train   sbatch run_omicstweezer_python.sbatch   # train and save only
#   OT_PHASE=predict sbatch run_omicstweezer_python.sbatch   # reuse saved models

set -uo pipefail

# Each array task runs ONE size/series/repetition; its time limit is per run.
# Keep completed repetitions; run missing/failed ones. TRUE replaces results.
export OVERWRITE="${OVERWRITE:-FALSE}"

PROJ=/mnt/ceph-hdd/cold/nhr_ni_starter_26854
CODE=${PROJ}/bulk_deconvolution/proportion_decon_benchmark/run_time_ram_usage
OMICS=${PROJ}/bulk_deconvolution/OmicsTweezer
SIF=${PROJ}/bulk_deconvolution/code/container/deconv-gpu.sif
PHASE=${OT_PHASE:-both}

OUTPUT_ROOT="${TR_OUTPUT_ROOT:-${CODE}/output/hiv/size_scaling_v2}/omicstweezer_python"
LOG_DIR=${OUTPUT_ROOT}/slurm_logs

mkdir -p "${OUTPUT_ROOT}" "${LOG_DIR}" "${CODE}/models/hiv/omicstweezer_python"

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
echo "Container:  ${SIF}"
echo "-------------------------------------------------------------------"

module load cuda

if [[ "${CUDA_VISIBLE_DEVICES:-}" == MIG-* ]]; then
  echo "ERROR: got a MIG slice (${CUDA_VISIBLE_DEVICES}), not a full GPU; resubmit so the job lands on a full A100 or H100" >&2
  exit 1
fi
nvidia-smi || true

apptainer exec --nv \
  --pwd "${CODE}" \
  --env "OVERWRITE=${OVERWRITE}" \
  --bind "${PROJ}:${PROJ}" \
  --pwd "${CODE}" \
  --env "PYTHONPATH=${OMICS}" \
  --env "MPLBACKEND=Agg" \
  --env "OT_EPOCHS=${OT_EPOCHS:-30}" \
  --env "OT_BATCH_SIZE=${OT_BATCH_SIZE:-128}" \
  --env "OT_WEIGHT=${OT_WEIGHT:-1}" \
  --env "OT_SCALE=${OT_SCALE:-1}" \
  --env "OMP_NUM_THREADS=${SLURM_CPUS_PER_TASK:-1}" \
  --env "MKL_NUM_THREADS=${SLURM_CPUS_PER_TASK:-1}" \
  --env "OPENBLAS_NUM_THREADS=${SLURM_CPUS_PER_TASK:-1}" \
  "${SIF}" \
  python -u "${CODE}/methods/omicstweezer_time_ram.py" "${SLURM_ARRAY_TASK_ID}" --phase "${PHASE}"

exit_code=$?

echo "-------------------------------------------------------------------"
echo "Finished:   $(date) | exit ${exit_code}"
echo
echo "Measurements written:"
ls -la "${OUTPUT_ROOT}"/*.txt 2>/dev/null || true

exit "${exit_code}"
