#!/bin/bash
#SBATCH --job-name=omicstweezer_time_ram
#SBATCH --partition=grete:shared
#SBATCH --gpus=1
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=16
#SBATCH --time=48:00:00
#SBATCH --array=0-20%8
#SBATCH --output=/dev/null
#SBATCH --error=/dev/null

# tasks  0-9   TRAINING-SIZE : train size varies, test fixed at 1,000
# tasks 10-19  TEST-SIZE     : test size varies, train fixed at 10,000
# task  20     REFERENCE     : 10,000 train / 1,000 test
#
#   sbatch run_omicstweezer_time_ram.sh                    # train + predict
#   OT_PHASE=train   sbatch run_omicstweezer_time_ram.sh   # train and save only
#   OT_PHASE=predict sbatch run_omicstweezer_time_ram.sh   # reuse saved models

set -uo pipefail

PROJ=/mnt/ceph-hdd/cold/nhr_ni_starter_26854
CODE=${PROJ}/bulk_deconvolution/proportion_decon_benchmark/run_time_ram_usage
OMICS=${PROJ}/bulk_deconvolution/OmicsTweezer
SIF=${PROJ}/bulk_deconvolution/code/container/deconv-gpu.sif
PHASE=${OT_PHASE:-both}

OUTPUT_ROOT=${CODE}/output/omicstweezer_python
LOG_DIR=${OUTPUT_ROOT}/slurm_logs

mkdir -p "${OUTPUT_ROOT}" "${LOG_DIR}" "${CODE}/models/omicstweezer_python"

LOG_BASE=${SLURM_JOB_NAME}-${PHASE}-${SLURM_ARRAY_JOB_ID}-${SLURM_ARRAY_TASK_ID}
exec > >(tee -a "${LOG_DIR}/${LOG_BASE}.out") \
    2> >(tee -a "${LOG_DIR}/${LOG_BASE}.err" >&2)

echo "Job:        ${SLURM_JOB_NAME} (${SLURM_ARRAY_JOB_ID} task ${SLURM_ARRAY_TASK_ID})"
echo "Node:       $(hostname)"
echo "Phase:      ${PHASE}"
echo "GPU(s):     ${CUDA_VISIBLE_DEVICES:-none}"
echo "CPUs:       ${SLURM_CPUS_PER_TASK:-unset}"
echo "Started:    $(date)"
echo "Container:  ${SIF}"
echo "-------------------------------------------------------------------"

module load cuda
nvidia-smi || true

apptainer exec --nv \
  --bind "${PROJ}:${PROJ}" \
  --pwd "${CODE}" \
  --env "PYTHONPATH=${OMICS}" \
  --env "MPLBACKEND=Agg" \
  --env "OT_EPOCHS=${OT_EPOCHS:-30}" \
  --env "OT_BATCH_SIZE=${OT_BATCH_SIZE:-128}" \
  --env "OT_WEIGHT=${OT_WEIGHT:-1}" \
  --env "OT_SCALE=${OT_SCALE:-1}" \
  --env "OT_SEED=${OT_SEED:-42}" \
  --env "OMP_NUM_THREADS=${SLURM_CPUS_PER_TASK:-1}" \
  --env "MKL_NUM_THREADS=${SLURM_CPUS_PER_TASK:-1}" \
  --env "OPENBLAS_NUM_THREADS=${SLURM_CPUS_PER_TASK:-1}" \
  "${SIF}" \
  bash -lc "cd '${CODE}' && python -u methods/omicstweezer_time_ram.py ${SLURM_ARRAY_TASK_ID} --phase ${PHASE}"

exit_code=$?

echo "-------------------------------------------------------------------"
echo "Finished:   $(date) | exit ${exit_code}"
echo
echo "Measurements written:"
ls -la "${OUTPUT_ROOT}"/*.txt 2>/dev/null || true

exit "${exit_code}"