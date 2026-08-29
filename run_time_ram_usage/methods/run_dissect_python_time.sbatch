#!/bin/bash
#SBATCH --job-name=dissect_time_ram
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
#   sbatch run_dissect_time_ram.sh                          # train + predict
#   DISSECT_PHASE=train   sbatch run_dissect_time_ram.sh    # train and export only
#   DISSECT_PHASE=predict sbatch run_dissect_time_ram.sh    # reuse exported models

set -uo pipefail

PROJ=/mnt/ceph-hdd/cold/nhr_ni_starter_26854
CODE=${PROJ}/bulk_deconvolution/proportion_decon_benchmark/run_time_ram_usage
DISSECT=${PROJ}/bulk_deconvolution/DISSECT
SIF=${PROJ}/bulk_deconvolution/code/container/deconv-gpu.sif
PHASE=${DISSECT_PHASE:-both}

OUTPUT_ROOT=${CODE}/output/dissect
LOG_DIR=${OUTPUT_ROOT}/slurm_logs

mkdir -p "${OUTPUT_ROOT}" "${LOG_DIR}" "${CODE}/experiments/dissect"

LOG_BASE=${SLURM_JOB_NAME}-${PHASE}-${SLURM_ARRAY_JOB_ID}-${SLURM_ARRAY_TASK_ID}
exec > >(tee -a "${LOG_DIR}/${LOG_BASE}.out") \
    2> >(tee -a "${LOG_DIR}/${LOG_BASE}.err" >&2)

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
nvidia-smi || true

# run_dissect_frac.py and configs/ must be importable, so put the DISSECT
# checkout and the methods folder on PYTHONPATH
apptainer exec --nv \
  --bind "${PROJ}:${PROJ}" \
  --pwd "${CODE}" \
  --env "PYTHONPATH=${DISSECT}:${CODE}/methods" \
  --env "TF_CPP_MIN_LOG_LEVEL=3" \
  --env "DISSECT_N_STEPS=${DISSECT_N_STEPS:-}" \
  --env "DISSECT_N_MODELS=${DISSECT_N_MODELS:-}" \
  --env "DISSECT_KEEP_EXPERIMENT=${DISSECT_KEEP_EXPERIMENT:-0}" \
  --env "OMP_NUM_THREADS=${SLURM_CPUS_PER_TASK:-1}" \
  --env "MKL_NUM_THREADS=${SLURM_CPUS_PER_TASK:-1}" \
  --env "OPENBLAS_NUM_THREADS=${SLURM_CPUS_PER_TASK:-1}" \
  "${SIF}" \
  bash -lc "cd '${CODE}' && python -u methods/dissect_time_ram.py ${SLURM_ARRAY_TASK_ID} --phase ${PHASE}"

exit_code=$?

echo "-------------------------------------------------------------------"
echo "Finished:   $(date) | exit ${exit_code}"
echo
echo "Measurements written:"
ls -la "${OUTPUT_ROOT}"/*.txt 2>/dev/null || true

exit "${exit_code}"