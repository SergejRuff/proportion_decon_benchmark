#!/bin/bash
#SBATCH --job-name=scaden_py_time_ram
#SBATCH --partition=grete:shared
#SBATCH --gpus=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=16
#SBATCH --time=48:00:00
#SBATCH --array=0-20%8
#SBATCH --output=/dev/null
#SBATCH --error=/dev/null

# tasks  0-9   TRAINING-SIZE : train size varies, test fixed at 1,000
# tasks 10-19  TEST-SIZE     : test size varies, train fixed at 10,000
# task  20     REFERENCE     : 10,000 train / 1,000 test

set -uo pipefail

PROJ=/mnt/ceph-hdd/cold/nhr_ni_starter_26854
CODE=${PROJ}/bulk_deconvolution/proportion_decon_benchmark/run_time_ram_usage
SIF=${PROJ}/bulk_deconvolution/code/container/deconv-gpu.sif

OUTPUT_ROOT=${CODE}/output/scaden_python
LOG_DIR=${OUTPUT_ROOT}/slurm_logs

mkdir -p "${OUTPUT_ROOT}" "${LOG_DIR}"

LOG_BASE=${SLURM_JOB_NAME}-${SLURM_ARRAY_JOB_ID}-${SLURM_ARRAY_TASK_ID}
exec > >(tee -a "${LOG_DIR}/${LOG_BASE}.out") \
    2> >(tee -a "${LOG_DIR}/${LOG_BASE}.err" >&2)

echo "Job:        ${SLURM_JOB_NAME} (${SLURM_ARRAY_JOB_ID} task ${SLURM_ARRAY_TASK_ID})"
echo "Node:       $(hostname)"
echo "GPU(s):     ${CUDA_VISIBLE_DEVICES:-none}"
echo "CPUs:       ${SLURM_CPUS_PER_TASK:-unset}"
echo "Started:    $(date)"
echo "Code:       ${CODE}"
echo "Container:  ${SIF}"
echo "-------------------------------------------------------------------"

module load cuda
nvidia-smi || true

apptainer exec --nv \
  --bind "${PROJ}:${PROJ}" \
  --env "SCADEN_EPOCHS=${SCADEN_EPOCHS:-}" \
  --env "SCADEN_NUM_STEPS=${SCADEN_NUM_STEPS:-5000}" \
  --env "SCADEN_KEEP_WORK=${SCADEN_KEEP_WORK:-0}" \
  "${SIF}" \
  bash -lc "cd '${CODE}' && python -u methods/scaden_py_time_ram.py ${SLURM_ARRAY_TASK_ID}"

exit_code=$?

echo "-------------------------------------------------------------------"
echo "Finished:   $(date)"
echo "Exit code:  ${exit_code}"
echo
echo "Measurements written:"
ls -la "${OUTPUT_ROOT}"/*.txt 2>/dev/null || true

exit "${exit_code}"