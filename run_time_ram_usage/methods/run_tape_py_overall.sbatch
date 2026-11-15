#!/bin/bash
#SBATCH --job-name=tape_overall_time_ram
#SBATCH --partition=grete:shared,grete-h100:shared
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --gpus=1
#SBATCH --exclude=ggpu[135-136]
#SBATCH --time=24:00:00
#SBATCH --array=0-59%8
#SBATCH --output=/dev/null
#SBATCH --error=/dev/null

# TAPE (Python), adaptive mode = "overall"
#
# HIV pseudobulks (train 100 ... 20,000, test 10 ... 5,000), 3 repeats with different seeds:
#   TRAINING-SIZE : train size varies, test fixed at 1,000
#   TEST-SIZE     : test size varies, train fixed at 5,000
# tasks 0-19 are repeat 1 of all 20 conditions, 20-39 repeat 2, 40-59 repeat 3

set -uo pipefail

# Each array task runs ONE size/series/repetition; its time limit is per run.
# Keep completed repetitions; run missing/failed ones. TRUE replaces results.
export OVERWRITE="${OVERWRITE:-TRUE}"

PROJ=/mnt/ceph-hdd/cold/nhr_ni_starter_26854
CODE=${PROJ}/bulk_deconvolution/proportion_decon_benchmark/run_time_ram_usage
TAPE=${PROJ}/bulk_deconvolution/TAPE
SIF=${PROJ}/bulk_deconvolution/code/container/deconv-gpu.sif

OUTPUT_ROOT="${TR_OUTPUT_ROOT:-${CODE}/output/hiv/size_scaling_v2}/tape_overall_python"
LOG_DIR=${OUTPUT_ROOT}/slurm_logs

mkdir -p "${OUTPUT_ROOT}" "${LOG_DIR}"

LOG_BASE=${SLURM_JOB_NAME}-${SLURM_ARRAY_JOB_ID}_${SLURM_ARRAY_TASK_ID}
exec > >(tee -a "${LOG_DIR}/${LOG_BASE}.out") \
    2> >(tee -a "${LOG_DIR}/${LOG_BASE}.err" >&2)

echo "Overwrite existing measurements: ${OVERWRITE}"
echo "Array job:  ${SLURM_ARRAY_JOB_ID}"
echo "Task ID:    ${SLURM_ARRAY_TASK_ID}"
echo "Adaptive:   overall"
echo "Node:       $(hostname)"
echo "Started:    $(date)"
echo "Code:       ${CODE}"
echo "Container:  ${SIF}"
echo "Output:     ${OUTPUT_ROOT}"
echo "CUDA:       ${CUDA_VISIBLE_DEVICES:-not set}"

module load cuda/12.6.2 apptainer

if [[ "${CUDA_VISIBLE_DEVICES:-}" == MIG-* ]]; then
  echo "ERROR: got a MIG slice (${CUDA_VISIBLE_DEVICES}), not a full GPU; resubmit so the job lands on a full A100 or H100" >&2
  exit 1
fi

# Slurm's TMPDIR may be under /local/jobs, outside the container's mounts.
# Expose writable host scratch at a stable path inside the container.
HOST_SCRATCH="${TMPDIR:-/tmp}"
if [[ ! -d "${HOST_SCRATCH}" || ! -w "${HOST_SCRATCH}" ]]; then
  HOST_SCRATCH=/tmp
fi
HOST_SCRATCH=$(mktemp -d "${HOST_SCRATCH%/}/tape_overall_${SLURM_ARRAY_JOB_ID}_${SLURM_ARRAY_TASK_ID}.XXXXXX") || exit 1
echo "Scratch:    ${HOST_SCRATCH} (container: /tmp)"

apptainer exec --nv \
  --bind "${HOST_SCRATCH}:/tmp" \
  --env TMPDIR=/tmp \
  --env "OVERWRITE=${OVERWRITE}" \
  --env "OPENBLAS_NUM_THREADS=${SLURM_CPUS_PER_TASK:-1}" \
  --bind "${PROJ}:${PROJ}" \
  --env SLURM_ARRAY_TASK_ID="${SLURM_ARRAY_TASK_ID}" \
  --env PYTHONPATH="${TAPE}" \
  --env MPLBACKEND=Agg \
  --env TAPE_EPOCHS="${TAPE_EPOCHS:-128}" \
  --env TAPE_BATCH_SIZE="${TAPE_BATCH_SIZE:-128}" \
  --env TAPE_SCALER="${TAPE_SCALER:-mms}" \
  --env OMP_NUM_THREADS="${SLURM_CPUS_PER_TASK:-1}" \
  --env MKL_NUM_THREADS="${SLURM_CPUS_PER_TASK:-1}" \
  --pwd "${CODE}" \
  "${SIF}" \
  bash --noprofile --norc -c '
        set -uo pipefail

        echo "Inside container"
        echo "Python: $(which python)"
        python --version

        python - <<PY_CHECK
import torch
print("PyTorch:", torch.__version__)
print("CUDA available:", torch.cuda.is_available())
if torch.cuda.is_available():
    print("CUDA device:", torch.cuda.get_device_name(0))
try:
    from TAPE.train import train_model, predict
    print("TAPE: import ok")
except Exception as e:
    print("TAPE: IMPORT FAILED", repr(e))
PY_CHECK

        python -u methods/tape_overall_time_ram.py "${SLURM_ARRAY_TASK_ID}"
    '

exit_code=$?

echo "Finished: $(date) | exit ${exit_code}"
echo
echo "Measurements written:"
ls -la "${OUTPUT_ROOT}"/*.txt 2>/dev/null || true

exit "${exit_code}"
