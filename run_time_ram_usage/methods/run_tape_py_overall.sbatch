#!/bin/bash
#SBATCH --job-name=tape_overall_time_ram
#SBATCH --partition=grete:shared,grete-h100:shared
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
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
ENVS=${PROJ}/bulk_deconvolution/venvs
PYTHON=${ENVS}/pytorch/bin/python

OUTPUT_ROOT="${TR_OUTPUT_ROOT:-${CODE}/output/hiv/size_scaling_v2}/tape_overall_python"
LOG_DIR=${OUTPUT_ROOT}/slurm_logs

mkdir -p "${OUTPUT_ROOT}" "${LOG_DIR}" || exit 1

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
echo "Python:     ${PYTHON}"
echo "TAPE:       ${TAPE}"
echo "Output:     ${OUTPUT_ROOT}"
echo "CUDA:       ${CUDA_VISIBLE_DEVICES:-not set}"

# Use the CUDA-enabled PyTorch installation in the venv directly.
[[ -x "${PYTHON}" ]] || { echo "ERROR: PyTorch venv not found: ${PYTHON}" >&2; exit 1; }

if [[ "${CUDA_VISIBLE_DEVICES:-}" == MIG-* ]]; then
  echo "ERROR: got a MIG slice (${CUDA_VISIBLE_DEVICES}), not a full GPU; resubmit so the job lands on a full A100 or H100" >&2
  exit 1
fi

# Use project scratch rather than inheriting /local/jobs from Slurm.
# mktemp keeps concurrent tasks and resubmissions isolated.
SCRATCH_ROOT=${PROJ}/bulk_deconvolution/tmp
mkdir -p "${SCRATCH_ROOT}" || exit 1
TMPDIR=$(mktemp -d "${SCRATCH_ROOT}/tape_overall_${SLURM_ARRAY_JOB_ID}_${SLURM_ARRAY_TASK_ID}.XXXXXX") || exit 1
export TMPDIR
echo "Scratch:    ${TMPDIR}"

export PYTHONPATH="${TAPE}${PYTHONPATH:+:${PYTHONPATH}}"
export MPLBACKEND=Agg
export TAPE_EPOCHS="${TAPE_EPOCHS:-128}"
export TAPE_BATCH_SIZE="${TAPE_BATCH_SIZE:-128}"
export TAPE_SCALER="${TAPE_SCALER:-mms}"
export OMP_NUM_THREADS="${SLURM_CPUS_PER_TASK:-4}"
export MKL_NUM_THREADS="${SLURM_CPUS_PER_TASK:-4}"
export OPENBLAS_NUM_THREADS="${SLURM_CPUS_PER_TASK:-4}"

cd "${CODE}" || exit 1

"${PYTHON}" -u - <<'PY_CHECK'
import sys
import torch
print("PyTorch:", torch.__version__)
print("PyTorch CUDA build:", torch.version.cuda)
print("CUDA available:", torch.cuda.is_available())
if not torch.cuda.is_available():
    sys.exit("ERROR: CUDA is unavailable in the PyTorch venv; refusing to benchmark on CPU")
print("CUDA device:", torch.cuda.get_device_name(0))
# Exercise the CUDA runtime as well as detecting the device.
(torch.ones(1, device="cuda") + 1).item()
from TAPE.train import train_model, predict
from TAPE.model import device
print("TAPE: import ok")
print("TAPE training device:", device)
if torch.device(device).type != "cuda":
    sys.exit("ERROR: TAPE selected a CPU device; refusing to benchmark on CPU")
PY_CHECK
check_code=$?
if ((check_code != 0)); then
  echo "GPU/TAPE preflight failed (exit ${check_code}); stopping." >&2
  exit "${check_code}"
fi

"${PYTHON}" -u methods/tape_overall_time_ram.py "${SLURM_ARRAY_TASK_ID}"

exit_code=$?

echo "Finished: $(date) | exit ${exit_code}"
echo
echo "Measurements written:"
ls -la "${OUTPUT_ROOT}"/*.txt 2>/dev/null || true

exit "${exit_code}"
