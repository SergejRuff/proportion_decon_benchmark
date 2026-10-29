#!/bin/bash
#SBATCH --job-name=omics_mismatch_covid
#SBATCH --partition=grete:shared,grete-h100:shared
#SBATCH --gpus=1
# One full A100 or H100 per task; keep the GPU request with these partitions.
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --time=01:00:00
#SBATCH --array=0-9
#SBATCH --output=/dev/null
#SBATCH --error=/dev/null

set -euo pipefail

# Set TRUE to replace existing results; also accepts OVERWRITE=TRUE sbatch ...
export OVERWRITE="${OVERWRITE:-FALSE}"

# Keep numerical-library threads within the CPU allocation.
export OMP_NUM_THREADS="${SLURM_CPUS_PER_TASK:-1}"
export MKL_NUM_THREADS="${SLURM_CPUS_PER_TASK:-1}"
export OPENBLAS_NUM_THREADS="${SLURM_CPUS_PER_TASK:-1}"
export NUMEXPR_NUM_THREADS="${SLURM_CPUS_PER_TASK:-1}"

CODE="/mnt/ceph-hdd/cold/nhr_ni_starter_26854/bulk_deconvolution/proportion_decon_benchmark/methods_python/covid_healthy_mismatch"
OMICS="/mnt/ceph-hdd/cold/nhr_ni_starter_26854/bulk_deconvolution/OmicsTweezer"
ENV="/user/sergej.ruff01/u25889/envs/OmicsTweezer"
LOGDIR="${CODE}/slurm_logs"

mkdir -p "${LOGDIR}"

LOG="${LOGDIR}/${SLURM_JOB_NAME}-${SLURM_ARRAY_JOB_ID}_${SLURM_ARRAY_TASK_ID}.log"
exec > "${LOG}" 2>&1

unset PYTHONHOME
unset PYTHONPATH

source "${ENV}/bin/activate"

export PYTHONPATH="${OMICS}"

cd "${CODE}"

echo "Overwrite existing results: ${OVERWRITE}"
echo "Job ID: ${SLURM_ARRAY_JOB_ID}_${SLURM_ARRAY_TASK_ID}"
echo "Array task: ${SLURM_ARRAY_TASK_ID}"
echo "Node: $(hostname)"
echo "Python: $(which python)"
echo "Python version: $(python --version 2>&1)"
echo "CUDA_VISIBLE_DEVICES: ${CUDA_VISIBLE_DEVICES:-not set}"
echo "CPUs: ${SLURM_CPUS_PER_TASK}"
echo "Started: $(date)"

python - <<'PY'
import torch

print("PyTorch:", torch.__version__)
print("CUDA available:", torch.cuda.is_available())
print("Device selected:", "cuda" if torch.cuda.is_available() else "cpu")
PY

python -u omics_healthy.py "${SLURM_ARRAY_TASK_ID}"

echo "Finished: $(date)"
