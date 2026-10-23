#!/bin/bash
#SBATCH --job-name=omics
#SBATCH --partition=grete:shared
#SBATCH --gpus=A100:1
#SBATCH --gpus=1
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=16
#SBATCH --time=08:00:00
#SBATCH --array=0-9
#SBATCH --output=slurm_logs/%x-%A_%a.out
#SBATCH --error=slurm_logs/%x-%A_%a.err

set -euo pipefail

CODE="/mnt/ceph-hdd/cold/nhr_ni_starter_26854/bulk_deconvolution/proportion_decon_benchmark/methods_python"
OMICS="/mnt/ceph-hdd/cold/nhr_ni_starter_26854/bulk_deconvolution/OmicsTweezer"
ENV="/user/sergej.ruff01/u25889/envs/OmicsTweezer"

unset PYTHONHOME
unset PYTHONPATH

source "${ENV}/bin/activate"

# Allow imports from the separate OmicsTweezer repository
export PYTHONPATH="${OMICS}"

# Force OmicsTweezer/PyTorch to use CPU despite the mandatory GPU allocation
export CUDA_VISIBLE_DEVICES=""

# Use the CPUs assigned by Slurm
export OMP_NUM_THREADS="${SLURM_CPUS_PER_TASK}"
export MKL_NUM_THREADS="${SLURM_CPUS_PER_TASK}"
export OPENBLAS_NUM_THREADS="${SLURM_CPUS_PER_TASK}"
export NUMEXPR_NUM_THREADS="${SLURM_CPUS_PER_TASK}"

cd "${CODE}"

echo "Job ID: ${SLURM_JOB_ID}"
echo "Array task: ${SLURM_ARRAY_TASK_ID}"
echo "Node: $(hostname)"
echo "Python: $(which python)"
echo "Python version: $(python --version 2>&1)"
echo "CUDA_VISIBLE_DEVICES: ${CUDA_VISIBLE_DEVICES}"
echo "CPUs: ${SLURM_CPUS_PER_TASK}"

python - <<'PY'
import torch

print("PyTorch:", torch.__version__)
print("CUDA available:", torch.cuda.is_available())
print("Device selected:", "cuda" if torch.cuda.is_available() else "cpu")
PY

python -u omics.py "${SLURM_ARRAY_TASK_ID}"
