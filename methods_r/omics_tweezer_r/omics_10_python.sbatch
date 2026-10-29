#!/bin/bash
#SBATCH --job-name=omics_og_10seeds
#SBATCH --partition=grete:shared,grete-h100:shared
#SBATCH --gpus=1
# Request one full A100 or H100; a GPU partition alone does not allocate a GPU.
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --time=01:00:00
#SBATCH --array=0-9
#SBATCH --output=/dev/null
#SBATCH --error=/dev/null

set -euo pipefail

# Preserve existing results unless OVERWRITE=TRUE is supplied.
export OVERWRITE="${OVERWRITE:-FALSE}"

CODE="/mnt/ceph-hdd/cold/nhr_ni_starter_26854/bulk_deconvolution/proportion_decon_benchmark/methods_r/omics_tweezer_r"
OMICS="/mnt/ceph-hdd/cold/nhr_ni_starter_26854/bulk_deconvolution/OmicsTweezer"
ENV="/user/sergej.ruff01/u25889/envs/OmicsTweezer"

OUTPUT_ROOT="/mnt/ceph-hdd/cold/nhr_ni_starter_26854/bulk_deconvolution/output/r_implementations/omics_python_10seeds"
LOG_DIR="${OUTPUT_ROOT}/slurm_logs"

mkdir -p "${LOG_DIR}"

LOG_BASE="${SLURM_JOB_NAME}-${SLURM_ARRAY_JOB_ID}_${SLURM_ARRAY_TASK_ID}"
exec > >(tee -a "${LOG_DIR}/${LOG_BASE}.out") \
     2> >(tee -a "${LOG_DIR}/${LOG_BASE}.err" >&2)

unset PYTHONHOME
unset PYTHONPATH

source "${ENV}/bin/activate"

export PYTHONPATH="${OMICS}"

export OMP_NUM_THREADS="${SLURM_CPUS_PER_TASK}"
export MKL_NUM_THREADS="${SLURM_CPUS_PER_TASK}"
export OPENBLAS_NUM_THREADS="${SLURM_CPUS_PER_TASK}"
export NUMEXPR_NUM_THREADS="${SLURM_CPUS_PER_TASK}"

cd "${CODE}"

echo "Overwrite existing results: ${OVERWRITE}"
echo "Job ID: ${SLURM_JOB_ID}"
echo "Array task: ${SLURM_ARRAY_TASK_ID}"
echo "Node: $(hostname)"
echo "Python: $(which python)"
echo "Python version: $(python --version 2>&1)"
echo "CUDA_VISIBLE_DEVICES: ${CUDA_VISIBLE_DEVICES:-not set}"
echo "CPUs: ${SLURM_CPUS_PER_TASK}"

python - <<'PY'
import torch

print("PyTorch:", torch.__version__)
print("CUDA available:", torch.cuda.is_available())
print("Device selected:", "cuda" if torch.cuda.is_available() else "cpu")
PY

python -u omics_og_10seeds.py
