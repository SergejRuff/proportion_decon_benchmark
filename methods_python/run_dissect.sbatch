#!/bin/bash
#SBATCH --job-name=dissect_covid
#SBATCH --partition=grete:shared
#SBATCH --cpus-per-task=16
#SBATCH --ntasks=1
#SBATCH --time=08:00:00
#SBATCH --output=slurm_logs/%x-%j.out
#SBATCH --error=slurm_logs/%x-%j.err
# Optional extras — uncomment if needed:
##SBATCH --mem=64G
##SBATCH --mail-type=END,FAIL
##SBATCH --mail-user=sergej.ruff@tiho-hannover.de

set -euo pipefail

# ---------------------------------------------------------------------------
# Paths
# ---------------------------------------------------------------------------
CODE=/mnt/ceph-hdd/cold/nhr_ni_starter_26854/bulk_deconvolution/proportion_decon_benchmark/methods_python
VENV=/mnt/vast-nhr/home/sergej.ruff01/u25889/envs/dissect

# ---------------------------------------------------------------------------
# Activate the uv-created virtual environment
# ---------------------------------------------------------------------------
source "${VENV}/bin/activate"

# Prevent CUDA-capable libraries from trying to use a GPU
export CUDA_VISIBLE_DEVICES=""

# Match CPU-based libraries to the allocated Slurm resources
export OMP_NUM_THREADS="${SLURM_CPUS_PER_TASK}"
export MKL_NUM_THREADS="${SLURM_CPUS_PER_TASK}"
export OPENBLAS_NUM_THREADS="${SLURM_CPUS_PER_TASK}"
export NUMEXPR_NUM_THREADS="${SLURM_CPUS_PER_TASK}"

echo "Job:        ${SLURM_JOB_NAME} (${SLURM_JOB_ID})"
echo "Node:       $(hostname)"
echo "CPUs:       ${SLURM_CPUS_PER_TASK}"
echo "Started:    $(date)"
echo "Code:       ${CODE}"
echo "Environment:${VENV}"
echo "Python:     $(which python)"
python --version
echo "-----------------------------------------------------------------------"

# ---------------------------------------------------------------------------
# Run DISSECT directly on the CPU
# ---------------------------------------------------------------------------
cd "${CODE}"
python -u run_dissect.py

status=$?

echo "-----------------------------------------------------------------------"
echo "Finished:   $(date)"
echo "Exit code:  ${status}"

exit "${status}"