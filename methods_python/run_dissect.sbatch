#!/bin/bash
#SBATCH --job-name=dissect_covid
#SBATCH --partition=standard96:shared
#SBATCH --gres=gpu:a100:1
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=16
#SBATCH --time=08:00:00
#SBATCH --output=slurm_logs/%x-%j.out
#SBATCH --error=slurm_logs/%x-%j.err
# Optional:
##SBATCH --mem=64G
##SBATCH --mail-type=END,FAIL
##SBATCH --mail-user=sergej.ruff@tiho-hannover.de

set -uo pipefail

# ---------------------------------------------------------------------------
# Paths
# ---------------------------------------------------------------------------
CODE=/mnt/ceph-hdd/cold/nhr_ni_starter_26854/bulk_deconvolution/proportion_decon_benchmark/methods_python
VENV=/mnt/vast-nhr/home/sergej.ruff01/u25889/envs/dissect

# ---------------------------------------------------------------------------
# Activate uv environment
# ---------------------------------------------------------------------------
source "${VENV}/bin/activate"

# Force CPU execution
export CUDA_VISIBLE_DEVICES=""

# Restrict numerical libraries to the allocated CPU count
export OMP_NUM_THREADS="${SLURM_CPUS_PER_TASK}"
export MKL_NUM_THREADS="${SLURM_CPUS_PER_TASK}"
export OPENBLAS_NUM_THREADS="${SLURM_CPUS_PER_TASK}"
export NUMEXPR_NUM_THREADS="${SLURM_CPUS_PER_TASK}"

echo "Job:         ${SLURM_JOB_NAME} (${SLURM_JOB_ID})"
echo "Node:        $(hostname)"
echo "CPUs:        ${SLURM_CPUS_PER_TASK}"
echo "Started:     $(date)"
echo "Code:        ${CODE}"
echo "Environment: ${VENV}"
echo "Python:      $(which python)"
python --version
echo "-----------------------------------------------------------------------"

# ---------------------------------------------------------------------------
# Run DISSECT on CPU
# ---------------------------------------------------------------------------
cd "${CODE}" || exit 1

srun python -u run_dissect.py
status=$?

echo "-----------------------------------------------------------------------"
echo "Finished:    $(date)"
echo "Exit code:   ${status}"

deactivate || true
exit "${status}"