#!/bin/bash

#SBATCH --job-name=dissect_baseline
#SBATCH --partition=standard96:shared
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=16
#SBATCH --time=48:00:00
#SBATCH --array=0-7
#SBATCH --output=/dev/null
#SBATCH --error=/dev/null

set -uo pipefail

# Set TRUE to replace existing results; also accepts OVERWRITE=TRUE sbatch ...
export OVERWRITE="${OVERWRITE:-FALSE}"

CODE=/mnt/ceph-hdd/cold/nhr_ni_starter_26854/bulk_deconvolution/proportion_decon_benchmark/methods_python/run_meth_realbulk/dissect_tape_baseline
VENV=/mnt/vast-nhr/home/sergej.ruff01/u25889/envs/dissect

LOGDIR="${CODE}/slurm_logs"
mkdir -p "${LOGDIR}"

LOG="${LOGDIR}/${SLURM_JOB_NAME}-${SLURM_ARRAY_JOB_ID}_${SLURM_ARRAY_TASK_ID}.log"

exec > "${LOG}" 2>&1

source "${VENV}/bin/activate"

# Force CPU execution
export CUDA_VISIBLE_DEVICES=""

export OMP_NUM_THREADS="${SLURM_CPUS_PER_TASK}"
export MKL_NUM_THREADS="${SLURM_CPUS_PER_TASK}"
export OPENBLAS_NUM_THREADS="${SLURM_CPUS_PER_TASK}"
export NUMEXPR_NUM_THREADS="${SLURM_CPUS_PER_TASK}"

echo "Overwrite existing results: ${OVERWRITE}"
echo "Job:         ${SLURM_JOB_NAME} (${SLURM_ARRAY_JOB_ID}_${SLURM_ARRAY_TASK_ID})"
echo "Array task:  ${SLURM_ARRAY_TASK_ID}"
echo "Node:        $(hostname)"
echo "CPUs:        ${SLURM_CPUS_PER_TASK}"
echo "Started:     $(date)"
echo "Code:        ${CODE}"
echo "Environment: ${VENV}"
echo "Python:      $(which python)"

python --version

echo "-----------------------------------------------------------------------"

cd "${CODE}" || exit 1

python -u dissect_baseline.py "${SLURM_ARRAY_TASK_ID}"

status=$?

echo "-----------------------------------------------------------------------"
echo "Finished:    $(date)"
echo "Exit code:   ${status}"

deactivate || true

exit "${status}"
