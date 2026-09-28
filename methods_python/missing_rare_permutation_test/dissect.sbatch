#!/bin/bash
#SBATCH --job-name=dissect_mrp
#SBATCH --partition=standard96:shared
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=16
#SBATCH --time=48:00:00
#SBATCH --array=0-29
#SBATCH --output=/dev/null
#SBATCH --error=/dev/null

set -euo pipefail

BENCHMARK=${1:-}

PROJ=/mnt/ceph-hdd/cold/nhr_ni_starter_26854
CODE=${PROJ}/bulk_deconvolution/proportion_decon_benchmark/methods_python/missing_rare_permutation_test
VENV=/mnt/vast-nhr/home/sergej.ruff01/u25889/envs/dissect
LOGDIR=${CODE}/slurm_logs/${BENCHMARK:-unset}

mkdir -p "${LOGDIR}"
exec > "${LOGDIR}/${SLURM_JOB_NAME}-${SLURM_ARRAY_JOB_ID}_${SLURM_ARRAY_TASK_ID}.log" 2>&1

trap 'echo "Finished:   $(date) (exit $?)"' EXIT

case "${BENCHMARK}" in
  noise|missing|rare) ;;
  *) echo "usage: sbatch --array=0-N dissect.sbatch <noise|missing|rare>" >&2; exit 1 ;;
esac

source "${VENV}/bin/activate"

export CUDA_VISIBLE_DEVICES=""
export OMP_NUM_THREADS="${SLURM_CPUS_PER_TASK}"
export MKL_NUM_THREADS="${SLURM_CPUS_PER_TASK}"
export OPENBLAS_NUM_THREADS="${SLURM_CPUS_PER_TASK}"
export NUMEXPR_NUM_THREADS="${SLURM_CPUS_PER_TASK}"

echo "Job:        ${SLURM_JOB_NAME} (${SLURM_ARRAY_JOB_ID}_${SLURM_ARRAY_TASK_ID})"
echo "Benchmark:  ${BENCHMARK}"
echo "Node:       $(hostname)"
echo "CPUs:       ${SLURM_CPUS_PER_TASK}"
echo "Started:    $(date)"
echo "Python:     $(which python) ($(python --version 2>&1))"
echo "-------------------------------------------------------------------"

cd "${CODE}"

python -u run_dissect.py "${BENCHMARK}" "${SLURM_ARRAY_TASK_ID}"
