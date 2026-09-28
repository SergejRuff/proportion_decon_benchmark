#!/bin/bash
#SBATCH --job-name=bayesprism_mrp
#SBATCH --partition=standard96s:shared
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=20
#SBATCH --mem=250G
#SBATCH --time=48:00:00
#SBATCH --array=0-29
#SBATCH --output=/dev/null
#SBATCH --error=/dev/null

set -Eeuo pipefail

BENCHMARK=${1:-}

PROJ=/mnt/ceph-hdd/cold/nhr_ni_starter_26854
CODE=${PROJ}/bulk_deconvolution/proportion_decon_benchmark/methods_python/missing_rare_permutation_test
SCRIPT=run_bayesprism.R
LOGDIR=${CODE}/slurm_logs/${BENCHMARK:-unset}

mkdir -p "${LOGDIR}"
exec > "${LOGDIR}/${SLURM_JOB_NAME}-${SLURM_ARRAY_JOB_ID}_${SLURM_ARRAY_TASK_ID}.log" 2>&1

trap 'echo "Finished:   $(date) (exit $?)"' EXIT

case "${BENCHMARK}" in
  noise|missing|rare) ;;
  *) echo "usage: sbatch --array=0-N bayesprism.sbatch <noise|missing|rare>" >&2; exit 1 ;;
esac

echo "Job:        ${SLURM_JOB_NAME} (${SLURM_ARRAY_JOB_ID}_${SLURM_ARRAY_TASK_ID})"
echo "Benchmark:  ${BENCHMARK}"
echo "Node:       $(hostname)"
echo "CPUs:       ${SLURM_CPUS_PER_TASK}"
echo "Memory:     ${SLURM_MEM_PER_NODE:-unset} MB"
echo "Started:    $(date)"
echo "Rscript:    $(command -v Rscript)"
echo "-------------------------------------------------------------------"

export OMP_NUM_THREADS=1
export OPENBLAS_NUM_THREADS=1
export MKL_NUM_THREADS=1

cd "${CODE}"

Rscript --vanilla "${SCRIPT}" "${BENCHMARK}" "${SLURM_ARRAY_TASK_ID}"
