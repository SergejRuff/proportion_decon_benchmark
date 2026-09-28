#!/bin/bash
#SBATCH --job-name=music_mrp
#SBATCH --partition=standard96s:shared
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=180G
#SBATCH --time=24:00:00
#SBATCH --array=0-29
#SBATCH --output=/dev/null
#SBATCH --error=/dev/null

set -Eeuo pipefail

BENCHMARK=${1:-}

PROJ=/mnt/ceph-hdd/cold/nhr_ni_starter_26854
CODE=${PROJ}/bulk_deconvolution/proportion_decon_benchmark/methods_python/missing_rare_permutation_test
SCRIPT=run_music.R
LOGDIR=${CODE}/slurm_logs/${BENCHMARK:-unset}

mkdir -p "${LOGDIR}"
exec > "${LOGDIR}/${SLURM_JOB_NAME}-${SLURM_ARRAY_JOB_ID}_${SLURM_ARRAY_TASK_ID}.log" 2>&1

trap 'echo "Finished:   $(date) (exit $?)"' EXIT

case "${BENCHMARK}" in
  noise|missing|rare) ;;
  *) echo "usage: sbatch --array=0-N music.sbatch <noise|missing|rare>" >&2; exit 1 ;;
esac

echo "Job:        ${SLURM_JOB_NAME} (${SLURM_ARRAY_JOB_ID}_${SLURM_ARRAY_TASK_ID})"
echo "Benchmark:  ${BENCHMARK}"
echo "Node:       $(hostname)"
echo "CPUs:       ${SLURM_CPUS_PER_TASK}"
echo "Memory:     ${SLURM_MEM_PER_NODE:-unset} MB"
echo "Started:    $(date)"
echo "Rscript:    $(command -v Rscript)"
echo "-------------------------------------------------------------------"

export OMP_NUM_THREADS="${SLURM_CPUS_PER_TASK}"
export OPENBLAS_NUM_THREADS="${SLURM_CPUS_PER_TASK}"
export MKL_NUM_THREADS="${SLURM_CPUS_PER_TASK}"

cd "${CODE}"

Rscript --vanilla "${SCRIPT}" "${BENCHMARK}" "${SLURM_ARRAY_TASK_ID}"
