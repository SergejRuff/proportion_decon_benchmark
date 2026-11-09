#!/bin/bash
#SBATCH --job-name=omicstweezer_mrp
#SBATCH --partition=grete:shared
#SBATCH --gpus=1
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=16
#SBATCH --time=48:00:00
#SBATCH --array=0-7
#SBATCH --output=/dev/null
#SBATCH --error=/dev/null

set -euo pipefail


PROJ=/mnt/ceph-hdd/cold/nhr_ni_starter_26854
CODE=${PROJ}/bulk_deconvolution/proportion_decon_benchmark/methods_python/missing_rare_permutation_test
OMICS=${PROJ}/bulk_deconvolution/OmicsTweezer
ENV=/user/sergej.ruff01/u25889/envs/OmicsTweezer
source "${CODE}/resolve_task.sh" "${1:-noise}"

LOGDIR=${CODE}/slurm_logs/${BENCHMARK}

mkdir -p "${LOGDIR}"
exec > "${LOGDIR}/${SLURM_JOB_NAME}-${SLURM_ARRAY_JOB_ID}_${SLURM_ARRAY_TASK_ID}.log" 2>&1

trap 'rc=$?; echo "Finished:   $(date) (exit ${rc})"' EXIT

case "${BENCHMARK}" in
  baseline|noise|missing|rare|shift) ;;
  all) echo "array task ${SLURM_ARRAY_TASK_ID} is beyond the last benchmark task, nothing to do"; exit 0 ;;
  *) echo "usage: sbatch omicstweezer.sbatch [baseline|noise|missing|rare|shift]   (no argument: noise; submit.sh selects unfinished tasks)" >&2; exit 1 ;;
esac

unset PYTHONHOME
unset PYTHONPATH

source "${ENV}/bin/activate"

export PYTHONPATH="${OMICS}"
export CUDA_VISIBLE_DEVICES=""
export OMP_NUM_THREADS="${SLURM_CPUS_PER_TASK}"
export MKL_NUM_THREADS="${SLURM_CPUS_PER_TASK}"
export OPENBLAS_NUM_THREADS="${SLURM_CPUS_PER_TASK}"
export NUMEXPR_NUM_THREADS="${SLURM_CPUS_PER_TASK}"

echo "Job:        ${SLURM_JOB_NAME} (${SLURM_ARRAY_JOB_ID}_${SLURM_ARRAY_TASK_ID})"
echo "Benchmark:  ${BENCHMARK} (task ${TASK_ID})"
echo "Node:       $(hostname)"
echo "CPUs:       ${SLURM_CPUS_PER_TASK}"
echo "Started:    $(date)"
echo "Python:     $(which python) ($(python --version 2>&1))"
echo "-------------------------------------------------------------------"

cd "${CODE}"

python -u run_omicstweezer.py "${BENCHMARK}" "${TASK_ID}"
