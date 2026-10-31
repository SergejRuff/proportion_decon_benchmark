#!/bin/bash
#SBATCH --job-name=rnasieve_time_ram
#SBATCH --partition=large96s
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=16
#SBATCH --mem=180G
#SBATCH --time=48:00:00
#SBATCH --array=0-29%10
#SBATCH --output=/dev/null
#SBATCH --error=/dev/null

# Reads the .h5ad written by convert_time_ram_to_h5ad.R, so run that first.
# Ten test sizes x three repeats. Training-size experiments are deep-learning only.

set -uo pipefail

# Each array task runs ONE size/series/repetition; its time limit is per run.
# Keep completed repetitions; run missing/failed ones. TRUE replaces results.
export OVERWRITE="${OVERWRITE:-FALSE}"

PROJ=/mnt/ceph-hdd/cold/nhr_ni_starter_26854
CODE=${PROJ}/bulk_deconvolution/proportion_decon_benchmark/run_time_ram_usage
SCRIPT=${CODE}/methods/rnasieve_time_ram.py
VENV=${RNASIEVE_VENV:-/user/sergej.ruff01/u25889/envs/tape/bin/activate}
SERIES=test

OUTPUT_ROOT="${TR_OUTPUT_ROOT:-${CODE}/output/hiv/size_scaling_v2}/rnasieve"
LOG_DIR=${OUTPUT_ROOT}/slurm_logs

mkdir -p "${OUTPUT_ROOT}" "${LOG_DIR}"

LOG_BASE=${SLURM_JOB_NAME}-${SERIES}-${SLURM_ARRAY_JOB_ID}-${SLURM_ARRAY_TASK_ID}
exec > >(tee -a "${LOG_DIR}/${LOG_BASE}.out") \
    2> >(tee -a "${LOG_DIR}/${LOG_BASE}.err" >&2)

echo "Overwrite existing measurements: ${OVERWRITE}"
echo "Job ID:      ${SLURM_ARRAY_JOB_ID} task ${SLURM_ARRAY_TASK_ID}"
echo "Node:        $(hostname)"
echo "Started:     $(date)"
echo "Script:      ${SCRIPT}"
echo "Series:      ${SERIES}"
echo "Output root: ${OUTPUT_ROOT}"
echo "CPUs:        ${SLURM_CPUS_PER_TASK:-unset}"
echo "Mem:         ${SLURM_MEM_PER_NODE:-unset}"

export OMP_NUM_THREADS=${SLURM_CPUS_PER_TASK:-1}
export MKL_NUM_THREADS=${SLURM_CPUS_PER_TASK:-1}
export OPENBLAS_NUM_THREADS=${SLURM_CPUS_PER_TASK:-1}

# shellcheck disable=SC1090
source "${VENV}"

echo "python:      $(which python)"
python --version
python -c "import anndata, rnasieve; print('anndata', anndata.__version__)"

cd "${CODE}"

python -u "${SCRIPT}" "${SLURM_ARRAY_TASK_ID}" --series "${SERIES}"
status=$?

echo "Finished: $(date) | exit: ${status}"
echo
echo "Measurements written:"
ls -la "${OUTPUT_ROOT}"/*.txt 2>/dev/null || true

exit "${status}"
