#!/bin/bash
#SBATCH --job-name=bayesprism_time_ram
#SBATCH --partition=large96s
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=20
#SBATCH --time=08:00:00
#SBATCH --array=0-49%10
#SBATCH --output=/dev/null
#SBATCH --error=/dev/null

# 10 HIV test sizes (10 ... 5,000) x 5 repeats with different seeds.
# Tasks 0-9 are repeat 1 of every size, 10-19 repeat 2, and so on;
# "Rscript methods/bayesprism_time_ram.R list" prints the full table.

set -uo pipefail

# Each array task runs ONE size/series/repetition; its time limit is per run.
# Keep completed repetitions; run missing/failed ones. TRUE replaces results.
export OVERWRITE="${OVERWRITE:-FALSE}"

PROJ=/mnt/ceph-hdd/cold/nhr_ni_starter_26854
CODE=${PROJ}/bulk_deconvolution/proportion_decon_benchmark/run_time_ram_usage

OUTPUT_ROOT="${TR_OUTPUT_ROOT:-${CODE}/output/hiv/size_scaling_v2}/bayesprism"
LOG_DIR=${OUTPUT_ROOT}/slurm_logs

mkdir -p "${OUTPUT_ROOT}" "${LOG_DIR}"

LOG_BASE=${SLURM_JOB_NAME}-${SLURM_ARRAY_JOB_ID}-${SLURM_ARRAY_TASK_ID}
exec > >(tee -a "${LOG_DIR}/${LOG_BASE}.out") \
    2> >(tee -a "${LOG_DIR}/${LOG_BASE}.err" >&2)

echo "Overwrite existing measurements: ${OVERWRITE}"
echo "Job ID:      ${SLURM_ARRAY_JOB_ID} task ${SLURM_ARRAY_TASK_ID}"
echo "Node:        $(hostname)"
echo "Started:     $(date)"
echo "Code:        ${CODE}"
echo "Output root: ${OUTPUT_ROOT}"
echo "CPUs:        ${SLURM_CPUS_PER_TASK:-unset}"
echo "Mem:         ${SLURM_MEM_PER_NODE:-unset}"

# BayesPrism runs directly on the node - no container.
# Override the module name with R_MODULE if it differs on this cluster.
if command -v module >/dev/null 2>&1; then
  module load "${R_MODULE:-r}" 2>/dev/null \
    || echo "note: could not load module '${R_MODULE:-r}', using Rscript from PATH"
fi

cd "${CODE}"

echo "Rscript:     $(command -v Rscript || echo NOT FOUND)"
if ! command -v Rscript >/dev/null 2>&1; then
  echo "Rscript is not available - set R_MODULE to the correct module name" >&2
  exit 2
fi

# run.prism forks n.cores workers; leave BLAS single-threaded so the two
# do not multiply into a thread explosion on a shared node
export OMP_NUM_THREADS=1
export OPENBLAS_NUM_THREADS=1
export MKL_NUM_THREADS=1

Rscript -e 'cat("R version:", R.version.string, "\n");
            for (p in c("BayesPrism", "Seurat", "SingleCellExperiment", "Matrix"))
              cat(p, ":", as.character(tryCatch(packageVersion(p),
                  error = function(e) "MISSING")), "\n")'

Rscript methods/bayesprism_time_ram.R "${SLURM_ARRAY_TASK_ID}"
status=$?

echo "Finished: $(date) | exit: ${status}"
echo
echo "Measurements written:"
ls -la "${OUTPUT_ROOT}"/*.txt 2>/dev/null || true

exit "${status}"
