#!/bin/bash
#SBATCH --job-name=mead_time_ram
#SBATCH --partition=standard96s:shared
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=240G
#SBATCH --time=24:00:00
#SBATCH --array=0-9%10
#SBATCH --output=/dev/null
#SBATCH --error=/dev/null

set -uo pipefail

PROJ=/mnt/ceph-hdd/cold/nhr_ni_starter_26854
CODE=${PROJ}/bulk_deconvolution/proportion_decon_benchmark/run_time_ram_usage

OUTPUT_ROOT=${CODE}/output/mead
LOG_DIR=${OUTPUT_ROOT}/slurm_logs

mkdir -p "${OUTPUT_ROOT}" "${LOG_DIR}"

# task index -> number of test pseudobulks
SIZES=(100 278 774 2154 5995 16681 46416 129155 359381 1000000)
NSIZE=${SIZES[${SLURM_ARRAY_TASK_ID}]}

LOG_BASE=${SLURM_JOB_NAME}-${SLURM_ARRAY_JOB_ID}-${SLURM_ARRAY_TASK_ID}-n${NSIZE}
exec > >(tee -a "${LOG_DIR}/${LOG_BASE}.out") \
    2> >(tee -a "${LOG_DIR}/${LOG_BASE}.err" >&2)

echo "Job ID:      ${SLURM_ARRAY_JOB_ID} task ${SLURM_ARRAY_TASK_ID}"
echo "Node:        $(hostname)"
echo "Started:     $(date)"
echo "Code:        ${CODE}"
echo "Output root: ${OUTPUT_ROOT}"
echo "Bulks:       ${NSIZE}"
echo "CPUs:        ${SLURM_CPUS_PER_TASK:-unset}"
echo "Mem:         ${SLURM_MEM_PER_NODE:-unset}"

# MEAD runs directly on the node - no container.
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

# keep BLAS from oversubscribing the allocated cores
export OMP_NUM_THREADS=${SLURM_CPUS_PER_TASK:-1}
export OPENBLAS_NUM_THREADS=${SLURM_CPUS_PER_TASK:-1}
export MKL_NUM_THREADS=${SLURM_CPUS_PER_TASK:-1}

Rscript -e 'cat("R version:", R.version.string, "\n");
            for (p in c("MEAD", "Seurat", "SingleCellExperiment", "Matrix"))
              cat(p, ":", as.character(tryCatch(packageVersion(p),
                  error = function(e) "MISSING")), "\n")'

Rscript methods/mead_time_ram.R "${NSIZE}"
status=$?

echo "Finished: $(date) | exit: ${status}"
echo
echo "Measurements written:"
ls -la "${OUTPUT_ROOT}"/*.txt 2>/dev/null || true

exit "${status}"