#!/bin/bash
#SBATCH --job-name=bayes_realbulk
#SBATCH --partition=large96s
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=20
#SBATCH --mem=250G
#SBATCH --time=48:00:00
#SBATCH --array=0-7
#SBATCH --output=/dev/null
#SBATCH --error=/dev/null

set -Eeuo pipefail

# Set TRUE to replace existing results; also accepts OVERWRITE=TRUE sbatch ...
export OVERWRITE="${OVERWRITE:-FALSE}"

PROJ="/mnt/ceph-hdd/cold/nhr_ni_starter_26854/bulk_deconvolution"
CODE="${PROJ}/proportion_decon_benchmark/methods_python/run_meth_realbulk"
SCRIPT="${CODE}/bayesprism_real_hpc.R"
OUTPUT_ROOT="${PROJ}/output/bayesprism_real"
LOG_DIR="${OUTPUT_ROOT}/slurm_logs"

mkdir -p "${OUTPUT_ROOT}" "${LOG_DIR}"

LOG_BASE="${SLURM_JOB_NAME:-bayes_realbulk}-${SLURM_ARRAY_JOB_ID:-${SLURM_JOB_ID:-manual}}_${SLURM_ARRAY_TASK_ID:-all}"
STDOUT_LOG="${LOG_DIR}/${LOG_BASE}.out"
STDERR_LOG="${LOG_DIR}/${LOG_BASE}.err"

exec > >(tee -a "${STDOUT_LOG}") \
     2> >(tee -a "${STDERR_LOG}" >&2)

on_exit() {
    exit_code=$?
    echo
    echo "Finished:  $(date)"
    echo "Exit code: ${exit_code}"
    exit "${exit_code}"
}

on_term() {
    echo >&2
    echo "Received SIGTERM at $(date) - likely walltime." >&2
    exit 143
}

trap on_exit EXIT
trap on_term TERM

echo "Overwrite existing results: ${OVERWRITE}"
echo "Job ID:       ${SLURM_JOB_ID:-manual}"
echo "Array task:   ${SLURM_ARRAY_TASK_ID:-all}"
echo "Job name:     ${SLURM_JOB_NAME:-bayes_realbulk}"
echo "Node:         $(hostname)"
echo "Started:      $(date)"
echo "R script:     ${SCRIPT}"
echo "Output root:  ${OUTPUT_ROOT}"
echo "CPUs:         ${SLURM_CPUS_PER_TASK:-20}"
echo "Memory:       ${SLURM_MEM_PER_NODE:-unset} MB"

if [[ ! -f "${SCRIPT}" ]]; then
    echo "ERROR: R script does not exist: ${SCRIPT}" >&2
    exit 1
fi

if ! command -v Rscript >/dev/null 2>&1; then
    echo "ERROR: Rscript was not found in PATH." >&2
    exit 1
fi

echo
echo "Rscript: $(command -v Rscript)"

Rscript -e '
cat("R version: ", R.version.string, "\n", sep = "")
for (p in c("BayesPrism", "Seurat", "SeuratObject", "SingleCellExperiment")) {
    cat(p, ": ", tryCatch(as.character(packageVersion(p)),
        error = function(e) "not installed"), "\n", sep = "")
}
'

echo
echo "Free space on the output filesystem:"
df -h "${OUTPUT_ROOT}"

export OMP_NUM_THREADS="${SLURM_CPUS_PER_TASK:-20}"
export OPENBLAS_NUM_THREADS="${SLURM_CPUS_PER_TASK:-20}"
export MKL_NUM_THREADS="${SLURM_CPUS_PER_TASK:-20}"

cd "${CODE}"

echo
echo "Running: Rscript --vanilla ${SCRIPT} ${SLURM_ARRAY_TASK_ID:-}"
echo

Rscript --vanilla "${SCRIPT}" ${SLURM_ARRAY_TASK_ID:+"${SLURM_ARRAY_TASK_ID}"}

echo
echo "R script completed successfully."
