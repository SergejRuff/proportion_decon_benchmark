#!/bin/bash
#SBATCH --job-name=comp_expr_rpy
#SBATCH --partition=standard96s:shared
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=250G
#SBATCH --time=48:00:00
#SBATCH --output=/dev/null
#SBATCH --error=/dev/null

set -Eeuo pipefail

PROJ="/mnt/ceph-hdd/cold/nhr_ni_starter_26854"
REPO="${PROJ}/bulk_deconvolution/proportion_decon_benchmark"
SCRIPT="${REPO}/calculate_metrics/compare_expression_r_python.R"
OUTPUT_ROOT="${PROJ}/bulk_deconvolution/output/expression_r_impplots"
LOG_DIR="${OUTPUT_ROOT}/slurm_logs/comp_py_r_expr"

mkdir -p "${OUTPUT_ROOT}" "${LOG_DIR}"

LOG_BASE="${SLURM_JOB_NAME:-comp_expr_rpy}-${SLURM_JOB_ID:-manual}"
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
    echo "Completed stages are cached in ${OUTPUT_ROOT}/cache;" >&2
    echo "resubmitting will resume from there." >&2
    exit 143
}

trap on_exit EXIT
trap on_term TERM

echo "Job ID:       ${SLURM_JOB_ID:-manual}"
echo "Node:         $(hostname)"
echo "Started:      $(date)"
echo "R script:     ${SCRIPT}"
echo "Memory:       ${SLURM_MEM_PER_NODE:-unset} MB"
echo "CPUs:         ${SLURM_CPUS_PER_TASK:-8}"

if [[ ! -f "${SCRIPT}" ]]; then
    echo "ERROR: R script does not exist: ${SCRIPT}" >&2
    exit 1
fi

if ! command -v Rscript >/dev/null 2>&1; then
    echo "ERROR: Rscript was not found in PATH." >&2
    exit 1
fi

Rscript -e '
cat("R version: ", R.version.string, "\n", sep = "")
for (p in c("data.table", "matrixStats", "ragg")) {
    cat(p, ": ", tryCatch(as.character(packageVersion(p)),
        error = function(e) "not installed"), "\n", sep = "")
}
'

export OMP_NUM_THREADS=2
export OPENBLAS_NUM_THREADS=2
export MKL_NUM_THREADS=2
export NUMEXPR_NUM_THREADS=2

cd "${REPO}"

Rscript --vanilla "${SCRIPT}"

echo
echo "R script completed successfully."