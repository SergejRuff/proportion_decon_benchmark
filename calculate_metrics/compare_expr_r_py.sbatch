#!/bin/bash
#SBATCH --job-name=comp_expr_rpy
#SBATCH --partition=standard96s:shared
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=120G
#SBATCH --time=06:00:00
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

trap on_exit EXIT

echo "Job ID:       ${SLURM_JOB_ID:-manual}"
echo "Job name:     ${SLURM_JOB_NAME:-comp_expr_rpy}"
echo "Node:         $(hostname)"
echo "Started:      $(date)"
echo "Repository:   ${REPO}"
echo "R script:     ${SCRIPT}"
echo "Output root:  ${OUTPUT_ROOT}"
echo "Log directory:${LOG_DIR}"
echo "CPUs:         ${SLURM_CPUS_PER_TASK:-8}"

if [[ ! -d "${REPO}" ]]; then
    echo "ERROR: Repository does not exist: ${REPO}" >&2
    exit 1
fi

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
cat(
    "Matrix: ",
    tryCatch(
        as.character(packageVersion("Matrix")),
        error = function(e) "not installed"
    ),
    "\n",
    sep = ""
)
'

export OMP_NUM_THREADS="${SLURM_CPUS_PER_TASK:-8}"
export OPENBLAS_NUM_THREADS="${SLURM_CPUS_PER_TASK:-8}"
export MKL_NUM_THREADS="${SLURM_CPUS_PER_TASK:-8}"
export NUMEXPR_NUM_THREADS="${SLURM_CPUS_PER_TASK:-8}"

cd "${REPO}"

echo
echo "Working directory: $(pwd)"
echo "Running: Rscript --vanilla ${SCRIPT}"
echo

Rscript --vanilla "${SCRIPT}"

echo
echo "R script completed successfully."