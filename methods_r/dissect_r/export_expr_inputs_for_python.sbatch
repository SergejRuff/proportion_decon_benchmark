#!/bin/bash
#SBATCH --job-name=export_expr_inputs_py
#SBATCH --partition=standard96s:shared
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=120G
#SBATCH --time=06:00:00
#SBATCH --output=/dev/null
#SBATCH --error=/dev/null

set -euo pipefail

PROJ=/mnt/ceph-hdd/cold/nhr_ni_starter_26854
CODE=${PROJ}/bulk_deconvolution/proportion_decon_benchmark/methods_r/dissect_r
SIF=${PROJ}/bulk_deconvolution/code/container/r-torch.sif

OUTPUT_ROOT=${PROJ}/bulk_deconvolution/output/r_implementations/dissect_10seeds_default5
LOG_DIR=${OUTPUT_ROOT}/slurm_logs/export_python

mkdir -p "${OUTPUT_ROOT}" "${LOG_DIR}"

LOG_BASE=${SLURM_JOB_NAME}-${SLURM_JOB_ID}
exec > >(tee -a "${LOG_DIR}/${LOG_BASE}.out") \
     2> >(tee -a "${LOG_DIR}/${LOG_BASE}.err" >&2)

echo "Job ID:      ${SLURM_JOB_ID}"
echo "Node:        $(hostname)"
echo "Started:     $(date)"
echo "Code:        ${CODE}"
echo "Container:   ${SIF}"
echo "Output root: ${OUTPUT_ROOT}"
echo "CPUs:        ${SLURM_CPUS_PER_TASK:-unset}"

module load apptainer

apptainer exec \
  --bind "${PROJ}:${PROJ}" \
  --pwd "${CODE}" \
  "${SIF}" \
  bash -s <<'CONTAINER_SCRIPT'
set -euo pipefail

echo "Inside container"
echo "Working directory: $(pwd)"
echo "Rscript: $(which Rscript)"

Rscript -e 'cat("R version:", R.version.string, "\n");
            cat("Matrix:", as.character(tryCatch(packageVersion("Matrix"),
                                                 error = function(e) "missing")), "\n")'

Rscript export_expr_input_python.R
CONTAINER_SCRIPT

echo "Finished: $(date)"

echo
echo "Output sizes:"
du -sh "${OUTPUT_ROOT}/needed_for_expr/python"/* 2>/dev/null || true
