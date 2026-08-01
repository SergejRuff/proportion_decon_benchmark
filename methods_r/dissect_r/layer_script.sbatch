#!/bin/bash
#SBATCH --job-name=build_dissect_expr_inputs
#SBATCH --partition=standard96s:shared
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=180G
#SBATCH --time=08:00:00
#SBATCH --output=/dev/null
#SBATCH --error=/dev/null

set -euo pipefail

PROJ=/mnt/ceph-hdd/cold/nhr_ni_starter_26854
CODE=${PROJ}/bulk_deconvolution/proportion_decon_benchmark/methods_r/dissect_r
SIF=${PROJ}/bulk_deconvolution/code/container/r-torch.sif

OUTPUT_ROOT=${PROJ}/bulk_deconvolution/output/r_implementations/dissect_10seeds_default5
LOG_DIR=${OUTPUT_ROOT}/slurm_logs/build_inputs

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
echo "Memory:      ${SLURM_MEM_PER_NODE:-unset} MB"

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
            for (p in c("Matrix", "Seurat", "SeuratObject")) {
              cat(p, ":", as.character(tryCatch(packageVersion(p),
                                                error = function(e) "missing")), "\n")
            }'

Rscript create_layer_dissect.R
CONTAINER_SCRIPT

echo "Finished: $(date)"
