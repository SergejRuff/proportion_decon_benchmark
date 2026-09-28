#!/bin/bash
#SBATCH --job-name=create_bulks
#SBATCH --partition=standard96s:shared
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=240G
#SBATCH --time=24:00:00
#SBATCH --array=0-19
#SBATCH --output=/dev/null
#SBATCH --error=/dev/null

# task 0-9    training pseudobulks, n = 100 ... 100,000  (from train_hiv.RDS)
# task 10-19  test pseudobulks,     n = 100 ... 100,000  (from test_hiv.RDS)
# Needs split_hiv.sbatch to have finished.

set -euo pipefail

PROJ=/mnt/ceph-hdd/cold/nhr_ni_starter_26854
CODE=${PROJ}/bulk_deconvolution/proportion_decon_benchmark/run_time_ram_usage
SIF=${PROJ}/bulk_deconvolution/code/container/r-torch.sif

OUTPUT_ROOT=${PROJ}/bulk_deconvolution/data/data_derived/hiv_data/time_ram
LOG_DIR=${OUTPUT_ROOT}/slurm_logs

mkdir -p "${OUTPUT_ROOT}" "${LOG_DIR}"

LOG_BASE=${SLURM_JOB_NAME}-${SLURM_ARRAY_JOB_ID}-${SLURM_ARRAY_TASK_ID}
exec > >(tee -a "${LOG_DIR}/${LOG_BASE}.out") \
     2> >(tee -a "${LOG_DIR}/${LOG_BASE}.err" >&2)

echo "Job ID:      ${SLURM_ARRAY_JOB_ID} task ${SLURM_ARRAY_TASK_ID}"
echo "Node:        $(hostname)"
echo "Started:     $(date)"
echo "Code:        ${CODE}"
echo "Container:   ${SIF}"
echo "Output root: ${OUTPUT_ROOT}"
echo "CPUs:        ${SLURM_CPUS_PER_TASK:-unset}"
echo "Mem:         ${SLURM_MEM_PER_NODE:-unset}"

module load apptainer

apptainer exec \
  --bind "${PROJ}:${PROJ}" \
  --pwd "${CODE}" \
  --env "TASK_ID=${SLURM_ARRAY_TASK_ID}" \
  "${SIF}" \
  bash -s <<'CONTAINER_SCRIPT'
set -euo pipefail

echo "Inside container"
echo "Working directory: $(pwd)"
echo "Rscript: $(which Rscript)"

Rscript -e 'cat("R version:", R.version.string, "\n");
            cat("Seurat:", as.character(tryCatch(packageVersion("Seurat"),
                                                 error = function(e) "missing")), "\n")'

Rscript create_bulks.R "${TASK_ID}"
CONTAINER_SCRIPT

echo "Finished: $(date)"

echo
echo "Output sizes:"
du -sh "${OUTPUT_ROOT}"/train_time_ram/*.rds "${OUTPUT_ROOT}"/test_time_ram/*.rds 2>/dev/null || true
