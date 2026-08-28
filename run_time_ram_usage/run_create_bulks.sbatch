#!/bin/bash
#SBATCH --job-name=create_bulks
#SBATCH --partition=standard96s:shared
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=240G
#SBATCH --time=24:00:00
#SBATCH --array=1-20
#SBATCH --output=/dev/null
#SBATCH --error=/dev/null

set -euo pipefail

PROJ=/mnt/ceph-hdd/cold/nhr_ni_starter_26854
CODE=${PROJ}/bulk_deconvolution/proportion_decon_benchmark/run_time_ram_usage
SIF=${PROJ}/bulk_deconvolution/code/container/r-torch.sif

OUTPUT_ROOT=${PROJ}/bulk_deconvolution/data/data_derived/dengue/time_ram
LOG_DIR=${OUTPUT_ROOT}/slurm_logs

mkdir -p "${OUTPUT_ROOT}" "${LOG_DIR}"

# ---- task index -> (split, n_bulk_samples) ---------------------------------
SPLITS=(
  train train train train train train train train train train
  test  test  test  test  test  test  test  test  test  test
)
SIZES=(
  1000 1668 2783 4642 7743 12915 21544 35938 59948 100000
  100 278 774 2154 5995 16681 46416 129155 359381 1000000
)

IDX=$((SLURM_ARRAY_TASK_ID - 1))
SPLIT=${SPLITS[$IDX]}
NSIZE=${SIZES[$IDX]}

LOG_BASE=${SLURM_JOB_NAME}-${SLURM_ARRAY_JOB_ID}-${SLURM_ARRAY_TASK_ID}-${SPLIT}-${NSIZE}
exec > >(tee -a "${LOG_DIR}/${LOG_BASE}.out") \
     2> >(tee -a "${LOG_DIR}/${LOG_BASE}.err" >&2)

echo "Job ID:      ${SLURM_ARRAY_JOB_ID} task ${SLURM_ARRAY_TASK_ID}"
echo "Node:        $(hostname)"
echo "Started:     $(date)"
echo "Code:        ${CODE}"
echo "Container:   ${SIF}"
echo "Output root: ${OUTPUT_ROOT}"
echo "Split:       ${SPLIT}"
echo "Bulks:       ${NSIZE}"
echo "CPUs:        ${SLURM_CPUS_PER_TASK:-unset}"
echo "Mem:         ${SLURM_MEM_PER_NODE:-unset}"

module load apptainer

apptainer exec \
  --bind "${PROJ}:${PROJ}" \
  --pwd "${CODE}" \
  --env "SPLIT=${SPLIT}" \
  --env "NSIZE=${NSIZE}" \
  "${SIF}" \
  bash -s <<'CONTAINER_SCRIPT'
set -euo pipefail

echo "Inside container"
echo "Working directory: $(pwd)"
echo "Rscript: $(which Rscript)"

Rscript -e 'cat("R version:", R.version.string, "\n");
            cat("Seurat:", as.character(tryCatch(packageVersion("Seurat"),
                                                 error = function(e) "missing")), "\n")'

Rscript create_bulks.R "${SPLIT}" "${NSIZE}"
CONTAINER_SCRIPT

echo "Finished: $(date)"

echo
echo "Output sizes:"
du -sh "${OUTPUT_ROOT}/${SPLIT}_time_ram"/*.rds 2>/dev/null || true