#!/bin/bash
#SBATCH --job-name=h5ad_convert
#SBATCH --partition=standard96s:shared
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=240G
#SBATCH --time=24:00:00
#SBATCH --array=0-22%12
#SBATCH --output=/dev/null
#SBATCH --error=/dev/null

# Converts the dengue time/RAM inputs to .h5ad with quasar_h5adexporter().
# The container IS required here: the script sources quasar.
#
#   task  0-9   train_time_ram/train_bulk_n<N>.rds
#   task 10-19  test_time_ram/test_bulk_n<N>.rds
#   task 20     train_bulk_n10000_trainstandard.rds
#   task 21     test_bulk_n1000_teststandard.rds
#   task 22     train_dengue.RDS  (single cell reference)

set -uo pipefail

PROJ=/mnt/ceph-hdd/cold/nhr_ni_starter_26854
CODE=${PROJ}/bulk_deconvolution/proportion_decon_benchmark/run_time_ram_usage
SIF=${PROJ}/bulk_deconvolution/code/container/r-torch.sif

OUTPUT_ROOT=${PROJ}/bulk_deconvolution/data/data_derived/dengue/time_ram/h5ad
LOG_DIR=${CODE}/output/h5ad_convert/slurm_logs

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
set -uo pipefail

echo "Inside container"
echo "Working directory: $(pwd)"
echo "Rscript: $(which Rscript)"

Rscript -e 'cat("R version:", R.version.string, "\n");
            for (p in c("Seurat", "Matrix", "rhdf5"))
              cat(p, ":", as.character(tryCatch(packageVersion(p),
                  error = function(e) "MISSING")), "\n")'

Rscript methods/convert_time_ram_to_h5ad.R "${TASK_ID}"
CONTAINER_SCRIPT

status=$?

echo "Finished: $(date) | exit: ${status}"
echo
echo "Converted so far:"
find "${OUTPUT_ROOT}" -name '*.h5ad' -printf '%10s  %p\n' 2>/dev/null | sort -k2 || true

exit "${status}"