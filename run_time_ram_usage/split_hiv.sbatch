#!/bin/bash
#SBATCH --job-name=split_hiv
#SBATCH --partition=standard96s:shared
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=120G
#SBATCH --time=04:00:00
#SBATCH --output=/dev/null
#SBATCH --error=/dev/null

# Splits HIV_blood_processed.rds by donor into train_hiv.RDS / test_hiv.RDS.
# Run this first, then run_create_bulks.sbatch, then convert_h5ad.sbatch.

set -euo pipefail

PROJ=/mnt/ceph-hdd/cold/nhr_ni_starter_26854
CODE=${PROJ}/bulk_deconvolution/proportion_decon_benchmark/run_time_ram_usage
SIF=${PROJ}/bulk_deconvolution/code/container/r-torch.sif

OUTPUT_ROOT=${PROJ}/bulk_deconvolution/data/data_derived/hiv_data/time_ram
LOG_DIR=${OUTPUT_ROOT}/slurm_logs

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

module load apptainer

apptainer exec \
  --bind "${PROJ}:${PROJ}" \
  --pwd "${CODE}" \
  "${SIF}" \
  bash -s <<'CONTAINER_SCRIPT'
set -euo pipefail

Rscript -e 'cat("R version:", R.version.string, "\n");
            cat("Seurat:", as.character(tryCatch(packageVersion("Seurat"),
                                                 error = function(e) "missing")), "\n")'

Rscript split_hiv.R
CONTAINER_SCRIPT

echo "Finished: $(date)"
ls -lh "${OUTPUT_ROOT}"/train_hiv.RDS "${OUTPUT_ROOT}"/test_hiv.RDS 2>/dev/null || true
