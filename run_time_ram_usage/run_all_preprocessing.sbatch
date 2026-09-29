#!/bin/bash
#SBATCH --job-name=hiv_time_ram_prep
#SBATCH --partition=standard96s:shared
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=240G
#SBATCH --time=48:00:00
#SBATCH --output=/dev/null
#SBATCH --error=/dev/null

# Runs the whole HIV time/RAM data preparation in one job, in order:
#
#   1. split_hiv.R                  donor split -> train_hiv.RDS / test_hiv.RDS
#   2. create_bulks.R  (all tasks)  training (100 ... 100,000) + test (10 ... 5,000) pseudobulks
#   3. convert_time_ram_to_h5ad.R   every bulk + the single-cell reference -> .h5ad
#
# The individual steps can still be run on their own with split_hiv.sbatch,
# run_create_bulks.sbatch and convert_h5ad.sbatch. Afterwards submit the
# method sbatch scripts in methods/, and when they are done run
# collect_results.R.
#
#   sbatch run_all_preprocessing.sbatch
#   STEPS="bulks convert" sbatch run_all_preprocessing.sbatch   # skip the split

set -euo pipefail

STEPS=${STEPS:-split bulks convert}

PROJ=/mnt/ceph-hdd/cold/nhr_ni_starter_26854
CODE=${PROJ}/bulk_deconvolution/proportion_decon_benchmark/run_time_ram_usage
SIF=${PROJ}/bulk_deconvolution/code/container/r-torch.sif

OUTPUT_ROOT=${PROJ}/bulk_deconvolution/data/data_derived/hiv_data/time_ram
LOG_DIR=${OUTPUT_ROOT}/slurm_logs

mkdir -p "${OUTPUT_ROOT}" "${LOG_DIR}"

LOG_BASE=${SLURM_JOB_NAME}-${SLURM_JOB_ID}
exec > >(tee -a "${LOG_DIR}/${LOG_BASE}.out") \
     2> >(tee -a "${LOG_DIR}/${LOG_BASE}.err" >&2)

trap 'rc=$?; echo "Finished:    $(date) (exit ${rc})"' EXIT

echo "Job ID:      ${SLURM_JOB_ID}"
echo "Node:        $(hostname)"
echo "Started:     $(date)"
echo "Steps:       ${STEPS}"
echo "Code:        ${CODE}"
echo "Container:   ${SIF}"
echo "Output root: ${OUTPUT_ROOT}"
echo "CPUs:        ${SLURM_CPUS_PER_TASK:-unset}"
echo "Mem:         ${SLURM_MEM_PER_NODE:-unset}"

module load apptainer

apptainer exec \
  --bind "${PROJ}:${PROJ}" \
  --pwd "${CODE}" \
  --env "STEPS=${STEPS}" \
  "${SIF}" \
  bash -s <<'CONTAINER_SCRIPT'
set -euo pipefail

step() { echo; echo "=== $1  ($(date)) ==="; }

Rscript -e 'cat("R version:", R.version.string, "\n");
            for (p in c("Seurat", "Matrix", "MCMCpack", "rhdf5"))
              cat(p, ":", as.character(tryCatch(packageVersion(p),
                  error = function(e) "MISSING")), "\n")'

if [[ " ${STEPS} " == *" split "* ]]; then
  step "1/3 donor split"
  Rscript split_hiv.R
fi

if [[ " ${STEPS} " == *" bulks "* ]]; then
  n_tasks=$(Rscript -e 'source("time_ram_config.R"); cat(length(TRAIN_SIZES) + length(TEST_SIZES))')
  for task in $(seq 0 $(( n_tasks - 1 ))); do
    step "2/3 pseudobulks, task ${task} of $(( n_tasks - 1 ))"
    Rscript create_bulks.R "${task}"
  done
fi

if [[ " ${STEPS} " == *" convert "* ]]; then
  step "3/3 h5ad conversion"
  Rscript convert_time_ram_to_h5ad.R
fi
CONTAINER_SCRIPT

echo
echo "Generated files:"
du -sh "${OUTPUT_ROOT}"/train_hiv.RDS "${OUTPUT_ROOT}"/test_hiv.RDS \
       "${OUTPUT_ROOT}"/train_time_ram "${OUTPUT_ROOT}"/test_time_ram \
       "${OUTPUT_ROOT}"/h5ad/* 2>/dev/null || true
