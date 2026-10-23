#!/bin/bash
#SBATCH --job-name=omics_10seeds
#SBATCH --partition=large96s
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=16
#SBATCH --time=48:00:00
#SBATCH --array=0-9
#SBATCH --output=/dev/null
#SBATCH --error=/dev/null

set -euo pipefail

PROJ=/mnt/ceph-hdd/cold/nhr_ni_starter_26854
CODE=${PROJ}/bulk_deconvolution/proportion_decon_benchmark/methods_r/omics_tweezer_r
SIF=${PROJ}/bulk_deconvolution/code/container/r-torch.sif

OUTPUT_ROOT=${PROJ}/bulk_deconvolution/output/r_implementations/omicstweezer_10seeds
LOG_DIR=${OUTPUT_ROOT}/slurm_logs

mkdir -p "${OUTPUT_ROOT}" "${LOG_DIR}"

LOG_BASE=${SLURM_JOB_NAME}-${SLURM_ARRAY_JOB_ID}_${SLURM_ARRAY_TASK_ID}
exec > >(tee -a "${LOG_DIR}/${LOG_BASE}.out") \
     2> >(tee -a "${LOG_DIR}/${LOG_BASE}.err" >&2)

echo "Job ID: ${SLURM_JOB_ID}"
echo "Array task: ${SLURM_ARRAY_TASK_ID}"
echo "Node: $(hostname)"
echo "Started: $(date)"
echo "Working directory: ${CODE}"
echo "Container: ${SIF}"
echo "Output root: ${OUTPUT_ROOT}"

module load apptainer

apptainer exec \
  --bind "${PROJ}:${PROJ}" \
  --pwd "${CODE}" \
  --env CUDA_VISIBLE_DEVICES=-1 \
  --env SLURM_ARRAY_TASK_ID="${SLURM_ARRAY_TASK_ID}" \
  --env OMP_NUM_THREADS="${SLURM_CPUS_PER_TASK}" \
  --env MKL_NUM_THREADS="${SLURM_CPUS_PER_TASK}" \
  --env OPENBLAS_NUM_THREADS="${SLURM_CPUS_PER_TASK}" \
  "${SIF}" \
  env -u BASH_ENV bash --noprofile --norc -s <<'CONTAINER_SCRIPT'
set -euo pipefail

echo "Inside container"
echo "Device: CPU"
echo "SLURM_ARRAY_TASK_ID=${SLURM_ARRAY_TASK_ID}"
echo "CPU threads: ${OMP_NUM_THREADS}"

Rscript -e 'library(torch); cat("CUDA available:", cuda_is_available(), "\n"); print(torch_tensor(c(1,2,3), device="cpu"))'
Rscript run_10seeds_omics.R
CONTAINER_SCRIPT

echo "Finished: $(date)"
