#!/bin/bash
#SBATCH --job-name=tape_r_expr_prop_persample
#SBATCH --partition=grete:shared,grete-h100:shared
#SBATCH --gpus=1
# Request one full A100 or H100; a GPU partition alone does not allocate a GPU.
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --time=24:00:00
#SBATCH --array=0-9
#SBATCH --mem=64G
#SBATCH --output=/dev/null
#SBATCH --error=/dev/null

set -euo pipefail

# Preserve existing results unless OVERWRITE=TRUE is supplied.
export OVERWRITE="${OVERWRITE:-FALSE}"

PROJ=/mnt/ceph-hdd/cold/nhr_ni_starter_26854
CODE=${PROJ}/bulk_deconvolution/proportion_decon_benchmark/methods_r/tape_r
SIF=${PROJ}/bulk_deconvolution/code/container/r-torch.sif

OUTPUT_ROOT=${PROJ}/bulk_deconvolution/output/r_implementations/tape_10seeds_expr_prop
LOG_DIR=${OUTPUT_ROOT}/slurm_logs/per_sample

mkdir -p "${OUTPUT_ROOT}" "${LOG_DIR}"

LOG_BASE=${SLURM_JOB_NAME}-${SLURM_ARRAY_JOB_ID}_${SLURM_ARRAY_TASK_ID}
exec > >(tee -a "${LOG_DIR}/${LOG_BASE}.out") \
     2> >(tee -a "${LOG_DIR}/${LOG_BASE}.err" >&2)

echo "Overwrite existing results: ${OVERWRITE}"
echo "Array job:   ${SLURM_ARRAY_JOB_ID}"
echo "Task ID:     ${SLURM_ARRAY_TASK_ID}"
echo "Node:        $(hostname)"
echo "Started:     $(date)"
echo "Code:        ${CODE}"
echo "Container:   ${SIF}"
echo "Output root: ${OUTPUT_ROOT}"

module load cuda/12.6.2 apptainer

# Make the CUDA runtime compiler available to R torch inside the container.
CUDA_HOME=$(dirname "$(dirname "$(command -v nvcc)")")
export APPTAINERENV_LD_LIBRARY_PATH="${CUDA_HOME}/lib64:${LD_LIBRARY_PATH:-}"

apptainer exec --nv \
  --bind "${PROJ}:${PROJ}" \
  --bind "${CUDA_HOME}:${CUDA_HOME}" \
  --pwd "${CODE}" \
  --env OVERWRITE="${OVERWRITE}" \
  --env SLURM_ARRAY_TASK_ID="${SLURM_ARRAY_TASK_ID}" \
  --env OMP_NUM_THREADS="${SLURM_CPUS_PER_TASK}" \
  --env MKL_NUM_THREADS="${SLURM_CPUS_PER_TASK}" \
  --env OPENBLAS_NUM_THREADS="${SLURM_CPUS_PER_TASK}" \
  --env NUMEXPR_NUM_THREADS="${SLURM_CPUS_PER_TASK}" \
  "${SIF}" \
  env -u BASH_ENV bash --noprofile --norc -s <<'CONTAINER_SCRIPT'
set -euo pipefail

echo "Inside container"
echo "GPU(s): ${CUDA_VISIBLE_DEVICES:-not set}"
echo "SLURM_ARRAY_TASK_ID=${SLURM_ARRAY_TASK_ID}"
echo "CPU threads: ${OMP_NUM_THREADS}"

Rscript -e 'library(torch); cat("CUDA available:", cuda_is_available(), "\n"); print(torch_tensor(c(1,2,3), device="cuda"))'
Rscript tape_r_10seeds_persample.R
CONTAINER_SCRIPT

echo "Finished: $(date)"
