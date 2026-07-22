#!/bin/bash
#SBATCH --job-name=tape_r_10seeds_persample
#SBATCH --partition=grete:shared
#SBATCH --gpus=A100:1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=16
#SBATCH --time=48:00:00
#SBATCH --output=/dev/null
#SBATCH --error=/dev/null

set -euo pipefail

PROJ=/mnt/ceph-hdd/cold/nhr_ni_starter_26854
CODE=${PROJ}/bulk_deconvolution/proportion_decon_benchmark/methods_r/tape_r
SIF=${PROJ}/bulk_deconvolution/code/container/r-torch.sif

OUTPUT_ROOT=${PROJ}/bulk_deconvolution/output/r_implementations/tape_10seeds
LOG_DIR=${OUTPUT_ROOT}/slurm_logs/per_sample

mkdir -p "${OUTPUT_ROOT}" "${LOG_DIR}"

LOG_BASE=${SLURM_JOB_NAME}-${SLURM_JOB_ID}
exec > >(tee -a "${LOG_DIR}/${LOG_BASE}.out") \
     2> >(tee -a "${LOG_DIR}/${LOG_BASE}.err" >&2)

echo "Job ID: ${SLURM_JOB_ID}"
echo "Node: $(hostname)"
echo "Started: $(date)"
echo "Working directory: ${CODE}"
echo "Container: ${SIF}"
echo "Output root: ${OUTPUT_ROOT}"

module load cuda/12.6.2 apptainer

CUDA_HOME=$(dirname "$(dirname "$(which nvcc)")")

echo "CUDA_HOME=${CUDA_HOME}"
echo "Host libnvrtc:"
find "${CUDA_HOME}" -name "libnvrtc.so.12*" 2>/dev/null | head || true

export APPTAINERENV_LD_LIBRARY_PATH="${CUDA_HOME}/lib64:${LD_LIBRARY_PATH:-}"
export APPTAINERENV_CUDA_HOME="${CUDA_HOME}"

apptainer exec --nv \
  --bind "${PROJ}:${PROJ}" \
  --bind "${CUDA_HOME}:${CUDA_HOME}" \
  --pwd "${CODE}" \
  "${SIF}" \
  env CUDA_HOME="${CUDA_HOME}" bash -s <<'CONTAINER_SCRIPT'
set -euo pipefail

echo "Inside container"
echo "CUDA_HOME=${CUDA_HOME}"
echo "LD_LIBRARY_PATH=${LD_LIBRARY_PATH:-}"
echo "Container libnvrtc:"
find "${CUDA_HOME}" -name "libnvrtc.so.12*" 2>/dev/null | head || true

Rscript -e 'library(torch); cat("CUDA available:", cuda_is_available(), "\n"); x <- torch_tensor(c(1,2,3), device="cuda"); print(x)'
Rscript tape_r_10seeds_persample.R
CONTAINER_SCRIPT

echo "Finished: $(date)"
