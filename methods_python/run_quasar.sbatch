#!/bin/bash
#SBATCH --job-name=quasar_covid
#SBATCH --partition=grete:shared
#SBATCH --gpus=1
#SBATCH --cpus-per-task=16
#SBATCH --ntasks=1
#SBATCH --time=08:00:00
#SBATCH --output=slurm_logs/%x-%j.out
#SBATCH --error=slurm_logs/%x-%j.err

set -euo pipefail

PROJ=/mnt/ceph-hdd/cold/nhr_ni_starter_26854
CODE=${PROJ}/bulk_deconvolution/proportion_decon_benchmark/methods_python
SIF=${PROJ}/bulk_deconvolution/code/container/r-torch.sif
SCRIPT=${CODE}/quasar_run.R

mkdir -p ${CODE}/slurm_logs

echo "Job started on: $(hostname)"
echo "Date: $(date)"
echo "CUDA_VISIBLE_DEVICES=${CUDA_VISIBLE_DEVICES:-unset}"

# Make module command available in batch jobs
source /etc/profile.d/modules.sh 2>/dev/null || true

module purge
module load cuda/12.6.2

echo "Loaded modules:"
module list || true

echo "nvcc path:"
which nvcc

CUDA_HOME=$(dirname "$(dirname "$(which nvcc)")")

echo "CUDA_HOME=${CUDA_HOME}"
echo "Host libnvrtc:"
find "${CUDA_HOME}" -name "libnvrtc.so.12*" 2>/dev/null | head

echo "Apptainer:"
which apptainer

# ---------------------------------------------------------------------
# Check CUDA + libnvrtc inside container
# ---------------------------------------------------------------------
apptainer exec --nv \
  --bind ${PROJ}:${PROJ} \
  --bind ${CUDA_HOME}:${CUDA_HOME} \
  --env LD_LIBRARY_PATH=${CUDA_HOME}/lib64:${LD_LIBRARY_PATH:-} \
  ${SIF} \
  bash -lc '
    echo "Inside container"
    echo "LD_LIBRARY_PATH=$LD_LIBRARY_PATH"
    echo "Container libnvrtc:"
    find '"${CUDA_HOME}"' -name "libnvrtc.so.12*" 2>/dev/null | head

    Rscript -e "library(torch); cat(\"CUDA available:\", cuda_is_available(), \"\n\"); if (cuda_is_available()) print(cuda_device_count()); x <- torch_tensor(c(1,2,3), device=\"cuda\"); print(x)"
  '

# ---------------------------------------------------------------------
# Run Quasar
# ---------------------------------------------------------------------
apptainer exec --nv \
  --bind ${PROJ}:${PROJ} \
  --bind ${CUDA_HOME}:${CUDA_HOME} \
  --env LD_LIBRARY_PATH=${CUDA_HOME}/lib64:${LD_LIBRARY_PATH:-} \
  ${SIF} \
  bash -lc "cd ${CODE} && Rscript ${SCRIPT}"

echo "Job finished on: $(date)"