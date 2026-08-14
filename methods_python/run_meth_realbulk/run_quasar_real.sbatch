#!/bin/bash
#SBATCH --job-name=quasar_realdata
#SBATCH --partition=grete:shared
#SBATCH --gpus=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=16
#SBATCH --time=12:00:00
#SBATCH --array=0-3
#SBATCH --output=/dev/null
#SBATCH --error=/dev/null

set -euo pipefail

PROJ=/mnt/ceph-hdd/cold/nhr_ni_starter_26854
CODE=${PROJ}/bulk_deconvolution/proportion_decon_benchmark/methods_python/run_meth_realbulk
SIF=${PROJ}/bulk_deconvolution/code/container/r-torch.sif
LOGDIR=${CODE}/slurm_logs

mkdir -p "${LOGDIR}"

LOG=${LOGDIR}/${SLURM_JOB_NAME}-${SLURM_ARRAY_JOB_ID}_${SLURM_ARRAY_TASK_ID}.log
exec > "${LOG}" 2>&1

module load cuda/12.6.2 apptainer

# torch needs libnvrtc from the host CUDA installation, which is not in the
# container, so the directory is bound in and put on the library path.
CUDA_HOME=$(dirname "$(dirname "$(which nvcc)")")

export APPTAINERENV_LD_LIBRARY_PATH="${CUDA_HOME}/lib64:${LD_LIBRARY_PATH:-}"

echo "Job:        ${SLURM_JOB_NAME} (${SLURM_ARRAY_JOB_ID}_${SLURM_ARRAY_TASK_ID})"
echo "Node:       $(hostname)"
echo "GPU(s):     ${CUDA_VISIBLE_DEVICES:-none}"
echo "CPUs:       ${SLURM_CPUS_PER_TASK}"
echo "Array task: ${SLURM_ARRAY_TASK_ID}"
echo "Started:    $(date)"
echo "Code:       ${CODE}"
echo "Container:  ${SIF}"
echo "CUDA_HOME:  ${CUDA_HOME}"
echo "-------------------------------------------------------------------"

echo "Host libnvrtc:"
find "${CUDA_HOME}" -name "libnvrtc.so.12*" 2>/dev/null | head

nvidia-smi || true

apptainer exec --nv \
  --bind "${PROJ}:${PROJ}" \
  --bind "${CUDA_HOME}:${CUDA_HOME}" \
  --pwd "${CODE}" \
  "${SIF}" \
  bash -lc "
    echo 'Inside container'
    echo \"LD_LIBRARY_PATH=\$LD_LIBRARY_PATH\"

    Rscript -e 'library(torch); cat(\"CUDA available:\", cuda_is_available(), \"\n\")'

    Rscript run_quasar_real.R ${SLURM_ARRAY_TASK_ID}
  "

echo "-------------------------------------------------------------------"
echo "Finished:   $(date)"
