#!/bin/bash
#SBATCH --job-name=quasar_real_abl
#SBATCH --partition=grete-h100:shared
#SBATCH --gpus=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=48G
#SBATCH --time=01:30:00
#SBATCH --array=0-23
#SBATCH --output=/dev/null
#SBATCH --error=/dev/null

# Domain-adaptation ablation: tasks 0-7 none, 8-15 mixup_only, 16-23 both (8 datasets each).
# One condition only: QUASAR_CONDITION=mixup_only sbatch --array=0-7 run_quasar_real_ablation.sbatch

set -euo pipefail

export OVERWRITE="${OVERWRITE:-FALSE}"
export QUASAR_CONDITION="${QUASAR_CONDITION:-}"

export OMP_NUM_THREADS="${SLURM_CPUS_PER_TASK:-1}"
export MKL_NUM_THREADS="${SLURM_CPUS_PER_TASK:-1}"
export OPENBLAS_NUM_THREADS="${SLURM_CPUS_PER_TASK:-1}"
export NUMEXPR_NUM_THREADS="${SLURM_CPUS_PER_TASK:-1}"

PROJ=/mnt/ceph-hdd/cold/nhr_ni_starter_26854
CODE=${PROJ}/bulk_deconvolution/proportion_decon_benchmark/methods_python/run_meth_realbulk/quasar_no_adapt
SIF=${PROJ}/bulk_deconvolution/code/container/r-torch.sif
LOGDIR=${CODE}/slurm_logs

mkdir -p "${LOGDIR}"

LOG=${LOGDIR}/${SLURM_JOB_NAME}-${SLURM_ARRAY_JOB_ID}_${SLURM_ARRAY_TASK_ID}.log
exec > "${LOG}" 2>&1

module load cuda/12.6.2 apptainer

if [[ "${CUDA_VISIBLE_DEVICES:-}" == MIG-* && "${ALLOW_MIG:-FALSE}" != "TRUE" ]]; then
  echo "ERROR: got a MIG slice (${CUDA_VISIBLE_DEVICES}), not a full GPU; resubmit so the job lands on a full GPU, or set ALLOW_MIG=TRUE" >&2
  exit 1
fi

CUDA_HOME=$(dirname "$(dirname "$(which nvcc)")")

export APPTAINERENV_LD_LIBRARY_PATH="${CUDA_HOME}/lib64:${LD_LIBRARY_PATH:-}"
export APPTAINERENV_PYTORCH_CUDA_ALLOC_CONF=expandable_segments:True

echo "Overwrite existing results: ${OVERWRITE}"
echo "Job:        ${SLURM_JOB_NAME} (${SLURM_ARRAY_JOB_ID}_${SLURM_ARRAY_TASK_ID})"
echo "Node:       $(hostname)"
echo "GPU(s):     ${CUDA_VISIBLE_DEVICES:-none}"
echo "Array task: ${SLURM_ARRAY_TASK_ID}"
echo "Condition:  ${QUASAR_CONDITION:-all (task = condition x dataset)}"
echo "Started:    $(date)"
echo "Code:       ${CODE}"
echo "-------------------------------------------------------------------"

nvidia-smi || true

apptainer exec --nv \
  --bind "${PROJ}:${PROJ}" \
  --env OVERWRITE="${OVERWRITE}" \
  --env QUASAR_CONDITION="${QUASAR_CONDITION}" \
  --env OMP_NUM_THREADS="${OMP_NUM_THREADS}" \
  --env MKL_NUM_THREADS="${MKL_NUM_THREADS}" \
  --env OPENBLAS_NUM_THREADS="${OPENBLAS_NUM_THREADS}" \
  --env NUMEXPR_NUM_THREADS="${NUMEXPR_NUM_THREADS}" \
  --bind "${CUDA_HOME}:${CUDA_HOME}" \
  --pwd "${CODE}" \
  "${SIF}" \
  env -u BASH_ENV bash --noprofile --norc -c "
    Rscript -e 'library(torch); cat(\"CUDA available:\", cuda_is_available(), \"\n\")'
    Rscript run_quasar_real_ablation.R ${SLURM_ARRAY_TASK_ID}
  "

echo "-------------------------------------------------------------------"
echo "Finished:   $(date)"
