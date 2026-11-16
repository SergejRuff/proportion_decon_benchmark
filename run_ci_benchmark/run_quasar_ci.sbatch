#!/bin/bash
#SBATCH --job-name=quasar_ci
#SBATCH --partition=grete:shared
#SBATCH --gpus=A100:1
# One full A100 or H100 per task; keep the GPU request with these partitions.
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=24G
#SBATCH --time=02:00:00
#SBATCH --array=0-29
#SBATCH --output=/dev/null
#SBATCH --error=/dev/null

# One QUASAR fit per simulated repetition (30 repetitions -> tasks 0-29).
# Submit from anywhere:  sbatch run_ci_benchmark/run_quasar_ci.sbatch
# Rerun existing results: OVERWRITE=TRUE sbatch run_ci_benchmark/run_quasar_ci.sbatch

set -euo pipefail

export OVERWRITE="${OVERWRITE:-FALSE}"

export OMP_NUM_THREADS="${SLURM_CPUS_PER_TASK:-1}"
export MKL_NUM_THREADS="${SLURM_CPUS_PER_TASK:-1}"
export OPENBLAS_NUM_THREADS="${SLURM_CPUS_PER_TASK:-1}"
export NUMEXPR_NUM_THREADS="${SLURM_CPUS_PER_TASK:-1}"

PROJ=/mnt/ceph-hdd/cold/nhr_ni_starter_26854
CODE=${PROJ}/bulk_deconvolution/proportion_decon_benchmark/run_ci_benchmark
SIF=${PROJ}/bulk_deconvolution/code/container/r-torch.sif
LOGDIR=${CODE}/slurm_logs

export CI_DIR=${PROJ}/bulk_deconvolution/data/data_derived/benchmark_ci
export CI_DATA_DIR=${CI_DIR}/simulated_data_30rep
export CI_OUT_DIR=${CI_DIR}/output/quasar_30rep
export QUASAR_CODE_DIR=${PROJ}/bulk_deconvolution/code/quasar_method/quasar_workflow/R

mkdir -p "${LOGDIR}"
LOG=${LOGDIR}/${SLURM_JOB_NAME}-${SLURM_ARRAY_JOB_ID}_${SLURM_ARRAY_TASK_ID}.log
exec > "${LOG}" 2>&1

module load cuda/12.6.2 apptainer

if [[ "${CUDA_VISIBLE_DEVICES:-}" == MIG-* && "${ALLOW_MIG:-FALSE}" != "TRUE" ]]; then
  echo "ERROR: got a MIG slice (${CUDA_VISIBLE_DEVICES}), not a full GPU; resubmit or set ALLOW_MIG=TRUE" >&2
  exit 1
fi

CUDA_HOME=$(dirname "$(dirname "$(which nvcc)")")
export APPTAINERENV_LD_LIBRARY_PATH="${CUDA_HOME}/lib64:${LD_LIBRARY_PATH:-}"
export APPTAINERENV_PYTORCH_CUDA_ALLOC_CONF=expandable_segments:True

echo "Job:        ${SLURM_JOB_NAME} (${SLURM_ARRAY_JOB_ID}_${SLURM_ARRAY_TASK_ID})"
echo "Node:       $(hostname)"
echo "GPU(s):     ${CUDA_VISIBLE_DEVICES:-none}"
echo "Started:    $(date)"
echo "Data:       ${CI_DATA_DIR}"
echo "Output:     ${CI_OUT_DIR}"
echo "QUASAR:     ${QUASAR_CODE_DIR}"
echo "Overwrite:  ${OVERWRITE}"
echo "-------------------------------------------------------------------"
nvidia-smi || true

apptainer exec --nv \
  --bind "${PROJ}:${PROJ}" \
  --bind "${CUDA_HOME}:${CUDA_HOME}" \
  --env OVERWRITE="${OVERWRITE}" \
  --env CI_DIR="${CI_DIR}" \
  --env CI_DATA_DIR="${CI_DATA_DIR}" \
  --env CI_OUT_DIR="${CI_OUT_DIR}" \
  --env QUASAR_CODE_DIR="${QUASAR_CODE_DIR}" \
  --env OMP_NUM_THREADS="${OMP_NUM_THREADS}" \
  --env MKL_NUM_THREADS="${MKL_NUM_THREADS}" \
  --env OPENBLAS_NUM_THREADS="${OPENBLAS_NUM_THREADS}" \
  --env NUMEXPR_NUM_THREADS="${NUMEXPR_NUM_THREADS}" \
  --pwd "${CODE}" \
  "${SIF}" \
  env -u BASH_ENV bash --noprofile --norc -c "
    Rscript -e 'library(torch); cat(\"CUDA available:\", cuda_is_available(), \"\n\")'
    Rscript --vanilla run_quasar_ci.R ${SLURM_ARRAY_TASK_ID}
  "

echo "-------------------------------------------------------------------"
echo "Finished:   $(date)"
