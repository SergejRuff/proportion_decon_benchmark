#!/bin/bash
#SBATCH --job-name=quasar_literature
#SBATCH --partition=grete-h100:shared
#SBATCH --gpus=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=128G
#SBATCH --time=10:00:00
#SBATCH --array=0-2
#SBATCH --output=/dev/null
#SBATCH --error=/dev/null

# Task 0 = covid (GSE152418 PBMC bulk, benchmark COVID atlas reference: train_bulk.rds + train_healthy_pb.RDS),
# task 1 = hiv (GSE199911), task 2 = covid_gse161918 (second COVID-19 PBMC cohort). QUASAR defaults with SHAP on.
# Training steps: first argument, default 5000:  sbatch --array=0 run_quasar_literature.sbatch 10000
# Only COVID:  sbatch --array=0 run_quasar_literature.sbatch
# Submit from anywhere:  sbatch run_quasar_literature.sbatch
# Replace existing results: OVERWRITE=TRUE sbatch run_quasar_literature.sbatch
# Proportions/CI/PI are saved before SHAP starts. Skip SHAP: RUN_SHAP=FALSE sbatch ...
# Lighter SHAP: SHAP_N_SAMPLES=100 SHAP_N_BACKGROUND=500 sbatch --array=0 run_quasar_literature.sbatch

set -euo pipefail

export N_STEPS="${1:-${N_STEPS:-5000}}"
export OVERWRITE="${OVERWRITE:-FALSE}"
export RUN_SHAP="${RUN_SHAP:-TRUE}"
export SHAP_N_SAMPLES="${SHAP_N_SAMPLES:-200}"
export SHAP_N_BACKGROUND="${SHAP_N_BACKGROUND:-1000}"
export OMP_NUM_THREADS="${SLURM_CPUS_PER_TASK:-1}"
export MKL_NUM_THREADS="${SLURM_CPUS_PER_TASK:-1}"
export OPENBLAS_NUM_THREADS="${SLURM_CPUS_PER_TASK:-1}"
export NUMEXPR_NUM_THREADS="${SLURM_CPUS_PER_TASK:-1}"

PROJ=/mnt/ceph-hdd/cold/nhr_ni_starter_26854
CODE=${PROJ}/bulk_deconvolution/proportion_decon_benchmark/literature_benchmark
SIF=${PROJ}/bulk_deconvolution/code/container/r-torch.sif
LOGDIR=${CODE}/slurm_logs
mkdir -p "${LOGDIR}"

LOG=${LOGDIR}/${SLURM_JOB_NAME}-${SLURM_ARRAY_JOB_ID}_${SLURM_ARRAY_TASK_ID}.log
exec > "${LOG}" 2>&1
if ! [[ "${N_STEPS}" =~ ^[0-9]+$ ]]; then echo "ERROR: training steps must be a positive integer (got ${N_STEPS})" >&2; exit 1; fi

module load cuda/12.6.2 apptainer

if [[ "${CUDA_VISIBLE_DEVICES:-}" == MIG-* && "${ALLOW_MIG:-FALSE}" != "TRUE" ]]; then
  echo "ERROR: got a MIG slice (${CUDA_VISIBLE_DEVICES}), not a full GPU; resubmit, or set ALLOW_MIG=TRUE" >&2
  exit 1
fi

CUDA_HOME=$(dirname "$(dirname "$(which nvcc)")")
export APPTAINERENV_LD_LIBRARY_PATH="${CUDA_HOME}/lib64:${LD_LIBRARY_PATH:-}"
export APPTAINERENV_PYTORCH_CUDA_ALLOC_CONF=expandable_segments:True

echo "Job:        ${SLURM_JOB_NAME} (${SLURM_ARRAY_JOB_ID}_${SLURM_ARRAY_TASK_ID})"
echo "Node:       $(hostname)"
echo "GPU(s):     ${CUDA_VISIBLE_DEVICES:-none}"
echo "Overwrite:  ${OVERWRITE}"
echo "SHAP:       ${RUN_SHAP} (n_samples=${SHAP_N_SAMPLES}, n_background=${SHAP_N_BACKGROUND})"
echo "Started:    $(date)"
echo "-------------------------------------------------------------------"
nvidia-smi || true

apptainer exec --nv \
  --bind "${PROJ}:${PROJ}" \
  --bind "${CUDA_HOME}:${CUDA_HOME}" \
  --env OVERWRITE="${OVERWRITE}" \
  --env N_STEPS="${N_STEPS}" \
  --env RUN_SHAP="${RUN_SHAP}" \
  --env SHAP_N_SAMPLES="${SHAP_N_SAMPLES}" \
  --env SHAP_N_BACKGROUND="${SHAP_N_BACKGROUND}" \
  --env OMP_NUM_THREADS="${OMP_NUM_THREADS}" \
  --env MKL_NUM_THREADS="${MKL_NUM_THREADS}" \
  --env OPENBLAS_NUM_THREADS="${OPENBLAS_NUM_THREADS}" \
  --env NUMEXPR_NUM_THREADS="${NUMEXPR_NUM_THREADS}" \
  --pwd "${CODE}" \
  "${SIF}" \
  env -u BASH_ENV bash --noprofile --norc -c "
    Rscript -e 'library(torch); cat(\"CUDA available:\", cuda_is_available(), \"\n\")'
    Rscript run_quasar_literature.R ${SLURM_ARRAY_TASK_ID}
  "

echo "-------------------------------------------------------------------"
echo "Finished:   $(date)"
