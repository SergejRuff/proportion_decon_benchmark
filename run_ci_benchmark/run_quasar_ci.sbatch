#!/bin/bash
#SBATCH --job-name=quasar_ci
#SBATCH --partition=grete:shared,grete-h100:shared
#SBATCH --exclude=ggpu135,ggpu136
#SBATCH --gpus=1
# One full GPU per task (grete:shared or grete-h100:shared; ggpu135/136 only offer MIG slices, too small).
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=48G
#SBATCH --time=02:00:00
#SBATCH --array=0-9
#SBATCH --output=/dev/null
#SBATCH --error=/dev/null

# Default: exact-label suite, three functions, 10 refits total (4/3/3), global tasks 0-9.
# Generate data first. For a custom suite, set --array from exact_tasks.csv.
# CI_N_TRAIN optionally selects a nested subset within each independent refit.
# CI_SCENARIO selects one function; then task IDs are local repetitions 0..R-1.
# Legacy noisy-label runs: set CI_DESIGN=lin/comp and CI_KAPPA explicitly,
# and override --array to the old experiment's repetition count.
# Existing matching results are skipped; OVERWRITE=TRUE explicitly refits them.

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

export CI_DIR="${CI_DIR:-${PROJ}/bulk_deconvolution/data/data_derived/benchmark_ci}"
export CI_KAPPA="${CI_KAPPA:-}"
export CI_DESIGN="${CI_DESIGN:-exact}"
export CI_SCENARIO="${CI_SCENARIO:-}"
export CI_N_TRAIN="${CI_N_TRAIN:-0}"
N_TAG=""
if [[ "${CI_N_TRAIN}" != "0" ]]; then N_TAG="_n${CI_N_TRAIN}"; fi
EXTRA_ENV=()
if [[ -n "${N_STEPS:-}" ]]; then EXTRA_ENV+=(--env "N_STEPS=${N_STEPS}"); fi
if [[ -n "${N_ENSEMBLE:-}" ]]; then EXTRA_ENV+=(--env "N_ENSEMBLE=${N_ENSEMBLE}"); fi
# Optional QUASAR precision penalty weight (unset = quasar() default 0.1, previous directories)
if [[ -n "${PRECISION_WEIGHT:-}" ]]; then EXTRA_ENV+=(--env "PRECISION_WEIGHT=${PRECISION_WEIGHT}"); fi
if [[ "${CI_DESIGN}" == "exact" ]]; then
  # R resolves each global task to its own scenario data and output directories.
  if [[ -n "${CI_DATA_DIR:-}" ]]; then EXTRA_ENV+=(--env "CI_DATA_DIR=${CI_DATA_DIR}"); fi
  if [[ -n "${CI_OUT_DIR:-}" ]]; then EXTRA_ENV+=(--env "CI_OUT_DIR=${CI_OUT_DIR}"); fi
elif [[ -n "${CI_KAPPA}" ]]; then
  export CI_DATA_DIR=${CI_DIR}/simulated_data_${CI_DESIGN}_k${CI_KAPPA}
  export CI_OUT_DIR=${CI_DIR}/output/quasar_${CI_DESIGN}_k${CI_KAPPA}${N_TAG}
else
  export CI_DATA_DIR=${CI_DIR}/simulated_data_30rep
  export CI_OUT_DIR=${CI_DIR}/output/quasar_30rep${N_TAG}
fi
if [[ "${CI_DESIGN}" != "exact" ]]; then
  EXTRA_ENV+=(--env "CI_DATA_DIR=${CI_DATA_DIR}" --env "CI_OUT_DIR=${CI_OUT_DIR}")
fi
export QUASAR_CODE_DIR="${QUASAR_CODE_DIR:-${PROJ}/bulk_deconvolution/code/quasar_method/quasar_workflow/R}"

mkdir -p "${LOGDIR}"
LOG=${LOGDIR}/${SLURM_JOB_NAME}_${CI_DESIGN}${CI_KAPPA:+_k${CI_KAPPA}}${N_TAG}${PRECISION_WEIGHT:+_pw${PRECISION_WEIGHT}}-${SLURM_ARRAY_JOB_ID}_${SLURM_ARRAY_TASK_ID}.log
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
echo "Data:       ${CI_DATA_DIR:-resolved from exact_tasks.csv}"
echo "Output:     ${CI_OUT_DIR:-resolved per scenario}"
echo "Train size: ${CI_N_TRAIN} (0 = all)"
echo "Precision weight: ${PRECISION_WEIGHT:-default (0.1)}"
echo "QUASAR:     ${QUASAR_CODE_DIR}"
echo "Overwrite:  ${OVERWRITE}"
echo "-------------------------------------------------------------------"
nvidia-smi || true

apptainer exec --nv \
  --bind "${PROJ}:${PROJ}" \
  --bind "${CUDA_HOME}:${CUDA_HOME}" \
  --env OVERWRITE="${OVERWRITE}" \
  --env CI_DIR="${CI_DIR}" \
  --env CI_DESIGN="${CI_DESIGN}" \
  --env CI_SCENARIO="${CI_SCENARIO}" \
  --env CI_KAPPA="${CI_KAPPA}" \
  --env CI_N_TRAIN="${CI_N_TRAIN}" \
  "${EXTRA_ENV[@]}" \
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
