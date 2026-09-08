#!/bin/bash
#SBATCH --job-name=quasar-edl-grid
#SBATCH --partition=grete:shared
#SBATCH --gpus=1
#SBATCH --cpus-per-task=16
#SBATCH --time=24:00:00
#SBATCH --array=1-16%8
#SBATCH --exclude=ggpu102
#SBATCH --chdir=/mnt/ceph-hdd/cold/nhr_ni_starter_26854/bulk_deconvolution/proportion_decon_benchmark/hyperparameter_search
#SBATCH --output=/dev/null
#SBATCH --error=/dev/null

# Each array task takes a round-robin share of the configuration grid, so the
# array size does not have to match the grid size. Check the grid first with
#   apptainer exec ... Rscript quasar_edl_grid.R list
# and size --array accordingly (finished configurations are skipped on rerun).

set -uo pipefail

PROJ=/mnt/ceph-hdd/cold/nhr_ni_starter_26854
HPO_DIR=${PROJ}/bulk_deconvolution/proportion_decon_benchmark/hyperparameter_search
OUTPUT_DIR=${PROJ}/bulk_deconvolution/output/quasar_edl_grid
LOG_DIR=${OUTPUT_DIR}/logs
SIF=${PROJ}/bulk_deconvolution/code/container/r-torch.sif

mkdir -p "${OUTPUT_DIR}" "${LOG_DIR}"

LOG_BASE=${SLURM_JOB_NAME}-${SLURM_ARRAY_JOB_ID:-local}-${SLURM_ARRAY_TASK_ID:-1}
exec > >(tee -a "${LOG_DIR}/${LOG_BASE}.out") \
    2> >(tee -a "${LOG_DIR}/${LOG_BASE}.err" >&2)

# ---- grid -------------------------------------------------------------------
# screen = head x supervision x regularizer at the reference schedule, plus
#          schedule x lambda at the reference head/supervision
# full   = complete cross of all five factors (large; check `list` first)
export QUASAR_GRID_MODE=${QUASAR_GRID_MODE:-screen}
export QUASAR_EDL_OUTPUT=${OUTPUT_DIR}

# ---- training ---------------------------------------------------------------
export QUASAR_N_EPOCHS=${QUASAR_N_EPOCHS:-80}
export QUASAR_N_ENSEMBLE=${QUASAR_N_ENSEMBLE:-3}
export QUASAR_RETRAIN_FRACTION=${QUASAR_RETRAIN_FRACTION:-0.30}
export QUASAR_BATCH_SIZE=${QUASAR_BATCH_SIZE:-64}
export QUASAR_LR=${QUASAR_LR:-1e-4}
export QUASAR_TRAIN_SEED=${QUASAR_TRAIN_SEED:-1}
export QUASAR_WARMUP_EPOCHS=${QUASAR_WARMUP_EPOCHS:-10}
export QUASAR_TRAIN_VERBOSE=${QUASAR_TRAIN_VERBOSE:-1}

# ---- evaluation -------------------------------------------------------------
export QUASAR_NOMINAL=${QUASAR_NOMINAL:-0.95,0.90,0.80}
export QUASAR_COVERAGE_TOL=${QUASAR_COVERAGE_TOL:-0.02}
export QUASAR_EVAL_N_SAMPLES=${QUASAR_EVAL_N_SAMPLES:-300}
export QUASAR_EVAL_N_SIM=${QUASAR_EVAL_N_SIM:-2000}
export QUASAR_OVERWRITE=${QUASAR_OVERWRITE:-0}

# ---- lambda grids (per regularizer) -----------------------------------------
export QUASAR_LAMBDA_EVIDENTIAL=${QUASAR_LAMBDA_EVIDENTIAL:-0.5,1.5,5}
export QUASAR_LAMBDA_KL=${QUASAR_LAMBDA_KL:-0.01,0.1,1}
export QUASAR_LAMBDA_LOGEV=${QUASAR_LAMBDA_LOGEV:-0.01,0.1,1}

export QUASAR_TORCH_THREADS=${QUASAR_TORCH_THREADS:-4}

echo "Job:       ${SLURM_ARRAY_JOB_ID:-local} task ${SLURM_ARRAY_TASK_ID:-1}"
echo "Node:      $(hostname)"
echo "Started:   $(date)"
echo "Container: ${SIF}"
echo "Grid mode: ${QUASAR_GRID_MODE} | epochs ${QUASAR_N_EPOCHS} | ensemble ${QUASAR_N_ENSEMBLE}"
nvidia-smi --query-gpu=name,memory.total --format=csv,noheader 2>/dev/null || true

module load cuda apptainer

# torch needs libnvrtc from the host CUDA module bound into the container
CUDA_ROOT=${CUDA_HOME:-${CUDA_PATH:-${EBROOTCUDA:-}}}
if [[ -z "${CUDA_ROOT}" ]] && command -v nvcc >/dev/null 2>&1; then
  CUDA_ROOT="$(dirname "$(dirname "$(readlink -f "$(command -v nvcc)")")")"
fi
NVRTC=""
if [[ -n "${CUDA_ROOT}" && -d "${CUDA_ROOT}" ]]; then
  NVRTC="$(find "${CUDA_ROOT}" \( -type f -o -type l \) -name 'libnvrtc.so.12' -print -quit 2>/dev/null)"
fi
if [[ -z "${NVRTC}" ]]; then
  NVRTC="$(ldconfig -p 2>/dev/null | awk '$1 == "libnvrtc.so.12" { print $NF; exit }')"
fi
if [[ -z "${NVRTC}" || ! -e "${NVRTC}" ]]; then
  echo "libnvrtc.so.12 not found after loading cuda" >&2
  exit 2
fi
echo "nvrtc:     ${NVRTC}"

CUDA_MOUNT=/opt/quasar-cuda-libs
APPTAINER_ARGS=(
  exec --nv
  --bind "${PROJ}:${PROJ}"
  --bind "$(dirname "${NVRTC}"):${CUDA_MOUNT}:ro"
  --pwd "${HPO_DIR}"
  --env "LD_LIBRARY_PATH=${CUDA_MOUNT}:/.singularity.d/libs"
  --env "QUASAR_NVRTC_LIBRARY=${CUDA_MOUNT}/libnvrtc.so.12"
)

status=0
apptainer "${APPTAINER_ARGS[@]}" "${SIF}" \
  Rscript -e 'dyn.load(Sys.getenv("QUASAR_NVRTC_LIBRARY")); suppressPackageStartupMessages(library(torch)); if (!cuda_is_available()) stop("CUDA unavailable"); cat("CUDA preflight passed\n")' || status=$?

if [[ "${status}" -eq 0 ]]; then
  apptainer "${APPTAINER_ARGS[@]}" "${SIF}" \
    Rscript "${HPO_DIR}/quasar_edl_grid.R" run || status=$?
fi

echo "Finished:  $(date) | exit ${status}"
exit "${status}"
