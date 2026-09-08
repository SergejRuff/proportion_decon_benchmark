#!/bin/bash
#SBATCH --job-name=quasar-edl-grid
#SBATCH --partition=grete:shared
#SBATCH --gpus=1
#SBATCH --cpus-per-task=16
#SBATCH --time=48:00:00
#SBATCH --array=1-32%16
#SBATCH --exclude=ggpu102
#SBATCH --chdir=/mnt/ceph-hdd/cold/nhr_ni_starter_26854/bulk_deconvolution/proportion_decon_benchmark/hyperparameter_search
#SBATCH --output=/dev/null
#SBATCH --error=/dev/null

# The default "blocks" grid is roughly 173 configurations:
#   76  dense lambda curve (26-point axis x 3 penalties, at the reference cell)
#   70  head x supervision x penalty screen at a coarse lambda
#   27  schedule screen at a coarse lambda
# Each array task takes a round-robin share, so the array size is independent
# of the grid size. Check the exact count and a time estimate first with
#   apptainer exec ... Rscript quasar_edl_grid.R list
# Finished configurations are skipped, so the sweep is resumable.

set -uo pipefail

PROJ=/mnt/ceph-hdd/cold/nhr_ni_starter_26854
HPO_DIR=${PROJ}/bulk_deconvolution/proportion_decon_benchmark/hyperparameter_search
OUTPUT_DIR=${PROJ}/bulk_deconvolution/output/quasar_edl_grid_v2
LOG_DIR=${OUTPUT_DIR}/logs
SIF=${PROJ}/bulk_deconvolution/code/container/r-torch.sif

mkdir -p "${OUTPUT_DIR}" "${LOG_DIR}"

LOG_BASE=${SLURM_JOB_NAME}-${SLURM_ARRAY_JOB_ID:-local}-${SLURM_ARRAY_TASK_ID:-1}
exec > >(tee -a "${LOG_DIR}/${LOG_BASE}.out") \
    2> >(tee -a "${LOG_DIR}/${LOG_BASE}.err" >&2)

# ---- grid -------------------------------------------------------------------
# blocks = dense lambda curve + head/loss screen + schedule screen (default)
# full   = complete cross of all five factors (thousands of runs)
export QUASAR_GRID_MODE=${QUASAR_GRID_MODE:-blocks}
export QUASAR_EDL_OUTPUT=${OUTPUT_DIR}

# The dense lambda axis. Leave unset to use the built-in
# 0, 1e-4, 1e-3, 1e-2, 1e-1, 1, 1.5, 2.0..10.0 by 0.5, 12, 15.
# export QUASAR_LAMBDA_FULL=0,0.0001,0.001,0.01,0.1,1,1.5,2,2.5,...,10,12,15
export QUASAR_LAMBDA_COARSE=${QUASAR_LAMBDA_COARSE:-0.1,1,5}

# ---- training ---------------------------------------------------------------
export QUASAR_N_EPOCHS=${QUASAR_N_EPOCHS:-80}
export QUASAR_N_ENSEMBLE=${QUASAR_N_ENSEMBLE:-3}
export QUASAR_RETRAIN_FRACTION=${QUASAR_RETRAIN_FRACTION:-0.30}
export QUASAR_BATCH_SIZE=${QUASAR_BATCH_SIZE:-64}
export QUASAR_TRAIN_SEED=${QUASAR_TRAIN_SEED:-1}
export QUASAR_WARMUP_EPOCHS=${QUASAR_WARMUP_EPOCHS:-10}
export QUASAR_TRAIN_VERBOSE=${QUASAR_TRAIN_VERBOSE:-1}

# QUASAR_LR / QUASAR_ADAM_EPS / QUASAR_SUPERVISION_SCALE are deliberately unset:
# the implementation then picks per-supervision defaults (1e-4 / 1e-7 / 1 for
# the NLL, 1e-3 / 1e-8 / K for the MSE), which is what makes the two losses
# comparable. Set them only to override both losses at once.
# export QUASAR_LR=1e-4

export QUASAR_KL_TARGET_REMOVAL=${QUASAR_KL_TARGET_REMOVAL:-1}
export QUASAR_REG_NORMALIZE=${QUASAR_REG_NORMALIZE:-0}
export QUASAR_EXP_CLAMP=${QUASAR_EXP_CLAMP:-4}
export QUASAR_COLLAPSE_PCC=${QUASAR_COLLAPSE_PCC:-0.3}
export QUASAR_DROP_COLLAPSED=${QUASAR_DROP_COLLAPSED:-1}

# ---- evaluation -------------------------------------------------------------
export QUASAR_NOMINAL=${QUASAR_NOMINAL:-0.95,0.90,0.80}
export QUASAR_COVERAGE_TOL=${QUASAR_COVERAGE_TOL:-0.02}
export QUASAR_EVAL_N_SAMPLES=${QUASAR_EVAL_N_SAMPLES:-300}
export QUASAR_EVAL_N_SIM=${QUASAR_EVAL_N_SIM:-2000}
export QUASAR_OVERWRITE=${QUASAR_OVERWRITE:-0}

export QUASAR_TORCH_THREADS=${QUASAR_TORCH_THREADS:-4}

echo "Job:       ${SLURM_ARRAY_JOB_ID:-local} task ${SLURM_ARRAY_TASK_ID:-1}"
echo "Node:      $(hostname)"
echo "Started:   $(date)"
echo "Container: ${SIF}"
echo "Grid mode: ${QUASAR_GRID_MODE} | epochs ${QUASAR_N_EPOCHS} | ensemble ${QUASAR_N_ENSEMBLE}"
echo "Fixes:     kl_target_removal=${QUASAR_KL_TARGET_REMOVAL} exp_clamp=${QUASAR_EXP_CLAMP} reg_normalize=${QUASAR_REG_NORMALIZE}"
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
    Rscript "${HPO_DIR}/quasar_edl_grid_v2.R" run || status=$?
fi

echo "Finished:  $(date) | exit ${status}"
exit "${status}"