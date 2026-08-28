#!/bin/bash
#SBATCH --job-name=quasar-hpo
#SBATCH --partition=grete:shared
#SBATCH --gpus=1
#SBATCH --cpus-per-task=16
#SBATCH --time=12:00:00
#SBATCH --array=1-8%8
#SBATCH --exclude=ggpu102
#SBATCH --chdir=/mnt/ceph-hdd/cold/nhr_ni_starter_26854/bulk_deconvolution/proportion_decon_benchmark/hyperparameter_search
#SBATCH --output=/mnt/ceph-hdd/cold/nhr_ni_starter_26854/bulk_deconvolution/proportion_decon_benchmark/hyperparameter_search/output/logs/quasar_hpo_%A_%a.out
#SBATCH --error=/mnt/ceph-hdd/cold/nhr_ni_starter_26854/bulk_deconvolution/proportion_decon_benchmark/hyperparameter_search/output/logs/quasar_hpo_%A_%a.err
#SBATCH --open-mode=append

set -uo pipefail

HPO_DIR="/mnt/ceph-hdd/cold/nhr_ni_starter_26854/bulk_deconvolution/proportion_decon_benchmark/hyperparameter_search"
OUTPUT_DIR="${HPO_DIR}/output"
PROJECT_DIR="${QUASAR_PROJECT_DIR:-/mnt/ceph-hdd/cold/nhr_ni_starter_26854/bulk_deconvolution}"
CONTAINER="${HPO_CONTAINER:-${PROJECT_DIR}/code/container/r-torch.sif}"
BIND_ROOT="${HPO_BIND:-/mnt/ceph-hdd/cold/nhr_ni_starter_26854}"
MODULES="${HPO_MODULES:-cuda apptainer}"

export QUASAR_PROJECT_DIR="${PROJECT_DIR}"
export QUASAR_WORKFLOW_R="${QUASAR_WORKFLOW_R:-${PROJECT_DIR}/code/quasar_method/quasar_workflow/R}"
export QUASAR_METHOD_FILE="${QUASAR_METHOD_FILE:-${PROJECT_DIR}/code/quasar_method/quasar_workflow/data-raw/try_new_methods/1908_contr_dualmix.R}"
export QUASAR_BULK_DIR="${QUASAR_BULK_DIR:-${PROJECT_DIR}/data/data_derived/real_bulk/bulk}"
export QUASAR_SINGLE_CELL_FILE="${QUASAR_SINGLE_CELL_FILE:-${PROJECT_DIR}/data/data_derived/real_bulk/pbmc6k_8k_10k_combined_processed.rds}"
export QUASAR_SEARCH_OUTPUT="${OUTPUT_DIR}"
export QUASAR_BULK_INDEX="${QUASAR_BULK_INDEX:-3}"
export QUASAR_CELLTYPE_COLUMN="${QUASAR_CELLTYPE_COLUMN:-celltype}"
export QUASAR_EXCLUDED_CELLTYPE="${QUASAR_EXCLUDED_CELLTYPE:-Dendritics}"
export QUASAR_N_PSEUDOBULKS="${QUASAR_N_PSEUDOBULKS:-1000}"
export QUASAR_CELLS_PER_BULK="${QUASAR_CELLS_PER_BULK:-500}"
export QUASAR_TOP_PERC="${QUASAR_TOP_PERC:-0.9}"
export QUASAR_MATRIX_NORMALIZATION="${QUASAR_MATRIX_NORMALIZATION:-cpm}"
export QUASAR_BATCH_NORMALIZATION="${QUASAR_BATCH_NORMALIZATION:-log1p-minmax}"
export QUASAR_VALIDATION_FRACTION="${QUASAR_VALIDATION_FRACTION:-0.5}"
export QUASAR_SEARCH_SEED="${QUASAR_SEARCH_SEED:-123}"
export QUASAR_SEARCH_CONFIGS="${QUASAR_SEARCH_CONFIGS:-24}"
export QUASAR_RUN_VERSION="quasar5000_v1"
export QUASAR_STAGE_STEPS="5000"
export QUASAR_STAGE_KEEP="1"
export QUASAR_FINAL_SEEDS="${QUASAR_FINAL_SEEDS:-123,1123}"
export QUASAR_BATCH_SIZE="${QUASAR_BATCH_SIZE:-64}"
export QUASAR_LEARNING_RATE="${QUASAR_LEARNING_RATE:-1e-4}"
export QUASAR_SHUFFLE_BUFFER="${QUASAR_SHUFFLE_BUFFER:-1000}"
export QUASAR_REG_LAMBDA="${QUASAR_REG_LAMBDA:-1.5}"
export QUASAR_BASIS_DIM="${QUASAR_BASIS_DIM:-30}"
export QUASAR_BASIS_ATTENTION_DIM="${QUASAR_BASIS_ATTENTION_DIM:-64}"
export QUASAR_BALANCE_EVERY="${QUASAR_BALANCE_EVERY:-25}"
export QUASAR_BALANCE_EMA="${QUASAR_BALANCE_EMA:-0.8}"
export QUASAR_TORCH_THREADS="${QUASAR_TORCH_THREADS:-4}"
export QUASAR_TRAIN_VERBOSE="${QUASAR_TRAIN_VERBOSE:-1}"
export QUASAR_LOG_EVERY="${QUASAR_LOG_EVERY:-250}"
export QUASAR_BARRIER_MINUTES="${QUASAR_BARRIER_MINUTES:-360}"
export QUASAR_STALE_MINUTES="${QUASAR_STALE_MINUTES:-240}"
export QUASAR_COORDINATOR_STALE_MINUTES="${QUASAR_COORDINATOR_STALE_MINUTES:-10}"
export QUASAR_POLL_SECONDS="${QUASAR_POLL_SECONDS:-20}"
export QUASAR_FORCE="${QUASAR_FORCE:-0}"

mkdir -p "${OUTPUT_DIR}"

JOB_CACHE_DIR="${TMPDIR:-/tmp}/quasar_hpo_${SLURM_ARRAY_JOB_ID:-local}_${SLURM_ARRAY_TASK_ID:-1}"
mkdir -p "${JOB_CACHE_DIR}/cuda" "${JOB_CACHE_DIR}/torch"
export CUDA_CACHE_PATH="${JOB_CACHE_DIR}/cuda"
export TORCH_HOME="${JOB_CACHE_DIR}/torch"

echo "host: $(hostname)"
echo "job: ${SLURM_ARRAY_JOB_ID:-${SLURM_JOB_ID:-local}} task ${SLURM_ARRAY_TASK_ID:-1}"
echo "script: ${HPO_DIR}/quasar_hpo.R"
echo "workflow: ${QUASAR_WORKFLOW_R}"
echo "method: ${QUASAR_METHOD_FILE}"
echo "output: ${QUASAR_SEARCH_OUTPUT}"
echo "started: $(date --iso-8601=seconds)"
echo "slurm job gpus: ${SLURM_JOB_GPUS:-unset}"
echo "cuda visible devices: ${CUDA_VISIBLE_DEVICES:-unset}"
nvidia-smi --query-gpu=name,memory.total --format=csv,noheader 2>/dev/null || true

module load ${MODULES}

CUDA_ROOT_DIR="${CUDA_HOME:-${CUDA_PATH:-${EBROOTCUDA:-}}}"
if [[ -z "${CUDA_ROOT_DIR}" ]] && command -v nvcc >/dev/null 2>&1; then
  CUDA_ROOT_DIR="$(dirname "$(dirname "$(readlink -f "$(command -v nvcc)")")")"
fi

NVRTC_LIBRARY=""
if [[ -n "${CUDA_ROOT_DIR}" && -d "${CUDA_ROOT_DIR}" ]]; then
  NVRTC_LIBRARY="$(find "${CUDA_ROOT_DIR}" \( -type f -o -type l \) -name 'libnvrtc.so.12' -print -quit 2>/dev/null)"
fi
if [[ -z "${NVRTC_LIBRARY}" ]] && command -v ldconfig >/dev/null 2>&1; then
  NVRTC_LIBRARY="$(ldconfig -p 2>/dev/null | awk '$1 == "libnvrtc.so.12" { print $NF; exit }')"
fi
if [[ -z "${NVRTC_LIBRARY}" || ! -e "${NVRTC_LIBRARY}" ]]; then
  echo "libnvrtc.so.12 was not found after loading: ${MODULES}" >&2
  echo "CUDA_HOME=${CUDA_HOME:-} CUDA_PATH=${CUDA_PATH:-} EBROOTCUDA=${EBROOTCUDA:-}" >&2
  exit 2
fi

CUDA_LIB_DIR="$(dirname "${NVRTC_LIBRARY}")"
CUDA_MOUNT="/opt/quasar-cuda-libs"
CONTAINER_LD_LIBRARY_PATH="${CUDA_MOUNT}:/.singularity.d/libs"
APPTAINER_ARGS=(
  exec
  --nv
  --bind "${BIND_ROOT}"
  --bind "${HPO_DIR}:${HPO_DIR}"
  --bind "${CUDA_LIB_DIR}:${CUDA_MOUNT}:ro"
  --pwd "${HPO_DIR}"
  --env "LD_LIBRARY_PATH=${CONTAINER_LD_LIBRARY_PATH}"
  --env "QUASAR_NVRTC_LIBRARY=${CUDA_MOUNT}/libnvrtc.so.12"
  --env "CUDA_CACHE_PATH=${CUDA_CACHE_PATH}"
  --env "TORCH_HOME=${TORCH_HOME}"
)

if [[ -n "${CUDA_VISIBLE_DEVICES:-}" ]]; then
  APPTAINER_ARGS+=(--env "CUDA_VISIBLE_DEVICES=${CUDA_VISIBLE_DEVICES}")
fi

echo "cuda root: ${CUDA_ROOT_DIR}"
echo "nvrtc: ${NVRTC_LIBRARY}"

status=0
apptainer "${APPTAINER_ARGS[@]}" \
  "${CONTAINER}" \
  Rscript -e 'dyn.load(Sys.getenv("QUASAR_NVRTC_LIBRARY")); suppressPackageStartupMessages(library(torch)); if (!cuda_is_available()) stop("torch reports that CUDA is unavailable"); value <- torch_randn(c(2, 2), device = "cuda")$sum()$item(); cat(sprintf("CUDA preflight passed | devices=%d | current=%d | value=%.6f\n", cuda_device_count(), cuda_current_device(), value))' || status=$?

if [[ "${status}" -eq 0 ]]; then
  apptainer "${APPTAINER_ARGS[@]}" \
    "${CONTAINER}" \
    Rscript "${HPO_DIR}/quasar_hpo.R" pipeline || status=$?
fi

echo "finished: $(date --iso-8601=seconds) | exit: ${status}"
exit "${status}"
