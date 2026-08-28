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

# ---------------------------------------------------------------- paths -----
export QUASAR_PROJECT_DIR="${PROJECT_DIR}"
export QUASAR_WORKFLOW_R="${QUASAR_WORKFLOW_R:-${PROJECT_DIR}/code/quasar_method/quasar_workflow/R}"
# leave empty unless a single extra method file has to be sourced on top
export QUASAR_METHOD_FILE="${QUASAR_METHOD_FILE:-}"

export QUASAR_DATA_DIR="${QUASAR_DATA_DIR:-${PROJECT_DIR}/data/data_derived/dengue/hyperparameter_search_data}"
export QUASAR_TRAIN_BULK="${QUASAR_TRAIN_BULK:-${QUASAR_DATA_DIR}/train_pseudobulk_dengue.RDS}"
export QUASAR_TEST_BULK="${QUASAR_TEST_BULK:-${QUASAR_DATA_DIR}/test_pseudobulk_dengue.RDS}"
export QUASAR_SEARCH_OUTPUT="${OUTPUT_DIR}"
export QUASAR_RUN_VERSION="${QUASAR_RUN_VERSION:-dengue_grid_v1}"

# --------------------------------------------------------- data handling ----
export QUASAR_TOP_PERC="${QUASAR_TOP_PERC:-0.9}"
export QUASAR_VALIDATION_FRACTION="${QUASAR_VALIDATION_FRACTION:-0.5}"
# 0 = use every pseudobulk; lower these if the GPU runs out of memory
export QUASAR_MAX_SOURCE_SAMPLES="${QUASAR_MAX_SOURCE_SAMPLES:-0}"
export QUASAR_MAX_TARGET_SAMPLES="${QUASAR_MAX_TARGET_SAMPLES:-0}"

# ------------------------------------------------------- search settings ----
export QUASAR_SEARCH_SEED="${QUASAR_SEARCH_SEED:-123}"
export QUASAR_SEARCH_CONFIGS="${QUASAR_SEARCH_CONFIGS:-96}"
export QUASAR_N_STEPS="${QUASAR_N_STEPS:-5000}"
export QUASAR_STAGE_STEPS="${QUASAR_STAGE_STEPS:-5000,5000}"
export QUASAR_STAGE_KEEP="${QUASAR_STAGE_KEEP:-8,1}"
export QUASAR_FINAL_SEEDS="${QUASAR_FINAL_SEEDS:-123,1123,2123}"

# --------------------------------------------------------- fixed training ---
export QUASAR_SHUFFLE_BUFFER="${QUASAR_SHUFFLE_BUFFER:-1000}"
export QUASAR_REG_LAMBDA="${QUASAR_REG_LAMBDA:-1.5}"
export QUASAR_REG_ANNEAL_FRACTION="${QUASAR_REG_ANNEAL_FRACTION:-0.125}"
export QUASAR_PREDICTOR_HIDDEN_DIM="${QUASAR_PREDICTOR_HIDDEN_DIM:-64}"
export QUASAR_BASIS_DIM="${QUASAR_BASIS_DIM:-30}"
export QUASAR_BASIS_HIDDEN_DIM="${QUASAR_BASIS_HIDDEN_DIM:-64}"
export QUASAR_BASIS_RIDGE="${QUASAR_BASIS_RIDGE:-1.0}"
export QUASAR_TAU_BASIS="${QUASAR_TAU_BASIS:-1.0}"
export QUASAR_TAU_RANK="${QUASAR_TAU_RANK:-1.0}"
export QUASAR_TORCH_THREADS="${QUASAR_TORCH_THREADS:-4}"
export QUASAR_TRAIN_VERBOSE="${QUASAR_TRAIN_VERBOSE:-1}"
export QUASAR_LOG_EVERY="${QUASAR_LOG_EVERY:-250}"
export QUASAR_HISTORY_THIN="${QUASAR_HISTORY_THIN:-10}"

# ------------------------------------------------------------- figures ------
export QUASAR_FIG_DPI="${QUASAR_FIG_DPI:-300}"
export QUASAR_FIG_FORMATS="${QUASAR_FIG_FORMATS:-png,tiff,pdf}"

# ---------------------------------------------------------- coordination ----
export QUASAR_BARRIER_MINUTES="${QUASAR_BARRIER_MINUTES:-720}"
export QUASAR_STALE_MINUTES="${QUASAR_STALE_MINUTES:-240}"
export QUASAR_COORDINATOR_STALE_MINUTES="${QUASAR_COORDINATOR_STALE_MINUTES:-15}"
export QUASAR_POLL_SECONDS="${QUASAR_POLL_SECONDS:-20}"
export QUASAR_FORCE="${QUASAR_FORCE:-0}"

mkdir -p "${OUTPUT_DIR}/logs"

JOB_CACHE_DIR="${TMPDIR:-/tmp}/quasar_hpo_${SLURM_ARRAY_JOB_ID:-local}_${SLURM_ARRAY_TASK_ID:-1}"
mkdir -p "${JOB_CACHE_DIR}/cuda"
export CUDA_CACHE_PATH="${JOB_CACHE_DIR}/cuda"
unset TORCH_HOME

echo "host: $(hostname)"
echo "job: ${SLURM_ARRAY_JOB_ID:-${SLURM_JOB_ID:-local}} task ${SLURM_ARRAY_TASK_ID:-1}"
echo "script: ${HPO_DIR}/quasar_hpo.R"
echo "workflow: ${QUASAR_WORKFLOW_R}"
echo "train bulk: ${QUASAR_TRAIN_BULK}"
echo "test bulk: ${QUASAR_TEST_BULK}"
echo "output: ${QUASAR_SEARCH_OUTPUT} (run ${QUASAR_RUN_VERSION})"
echo "started: $(date --iso-8601=seconds)"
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
)
if [[ -n "${CUDA_VISIBLE_DEVICES:-}" ]]; then
  APPTAINER_ARGS+=(--env "CUDA_VISIBLE_DEVICES=${CUDA_VISIBLE_DEVICES}")
fi

echo "cuda root: ${CUDA_ROOT_DIR}"
echo "nvrtc: ${NVRTC_LIBRARY}"

status=0
apptainer "${APPTAINER_ARGS[@]}" "${CONTAINER}" \
  Rscript -e 'dyn.load(Sys.getenv("QUASAR_NVRTC_LIBRARY")); suppressPackageStartupMessages(library(torch)); if (!cuda_is_available()) stop("torch reports that CUDA is unavailable"); value <- torch_randn(c(2, 2), device = "cuda")$sum()$item(); cat(sprintf("CUDA preflight passed | devices=%d | value=%.6f\n", cuda_device_count(), value))' || status=$?

if [[ "${status}" -eq 0 ]]; then
  apptainer "${APPTAINER_ARGS[@]}" "${CONTAINER}" \
    Rscript "${HPO_DIR}/quasar_hpo.R" "${QUASAR_COMMAND:-pipeline}" || status=$?
fi

echo "finished: $(date --iso-8601=seconds) | exit: ${status}"
exit "${status}"