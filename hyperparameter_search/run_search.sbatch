#!/bin/bash
#SBATCH --job-name=quasar-hpo
#SBATCH --partition=grete:shared
#SBATCH --gpus=1
#SBATCH --cpus-per-task=16
#SBATCH --time=12:00:00
#SBATCH --array=1-8%8
#SBATCH --exclude=ggpu102
#SBATCH --chdir=/mnt/ceph-hdd/cold/nhr_ni_starter_26854/bulk_deconvolution/proportion_decon_benchmark/hyperparameter_search
#SBATCH --output=/dev/null
#SBATCH --error=/dev/null

set -uo pipefail

PROJ=/mnt/ceph-hdd/cold/nhr_ni_starter_26854
HPO_DIR=${PROJ}/bulk_deconvolution/proportion_decon_benchmark/hyperparameter_search
OUTPUT_DIR=${HPO_DIR}/output
LOG_DIR=${OUTPUT_DIR}/logs
SIF=${PROJ}/bulk_deconvolution/code/container/r-torch.sif

mkdir -p "${OUTPUT_DIR}" "${LOG_DIR}"

LOG_BASE=${SLURM_JOB_NAME}-${SLURM_ARRAY_JOB_ID:-local}-${SLURM_ARRAY_TASK_ID:-1}
exec > >(tee -a "${LOG_DIR}/${LOG_BASE}.out") \
    2> >(tee -a "${LOG_DIR}/${LOG_BASE}.err" >&2)

# ---- paths ------------------------------------------------------------------
export QUASAR_PROJECT_DIR=${PROJ}/bulk_deconvolution
export QUASAR_WORKFLOW_R=${QUASAR_PROJECT_DIR}/code/quasar_method/quasar_workflow/R
export QUASAR_DATA_DIR=${QUASAR_PROJECT_DIR}/data/data_derived/dengue/hyperparameter_search_data
export QUASAR_TRAIN_BULK=${QUASAR_DATA_DIR}/train_pseudobulk_dengue.RDS
export QUASAR_TEST_BULK=${QUASAR_DATA_DIR}/test_pseudobulk_dengue.RDS
export QUASAR_SEARCH_OUTPUT=${OUTPUT_DIR}
export QUASAR_RUN_VERSION=${QUASAR_RUN_VERSION:-dengue_grid_v1}

# ---- search -----------------------------------------------------------------
export QUASAR_SEARCH_SEED=${QUASAR_SEARCH_SEED:-123}
export QUASAR_SEARCH_CONFIGS=${QUASAR_SEARCH_CONFIGS:-96}
export QUASAR_N_STEPS=${QUASAR_N_STEPS:-5000}
export QUASAR_STAGE_STEPS=${QUASAR_STAGE_STEPS:-5000,5000}
export QUASAR_STAGE_KEEP=${QUASAR_STAGE_KEEP:-8,1}
export QUASAR_FINAL_SEEDS=${QUASAR_FINAL_SEEDS:-123,1123,2123}
export QUASAR_VALIDATION_FRACTION=${QUASAR_VALIDATION_FRACTION:-0.5}

# 0 = use every pseudobulk; lower if the GPU runs out of memory
export QUASAR_MAX_SOURCE_SAMPLES=${QUASAR_MAX_SOURCE_SAMPLES:-0}
export QUASAR_MAX_TARGET_SAMPLES=${QUASAR_MAX_TARGET_SAMPLES:-0}

# ---- run control ------------------------------------------------------------
export QUASAR_TORCH_THREADS=${QUASAR_TORCH_THREADS:-4}
export QUASAR_TRAIN_VERBOSE=${QUASAR_TRAIN_VERBOSE:-1}
export QUASAR_FIG_FORMATS=${QUASAR_FIG_FORMATS:-png,tiff,pdf}
export QUASAR_FORCE=${QUASAR_FORCE:-0}

echo "Job:       ${SLURM_ARRAY_JOB_ID:-local} task ${SLURM_ARRAY_TASK_ID:-1}"
echo "Node:      $(hostname)"
echo "Started:   $(date)"
echo "Container: ${SIF}"
echo "Workflow:  ${QUASAR_WORKFLOW_R}"
echo "Run:       ${QUASAR_RUN_VERSION}"
echo "Command:   ${QUASAR_COMMAND:-pipeline}"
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
    Rscript "${HPO_DIR}/quasar_hpo.R" "${QUASAR_COMMAND:-pipeline}" || status=$?
fi

echo "Finished:  $(date) | exit ${status}"
exit "${status}"