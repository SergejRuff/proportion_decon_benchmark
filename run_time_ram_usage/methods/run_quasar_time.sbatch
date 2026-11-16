#!/bin/bash
#SBATCH --job-name=quasar_time_ram
#SBATCH --partition=grete:shared,grete-h100:shared
#SBATCH --gpus=1
#SBATCH --exclude=ggpu[135-136]
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --time=03:00:00
#SBATCH --array=0-59%8
#SBATCH --output=/dev/null
#SBATCH --error=/dev/null

# HIV pseudobulks (train 100 ... 20,000, test 10 ... 5,000), 3 repeats with different seeds:
#   TRAINING-SIZE : train size varies, test fixed at 1,000
#   TEST-SIZE     : test size varies, train fixed at 5,000
# tasks 0-19 are repeat 1 of all 20 conditions, 20-39 repeat 2, 40-59 repeat 3
# ("Rscript methods/quasar_time_ram.R list" prints the table)
#
# Runs in the r-torch container on the GPU. REQUIRE_GPU=TRUE (default) stops the
# task if torch sees no GPU, so no run is silently timed on the CPU.
# Same CPU allocation as the Scaden/DISSECT/TAPE Python runs (1 CPU per task).

set -uo pipefail

# Keep completed repetitions; run missing/failed ones. OVERWRITE=TRUE replaces results.
export OVERWRITE="${OVERWRITE:-FALSE}"
REQUIRE_GPU="${REQUIRE_GPU:-TRUE}"

PROJ=/mnt/ceph-hdd/cold/nhr_ni_starter_26854
CODE=${PROJ}/bulk_deconvolution/proportion_decon_benchmark/run_time_ram_usage
SIF=${PROJ}/bulk_deconvolution/code/container/r-torch.sif
QUASAR_CODE_DIR=${QUASAR_CODE_DIR:-${PROJ}/bulk_deconvolution/code/quasar_method/quasar_workflow/R}

OUTPUT_ROOT="${TR_OUTPUT_ROOT:-${CODE}/output/hiv/size_scaling_v2}/quasar"
LOG_DIR=${OUTPUT_ROOT}/slurm_logs
mkdir -p "${OUTPUT_ROOT}" "${LOG_DIR}"

LOG_BASE=${SLURM_JOB_NAME}-${SLURM_ARRAY_JOB_ID}-${SLURM_ARRAY_TASK_ID}
exec > >(tee -a "${LOG_DIR}/${LOG_BASE}.out") \
     2> >(tee -a "${LOG_DIR}/${LOG_BASE}.err" >&2)

echo "Overwrite existing measurements: ${OVERWRITE}"
echo "Job:        ${SLURM_JOB_NAME} (${SLURM_ARRAY_JOB_ID} task ${SLURM_ARRAY_TASK_ID})"
echo "Node:       $(hostname)"
echo "GPU(s):     ${CUDA_VISIBLE_DEVICES:-none}"
echo "CPUs:       ${SLURM_CPUS_PER_TASK:-unset}"
echo "Started:    $(date)"
echo "Code:       ${CODE}"
echo "QUASAR:     ${QUASAR_CODE_DIR}"
echo "Container:  ${SIF}"
echo "-------------------------------------------------------------------"

module load cuda/12.6.2 apptainer

if [[ "${CUDA_VISIBLE_DEVICES:-}" == MIG-* ]]; then
  echo "ERROR: got a MIG slice (${CUDA_VISIBLE_DEVICES}), not a full GPU; resubmit so the job lands on a full A100 or H100" >&2
  exit 1
fi

CUDA_HOME=$(dirname "$(dirname "$(which nvcc)")")
export APPTAINERENV_LD_LIBRARY_PATH="${CUDA_HOME}/lib64:${LD_LIBRARY_PATH:-}"
export APPTAINERENV_CUDA_HOME="${CUDA_HOME}"
export APPTAINERENV_PYTORCH_CUDA_ALLOC_CONF=expandable_segments:True

nvidia-smi || true

apptainer exec --nv \
  --env "OVERWRITE=${OVERWRITE}" \
  --env "REQUIRE_GPU=${REQUIRE_GPU}" \
  --env "QUASAR_CODE_DIR=${QUASAR_CODE_DIR}" \
  --env "OMP_NUM_THREADS=${SLURM_CPUS_PER_TASK:-1}" \
  --env "MKL_NUM_THREADS=${SLURM_CPUS_PER_TASK:-1}" \
  --env "OPENBLAS_NUM_THREADS=${SLURM_CPUS_PER_TASK:-1}" \
  --bind "${PROJ}:${PROJ}" \
  --bind "${CUDA_HOME}:${CUDA_HOME}" \
  --pwd "${CODE}" \
  "${SIF}" \
  env -u BASH_ENV TASK_ID="${SLURM_ARRAY_TASK_ID}" \
      ${TR_OUTPUT_ROOT:+TR_OUTPUT_ROOT="${TR_OUTPUT_ROOT}"} \
      ${TR_DATA_ROOT:+TR_DATA_ROOT="${TR_DATA_ROOT}"} \
      bash --noprofile --norc -s <<'CONTAINER_SCRIPT'
set -uo pipefail
echo "Inside container"
Rscript -e 'library(torch); ok <- cuda_is_available(); cat("CUDA available:", ok, "\n");
            if (!ok && toupper(Sys.getenv("REQUIRE_GPU", "TRUE")) == "TRUE")
              { cat("ERROR: torch sees no GPU; refusing to time QUASAR on the CPU (REQUIRE_GPU=FALSE to allow)\n"); quit(status = 3) }' \
  || exit $?
Rscript methods/quasar_time_ram.R "${TASK_ID}"
CONTAINER_SCRIPT

status=$?

echo "-------------------------------------------------------------------"
echo "Finished:   $(date)"
echo "Exit code:  ${status}"
echo
echo "Measurements written:"
ls -la "${OUTPUT_ROOT}"/*.txt 2>/dev/null || true

exit "${status}"
