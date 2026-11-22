#!/bin/bash
#SBATCH --job-name=quasar_ci
#SBATCH --partition=grete-h100:shared
#SBATCH --gpus=1
# One full H100 per task (grete-h100:shared has H100 nodes only).
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=48G
#SBATCH --time=02:00:00
#SBATCH --array=0-9
#SBATCH --output=/dev/null
#SBATCH --error=/dev/null

# One QUASAR fit (defaults) per simulated repetition (30 repetitions -> tasks 0-29).
# Composition-target data (create_simulated_data_composition.R), one array per kappa:
#   CI_KAPPA=20  sbatch run_ci_benchmark/run_quasar_ci.sbatch
#   CI_KAPPA=50  sbatch run_ci_benchmark/run_quasar_ci.sbatch
#   CI_KAPPA=100 sbatch run_ci_benchmark/run_quasar_ci.sbatch
# Without CI_KAPPA: the original teacher data (simulated_data_30rep).
# Training-size sweep: add CI_N_TRAIN (fixed nested subset of the training mixtures), e.g.
#   for n in 500 1000 2500 5000; do CI_KAPPA=50 CI_N_TRAIN=$n sbatch run_ci_benchmark/run_quasar_ci.sbatch; done
#   output: output/quasar_comp_k50_n<N>  (all 10000 = the plain CI_KAPPA=50 run)
# Existing results are refit by default; keep them with: OVERWRITE=FALSE CI_KAPPA=20 sbatch run_ci_benchmark/run_quasar_ci.sbatch

set -euo pipefail

export OVERWRITE="${OVERWRITE:-TRUE}"

export OMP_NUM_THREADS="${SLURM_CPUS_PER_TASK:-1}"
export MKL_NUM_THREADS="${SLURM_CPUS_PER_TASK:-1}"
export OPENBLAS_NUM_THREADS="${SLURM_CPUS_PER_TASK:-1}"
export NUMEXPR_NUM_THREADS="${SLURM_CPUS_PER_TASK:-1}"

PROJ=/mnt/ceph-hdd/cold/nhr_ni_starter_26854
CODE=${PROJ}/bulk_deconvolution/proportion_decon_benchmark/run_ci_benchmark
SIF=${PROJ}/bulk_deconvolution/code/container/r-torch.sif
LOGDIR=${CODE}/slurm_logs

export CI_DIR=${PROJ}/bulk_deconvolution/data/data_derived/benchmark_ci
export CI_KAPPA="${CI_KAPPA:-}"
export CI_DESIGN="${CI_DESIGN:-comp}"
export CI_N_TRAIN="${CI_N_TRAIN:-0}"
export N_STEPS="${N_STEPS:-5000}"
N_TAG=""
if [[ "${CI_N_TRAIN}" != "0" ]]; then N_TAG="_n${CI_N_TRAIN}"; fi
# non-default training length (QUASAR default 5000 steps) gets its own output folder
if [[ "${N_STEPS}" != "5000" ]]; then N_TAG="${N_TAG}_s${N_STEPS}"; fi
if [[ -n "${CI_KAPPA}" ]]; then
  export CI_DATA_DIR=${CI_DIR}/simulated_data_${CI_DESIGN}_k${CI_KAPPA}
  export CI_OUT_DIR=${CI_DIR}/output/quasar_${CI_DESIGN}_k${CI_KAPPA}${N_TAG}
else
  export CI_DATA_DIR=${CI_DIR}/simulated_data_30rep
  export CI_OUT_DIR=${CI_DIR}/output/quasar_30rep${N_TAG}
fi
export QUASAR_CODE_DIR=${PROJ}/bulk_deconvolution/code/quasar_method/quasar_workflow/R

mkdir -p "${LOGDIR}"
LOG=${LOGDIR}/${SLURM_JOB_NAME}${CI_KAPPA:+_${CI_DESIGN}_k${CI_KAPPA}}${N_TAG}-${SLURM_ARRAY_JOB_ID}_${SLURM_ARRAY_TASK_ID}.log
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
echo "Train size: ${CI_N_TRAIN} (0 = all)"
echo "Steps:      ${N_STEPS}"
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
  --env CI_N_TRAIN="${CI_N_TRAIN}" \
  --env N_STEPS="${N_STEPS}" \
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
