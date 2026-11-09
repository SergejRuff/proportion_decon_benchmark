#!/bin/bash
#SBATCH --job-name=quasar_mrp
#SBATCH --partition=grete:shared
#SBATCH --gpus=A100:1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=16
#SBATCH --time=12:00:00
#SBATCH --array=0-7
#SBATCH --output=/dev/null
#SBATCH --error=/dev/null

set -euo pipefail


PROJ=/mnt/ceph-hdd/cold/nhr_ni_starter_26854
CODE=${PROJ}/bulk_deconvolution/proportion_decon_benchmark/methods_python/missing_rare_permutation_test
SIF=${PROJ}/bulk_deconvolution/code/container/r-torch.sif
source "${CODE}/resolve_task.sh" "${1:-noise}"

LOGDIR=${CODE}/slurm_logs/${BENCHMARK}

mkdir -p "${LOGDIR}"
exec > "${LOGDIR}/${SLURM_JOB_NAME}-${SLURM_ARRAY_JOB_ID}_${SLURM_ARRAY_TASK_ID}.log" 2>&1

trap 'rc=$?; echo "Finished:   $(date) (exit ${rc})"' EXIT

case "${BENCHMARK}" in
  baseline|noise|missing|rare|shift) ;;
  all) echo "array task ${SLURM_ARRAY_TASK_ID} is beyond the last benchmark task, nothing to do"; exit 0 ;;
  *) echo "usage: sbatch quasar.sbatch [baseline|noise|missing|rare|shift]   (no argument: noise; submit.sh selects unfinished tasks)" >&2; exit 1 ;;
esac

module load cuda/12.6.2 apptainer

if [[ "${CUDA_VISIBLE_DEVICES:-}" == MIG-* ]]; then
  echo "ERROR: got a MIG slice (${CUDA_VISIBLE_DEVICES}), not a full GPU; resubmit so the job lands on a full A100" >&2
  exit 1
fi

CUDA_HOME=$(dirname "$(dirname "$(which nvcc)")")

export APPTAINERENV_LD_LIBRARY_PATH="${CUDA_HOME}/lib64:${LD_LIBRARY_PATH:-}"
export APPTAINERENV_PYTORCH_CUDA_ALLOC_CONF=expandable_segments:True

echo "Job:        ${SLURM_JOB_NAME} (${SLURM_ARRAY_JOB_ID}_${SLURM_ARRAY_TASK_ID})"
echo "Benchmark:  ${BENCHMARK} (task ${TASK_ID})"
echo "Node:       $(hostname)"
echo "GPU(s):     ${CUDA_VISIBLE_DEVICES:-none}"
echo "CPUs:       ${SLURM_CPUS_PER_TASK}"
echo "Started:    $(date)"
echo "Container:  ${SIF}"
echo "CUDA_HOME:  ${CUDA_HOME}"
echo "-------------------------------------------------------------------"

nvidia-smi || true

apptainer exec --nv \
  --bind "${PROJ}:${PROJ}" \
  --bind "${CUDA_HOME}:${CUDA_HOME}" \
  --pwd "${CODE}" \
  "${SIF}" \
  bash -lc "
    Rscript -e 'library(torch); cat(\"CUDA available:\", cuda_is_available(), \"\n\")'
    Rscript run_quasar.R ${BENCHMARK} ${TASK_ID}
  "
