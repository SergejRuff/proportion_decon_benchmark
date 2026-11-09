#!/bin/bash
#SBATCH --job-name=tape_highres_mrp
#SBATCH --partition=grete:shared
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=16
#SBATCH --gpus=A100:1
#SBATCH --time=48:00:00
#SBATCH --array=0-7
#SBATCH --output=/dev/null
#SBATCH --error=/dev/null

set -euo pipefail

MODE=high_resolution

PROJ=/mnt/ceph-hdd/cold/nhr_ni_starter_26854
CODE=${PROJ}/bulk_deconvolution/proportion_decon_benchmark/methods_python/missing_rare_permutation_test
SIF=${PROJ}/bulk_deconvolution/code/container/deconv-gpu.sif
source "${CODE}/resolve_task.sh" "${1:-noise}"

LOGDIR=${CODE}/slurm_logs/${BENCHMARK}

mkdir -p "${LOGDIR}"
exec > "${LOGDIR}/${SLURM_JOB_NAME}-${SLURM_ARRAY_JOB_ID}_${SLURM_ARRAY_TASK_ID}.log" 2>&1

trap 'rc=$?; echo "Finished:   $(date) (exit ${rc})"' EXIT

case "${BENCHMARK}" in
  baseline|noise|missing|rare|shift) ;;
  all) echo "array task ${SLURM_ARRAY_TASK_ID} is beyond the last benchmark task, nothing to do"; exit 0 ;;
  *) echo "usage: sbatch tape_highres.sbatch [baseline|noise|missing|rare|shift]   (no argument: noise; submit.sh selects unfinished tasks)" >&2; exit 1 ;;
esac

module load cuda/12.6.2 apptainer

echo "Job:        ${SLURM_JOB_NAME} (${SLURM_ARRAY_JOB_ID}_${SLURM_ARRAY_TASK_ID})"
echo "Benchmark:  ${BENCHMARK} (task ${TASK_ID})"
echo "TAPE mode:  ${MODE}"
echo "Node:       $(hostname)"
echo "GPU(s):     ${CUDA_VISIBLE_DEVICES:-none}"
echo "Started:    $(date)"
echo "Container:  ${SIF}"
echo "-------------------------------------------------------------------"

apptainer exec --nv \
  --bind "${PROJ}:${PROJ}" \
  --pwd "${CODE}" \
  "${SIF}" \
  bash -lc "
    python -c 'import torch; print(\"PyTorch:\", torch.__version__, \"| CUDA available:\", torch.cuda.is_available())'
    python -u run_tape.py ${BENCHMARK} ${TASK_ID} ${MODE}
  "
