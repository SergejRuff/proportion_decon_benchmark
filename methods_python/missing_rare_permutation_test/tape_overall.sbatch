#!/bin/bash
#SBATCH --job-name=tape_overall_mrp
#SBATCH --partition=grete:shared
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=16
#SBATCH --gpus=A100:1
#SBATCH --time=24:00:00
#SBATCH --array=0-29
#SBATCH --output=/dev/null
#SBATCH --error=/dev/null

set -euo pipefail

BENCHMARK=${1:-}
MODE=overall

PROJ=/mnt/ceph-hdd/cold/nhr_ni_starter_26854
CODE=${PROJ}/bulk_deconvolution/proportion_decon_benchmark/methods_python/missing_rare_permutation_test
SIF=${PROJ}/bulk_deconvolution/code/container/deconv-gpu.sif
LOGDIR=${CODE}/slurm_logs/${BENCHMARK:-unset}

mkdir -p "${LOGDIR}"
exec > "${LOGDIR}/${SLURM_JOB_NAME}-${SLURM_ARRAY_JOB_ID}_${SLURM_ARRAY_TASK_ID}.log" 2>&1

trap 'echo "Finished:   $(date) (exit $?)"' EXIT

case "${BENCHMARK}" in
  noise|missing|rare) ;;
  *) echo "usage: sbatch --array=0-N tape_overall.sbatch <noise|missing|rare>" >&2; exit 1 ;;
esac

module load cuda/12.6.2 apptainer

echo "Job:        ${SLURM_JOB_NAME} (${SLURM_ARRAY_JOB_ID}_${SLURM_ARRAY_TASK_ID})"
echo "Benchmark:  ${BENCHMARK}"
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
    python -u run_tape.py ${BENCHMARK} ${SLURM_ARRAY_TASK_ID} ${MODE}
  "
