#!/bin/bash
#SBATCH --job-name=quasar_realdata_cpu
#SBATCH --partition=large96s
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=32
#SBATCH --mem=128G
#SBATCH --time=10:00:00
#SBATCH --array=0-7
#SBATCH --output=/dev/null
#SBATCH --error=/dev/null

set -euo pipefail

export OVERWRITE="${OVERWRITE:-FALSE}"

export OMP_NUM_THREADS="${SLURM_CPUS_PER_TASK:-1}"
export MKL_NUM_THREADS="${SLURM_CPUS_PER_TASK:-1}"
export OPENBLAS_NUM_THREADS="${SLURM_CPUS_PER_TASK:-1}"
export NUMEXPR_NUM_THREADS="${SLURM_CPUS_PER_TASK:-1}"

PROJ=/mnt/ceph-hdd/cold/nhr_ni_starter_26854
CODE=${PROJ}/bulk_deconvolution/proportion_decon_benchmark/methods_python/run_meth_realbulk
SIF=${PROJ}/bulk_deconvolution/code/container/r-torch.sif
LOGDIR=${CODE}/slurm_logs

mkdir -p "${LOGDIR}"

LOG=${LOGDIR}/${SLURM_JOB_NAME}-${SLURM_ARRAY_JOB_ID}_${SLURM_ARRAY_TASK_ID}.log
exec > "${LOG}" 2>&1

module load apptainer

echo "Overwrite existing results: ${OVERWRITE}"
echo "Job:        ${SLURM_JOB_NAME} (${SLURM_ARRAY_JOB_ID}_${SLURM_ARRAY_TASK_ID})"
echo "Node:       $(hostname)"
echo "Device:     CPU (${SLURM_CPUS_PER_TASK} threads)"
echo "Array task: ${SLURM_ARRAY_TASK_ID}"
echo "Started:    $(date)"
echo "-------------------------------------------------------------------"

apptainer exec \
  --bind "${PROJ}:${PROJ}" \
  --env OVERWRITE="${OVERWRITE}" \
  --env OMP_NUM_THREADS="${OMP_NUM_THREADS}" \
  --env MKL_NUM_THREADS="${MKL_NUM_THREADS}" \
  --env OPENBLAS_NUM_THREADS="${OPENBLAS_NUM_THREADS}" \
  --env NUMEXPR_NUM_THREADS="${NUMEXPR_NUM_THREADS}" \
  --env CUDA_VISIBLE_DEVICES="" \
  --pwd "${CODE}" \
  "${SIF}" \
  env -u BASH_ENV bash --noprofile --norc -c "
    Rscript -e 'library(torch); cat(\"CUDA available:\", cuda_is_available(), \"| torch threads:\", torch_get_num_threads(), \"\n\")'
    Rscript run_quasar_real.R ${SLURM_ARRAY_TASK_ID}
  "

echo "-------------------------------------------------------------------"
echo "Finished:   $(date)"
