#!/bin/bash
#SBATCH --job-name=ci_plot
#SBATCH --partition=standard96s:shared
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=8G
#SBATCH --time=00:30:00
#SBATCH --output=/dev/null
#SBATCH --error=/dev/null
set -euo pipefail
PROJ=/mnt/ceph-hdd/cold/nhr_ni_starter_26854
CODE=${PROJ}/bulk_deconvolution/proportion_decon_benchmark/run_ci_benchmark
SIF=${PROJ}/bulk_deconvolution/code/container/r-torch.sif
LOGDIR=${CODE}/slurm_logs
mkdir -p "${LOGDIR}"
exec > "${LOGDIR}/${SLURM_JOB_NAME}-${SLURM_JOB_ID}.log" 2>&1
export CI_DIR="${CI_DIR:-${PROJ}/bulk_deconvolution/data/data_derived/benchmark_ci}"
EXTRA_ENV=()
for key in CI_SCENARIO CI_N_TRAIN CI_RESULTS_DIR CI_DATA_DIR CI_OUT_DIR PRECISION_WEIGHT; do
  if [[ -n "${!key:-}" ]]; then EXTRA_ENV+=(--env "${key}=${!key}"); fi
done
module load apptainer
apptainer exec --bind "${PROJ}:${PROJ}" \
  --env CI_DIR="${CI_DIR}" --env CI_DESIGN=exact \
  "${EXTRA_ENV[@]}" --pwd "${CODE}" "${SIF}" Rscript --vanilla plot_ci_benchmark.R
