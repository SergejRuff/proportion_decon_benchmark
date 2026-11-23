#!/bin/bash
#SBATCH --job-name=ci_sim_linear
#SBATCH --partition=standard96s:shared
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=48G
#SBATCH --time=02:00:00
#SBATCH --output=/dev/null
#SBATCH --error=/dev/null

# Exact-label known-function simulation; three distinct functions, 10 refits total (4/3/3).
# Submit from run_ci_benchmark/: sbatch create_simulated_data_linear.sbatch
# The simulator writes exact_tasks.csv; default fitting array is 0-9.

set -euo pipefail
PROJ=/mnt/ceph-hdd/cold/nhr_ni_starter_26854
CODE=${PROJ}/bulk_deconvolution/proportion_decon_benchmark/run_ci_benchmark
SIF=${PROJ}/bulk_deconvolution/code/container/r-torch.sif
LOGDIR=${CODE}/slurm_logs
mkdir -p "${LOGDIR}"
exec > "${LOGDIR}/${SLURM_JOB_NAME}-${SLURM_JOB_ID}.log" 2>&1

export CI_DIR="${CI_DIR:-${PROJ}/bulk_deconvolution/data/data_derived/benchmark_ci}"
export CI_N_RUNS="${CI_N_RUNS:-10}"
export CI_N_TRAIN_SIM="${CI_N_TRAIN_SIM:-10000}"
export CI_N_TEST_SIM="${CI_N_TEST_SIM:-1000}"
export CI_SIM_SEED="${CI_SIM_SEED:-20261122}"
EXTRA_ENV=()
if [[ -n "${COVID_TRAIN_FILE:-}" ]]; then EXTRA_ENV+=(--env "COVID_TRAIN_FILE=${COVID_TRAIN_FILE}"); fi
# Optional label noise: y ~ Dirichlet(CI_LABEL_KAPPA * p); unset = noise-free
if [[ -n "${CI_LABEL_KAPPA:-}" ]]; then EXTRA_ENV+=(--env "CI_LABEL_KAPPA=${CI_LABEL_KAPPA}"); fi
# Optional: realistic test points from a COVID test pseudobulk file, sparse training compositions
if [[ -n "${CI_TEST_FILE:-}" ]]; then EXTRA_ENV+=(--env "CI_TEST_FILE=${CI_TEST_FILE}"); fi
if [[ -n "${CI_TRAIN_COMPOSITION:-}" ]]; then EXTRA_ENV+=(--env "CI_TRAIN_COMPOSITION=${CI_TRAIN_COMPOSITION}"); fi
if [[ -n "${CI_TEST_CONCENTRATION:-}" ]]; then EXTRA_ENV+=(--env "CI_TEST_CONCENTRATION=${CI_TEST_CONCENTRATION}"); fi
echo "Started: $(date)  functions=3  total runs=${CI_N_RUNS}  label kappa=${CI_LABEL_KAPPA:-none (noise-free)}  test file=${CI_TEST_FILE:-none (Dirichlet)}  train composition=${CI_TRAIN_COMPOSITION:-atlas}  test concentration=${CI_TEST_CONCENTRATION:-1}"
module load apptainer
apptainer exec --bind "${PROJ}:${PROJ}" \
  --env CI_DIR="${CI_DIR}" \
  --env CI_N_RUNS="${CI_N_RUNS}" \
  --env CI_N_TRAIN_SIM="${CI_N_TRAIN_SIM}" --env CI_N_TEST_SIM="${CI_N_TEST_SIM}" \
  --env CI_SIM_SEED="${CI_SIM_SEED}" \
  "${EXTRA_ENV[@]}" \
  --pwd "${CODE}" "${SIF}" Rscript --vanilla create_simulated_data_linear.R
echo "Finished: $(date)"
