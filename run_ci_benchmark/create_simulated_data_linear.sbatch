#!/bin/bash
#SBATCH --job-name=ci_sim_linear
#SBATCH --partition=standard96s:shared
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=48G
#SBATCH --time=02:00:00
#SBATCH --output=/dev/null
#SBATCH --error=/dev/null

# Builds the linear-mixing CI/PI simulation (create_simulated_data_linear.R) on the HPC:
#   <PROJ>/data/data_derived/benchmark_ci/simulated_data_lin_k{20,50,100}/
# Submit from run_ci_benchmark/:  sbatch create_simulated_data_linear.sbatch
# Other kappas / repetitions:      sbatch --export=ALL,CI_KAPPAS=20,CI_N_REPETITIONS=3 create_simulated_data_linear.sbatch

set -euo pipefail
PROJ=/mnt/ceph-hdd/cold/nhr_ni_starter_26854
CODE=${PROJ}/bulk_deconvolution/proportion_decon_benchmark/run_ci_benchmark
SIF=${PROJ}/bulk_deconvolution/code/container/r-torch.sif
LOGDIR=${CODE}/slurm_logs
mkdir -p "${LOGDIR}"
exec > "${LOGDIR}/${SLURM_JOB_NAME}-${SLURM_JOB_ID}.log" 2>&1

export CI_KAPPAS="${CI_KAPPAS:-20,50,100}"
export CI_N_REPETITIONS="${CI_N_REPETITIONS:-10}"
echo "Started: $(date)  kappas=${CI_KAPPAS}  repetitions=${CI_N_REPETITIONS}"
module load apptainer
apptainer exec --bind "${PROJ}:${PROJ}" \
  --env CI_KAPPAS="${CI_KAPPAS}" --env CI_N_REPETITIONS="${CI_N_REPETITIONS}" \
  --pwd "${CODE}" "${SIF}" Rscript create_simulated_data_linear.R
echo "Finished: $(date)"
