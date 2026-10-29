#!/bin/bash
#SBATCH --job-name=rnasieve_covid_mismatch
#SBATCH --partition=large96s
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=16
#SBATCH --time=48:00:00
#SBATCH --array=0-9
#SBATCH --mem=180G
#SBATCH --output=/dev/null
#SBATCH --error=/dev/null

set -euo pipefail

# Set TRUE to replace existing results; also accepts OVERWRITE=TRUE sbatch ...
export OVERWRITE="${OVERWRITE:-FALSE}"

PROJ=/mnt/ceph-hdd/cold/nhr_ni_starter_26854
CODE=${PROJ}/bulk_deconvolution/proportion_decon_benchmark/methods_python/covid_healthy_mismatch
SCRIPT=${CODE}/rna_sieve_healthy.py
LOGDIR=${CODE}/slurm_logs

mkdir -p ${LOGDIR}

LOG=${LOGDIR}/${SLURM_JOB_NAME}-${SLURM_ARRAY_JOB_ID}_${SLURM_ARRAY_TASK_ID}.log
exec > ${LOG} 2>&1

echo "Overwrite existing results: ${OVERWRITE}"
echo "Job started on: $(hostname)"
echo "Date: $(date)"
echo "Array task: ${SLURM_ARRAY_TASK_ID}"
echo "CODE=${CODE}"
echo "SCRIPT=${SCRIPT}"

export OMP_NUM_THREADS=${SLURM_CPUS_PER_TASK}
export MKL_NUM_THREADS=${SLURM_CPUS_PER_TASK}
export OPENBLAS_NUM_THREADS=${SLURM_CPUS_PER_TASK}

source /user/sergej.ruff01/u25889/envs/tape/bin/activate

which python
python --version

cd ${CODE}

python -u ${SCRIPT} ${SLURM_ARRAY_TASK_ID}

echo "Job finished on: $(date)"
