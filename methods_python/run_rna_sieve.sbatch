#!/bin/bash
#SBATCH --job-name=rnasieve_covid
#SBATCH --partition=grete:shared
#SBATCH --cpus-per-task=16
#SBATCH --ntasks=1
#SBATCH --gpus=1
#SBATCH --time=08:00:00
#SBATCH --output=slurm_logs/%x-%j.out
#SBATCH --error=slurm_logs/%x-%j.err

set -euo pipefail

PROJ=/mnt/ceph-hdd/cold/nhr_ni_starter_26854
CODE=${PROJ}/bulk_deconvolution/proportion_decon_benchmark/methods_python
SCRIPT=${CODE}/run_rna_sieve.py

mkdir -p ${CODE}/slurm_logs

echo "Job started on: $(hostname)"
echo "Date: $(date)"
echo "CODE=${CODE}"
echo "SCRIPT=${SCRIPT}"

source /user/sergej.ruff01/u25889/envs/tape/bin/activate

which python
python --version

cd ${CODE}

python -u ${SCRIPT}

echo "Job finished on: $(date)"