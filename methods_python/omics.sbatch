#!/bin/bash
#SBATCH --job-name=omics_cpu
#SBATCH --partition=CPU_PARTITION
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=16
#SBATCH --time=08:00:00
#SBATCH --output=slurm_logs/%x-%j.out
#SBATCH --error=slurm_logs/%x-%j.err

set -euo pipefail

CODE="/mnt/ceph-hdd/cold/nhr_ni_starter_26854/bulk_deconvolution/proportion_decon_benchmark/methods_python"
OMICS="/mnt/ceph-hdd/cold/nhr_ni_starter_26854/bulk_deconvolution/OmicsTweezer"
ENV="/user/sergej.ruff01/u25889/envs/OmicsTweezer"

unset PYTHONHOME
unset PYTHONPATH

source "${ENV}/bin/activate"

export PYTHONPATH="${OMICS}:${PYTHONPATH:-}"

export OMP_NUM_THREADS="${SLURM_CPUS_PER_TASK}"
export MKL_NUM_THREADS="${SLURM_CPUS_PER_TASK}"
export OPENBLAS_NUM_THREADS="${SLURM_CPUS_PER_TASK}"
export NUMEXPR_NUM_THREADS="${SLURM_CPUS_PER_TASK}"

cd "${CODE}"

echo "Node: $(hostname)"
echo "Python: $(which python)"
echo "CPUs: ${SLURM_CPUS_PER_TASK}"

python -u omics.py