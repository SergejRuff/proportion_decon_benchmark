#!/bin/bash
#SBATCH --job-name=omics_cpu
#SBATCH --partition=grete:shared
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=16
#SBATCH --time=08:00:00
#SBATCH --output=/mnt/ceph-hdd/cold/nhr_ni_starter_26854/bulk_deconvolution/slurm_logs/%x-%j.out
#SBATCH --error=/mnt/ceph-hdd/cold/nhr_ni_starter_26854/bulk_deconvolution/slurm_logs/%x-%j.err

set -euo pipefail

CODE="/mnt/ceph-hdd/cold/nhr_ni_starter_26854/bulk_deconvolution/proportion_decon_benchmark/methods_python"
OMICS="/mnt/ceph-hdd/cold/nhr_ni_starter_26854/bulk_deconvolution/OmicsTweezer"
ENV="/user/sergej.ruff01/u25889/envs/OmicsTweezer"

echo "Job ID: ${SLURM_JOB_ID}"
echo "Node: $(hostname)"
echo "CPUs: ${SLURM_CPUS_PER_TASK}"

# Prevent another Python installation from overriding the environment
unset PYTHONHOME
unset PYTHONPATH

# Activate the uv-created virtual environment
source "${ENV}/bin/activate"

# Make modules from the OmicsTweezer repository importable while keeping
# methods_python as the working directory for code and relative data paths.
export PYTHONPATH="${OMICS}:${PYTHONPATH:-}"

# Limit CPU libraries to the CPUs assigned by Slurm
export OMP_NUM_THREADS="${SLURM_CPUS_PER_TASK}"
export MKL_NUM_THREADS="${SLURM_CPUS_PER_TASK}"
export OPENBLAS_NUM_THREADS="${SLURM_CPUS_PER_TASK}"
export NUMEXPR_NUM_THREADS="${SLURM_CPUS_PER_TASK}"

echo "Python: $(which python)"
python --version

cd "${CODE}"

echo "Starting omics.py at $(date)"
python -u omics.py
echo "Finished at $(date)"