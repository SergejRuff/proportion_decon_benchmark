#!/bin/bash
#SBATCH --job-name=dissect_covid
#SBATCH --partition=large96s
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=16
#SBATCH --time=03:00:00
#SBATCH --array=0-9
#SBATCH --output=slurm_logs/%x-%A_%a.out
#SBATCH --error=slurm_logs/%x-%A_%a.err
# Optional:
##SBATCH --mail-type=END,FAIL
##SBATCH --mail-user=sergej.ruff@tiho-hannover.de

set -uo pipefail

# Set TRUE to replace existing results; also accepts OVERWRITE=TRUE sbatch ...
export OVERWRITE="${OVERWRITE:-FALSE}"

# ---------------------------------------------------------------------------
# Paths
# ---------------------------------------------------------------------------
CODE=/mnt/ceph-hdd/cold/nhr_ni_starter_26854/bulk_deconvolution/proportion_decon_benchmark/methods_python
PROJ=/mnt/ceph-hdd/cold/nhr_ni_starter_26854
SIF=${PROJ}/bulk_deconvolution/code/container/deconv-gpu.sif

# ---------------------------------------------------------------------------
# CPU container environment
# ---------------------------------------------------------------------------
module load apptainer

export CUDA_VISIBLE_DEVICES=""

# Restrict numerical libraries to the allocated CPU count
export OMP_NUM_THREADS="${SLURM_CPUS_PER_TASK}"
export MKL_NUM_THREADS="${SLURM_CPUS_PER_TASK}"
export OPENBLAS_NUM_THREADS="${SLURM_CPUS_PER_TASK}"
export NUMEXPR_NUM_THREADS="${SLURM_CPUS_PER_TASK}"

echo "Overwrite existing results: ${OVERWRITE}"
echo "Job:         ${SLURM_JOB_NAME} (${SLURM_JOB_ID})"
echo "Array task:  ${SLURM_ARRAY_TASK_ID}"
echo "Node:        $(hostname)"
echo "CPUs:        ${SLURM_CPUS_PER_TASK}"
echo "Started:     $(date)"
echo "Code:        ${CODE}"
echo "Container:   ${SIF}"
echo "Device:      cpu"
echo "-----------------------------------------------------------------------"

# ---------------------------------------------------------------------------
# Run DISSECT on CPU using the existing container environment
# ---------------------------------------------------------------------------
cd "${CODE}" || exit 1

apptainer exec \
    --bind "${PROJ}:${PROJ}" \
    --env OVERWRITE="${OVERWRITE}" \
    --env CUDA_VISIBLE_DEVICES="" \
    --env OMP_NUM_THREADS="${OMP_NUM_THREADS}" \
    --env MKL_NUM_THREADS="${MKL_NUM_THREADS}" \
    --env OPENBLAS_NUM_THREADS="${OPENBLAS_NUM_THREADS}" \
    --env NUMEXPR_NUM_THREADS="${NUMEXPR_NUM_THREADS}" \
    --pwd "${CODE}" \
    "${SIF}" \
    /opt/conda/envs/deconv/bin/python -u run_dissect.py "${SLURM_ARRAY_TASK_ID}"
status=$?

echo "-----------------------------------------------------------------------"
echo "Finished:    $(date)"
echo "Exit code:   ${status}"

exit "${status}"
