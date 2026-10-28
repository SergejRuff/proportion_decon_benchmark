#!/bin/bash
#SBATCH --job-name=dissect_covid
#SBATCH --partition=grete:shared
#SBATCH --gpus=A100:1
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=16
#SBATCH --time=24:00:00
#SBATCH --array=0-9
#SBATCH --output=slurm_logs/%x-%A_%a.out
#SBATCH --error=slurm_logs/%x-%A_%a.err
# Optional:
##SBATCH --mem=64G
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
# GPU container environment
# ---------------------------------------------------------------------------
module load cuda/12.6.2 apptainer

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
echo "GPU(s):      ${CUDA_VISIBLE_DEVICES:-none}"
echo "-----------------------------------------------------------------------"

# ---------------------------------------------------------------------------
# Run DISSECT with the GPU exposed inside the container
# ---------------------------------------------------------------------------
cd "${CODE}" || exit 1

apptainer exec --nv \
    --bind "${PROJ}:${PROJ}" \
    --env OVERWRITE="${OVERWRITE}" \
    --pwd "${CODE}" \
    "${SIF}" \
    /opt/conda/envs/deconv/bin/python -u run_dissect.py "${SLURM_ARRAY_TASK_ID}"
status=$?

echo "-----------------------------------------------------------------------"
echo "Finished:    $(date)"
echo "Exit code:   ${status}"

exit "${status}"
