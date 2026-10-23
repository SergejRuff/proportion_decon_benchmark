#!/bin/bash
#SBATCH --job-name=dissect_10seeds
#SBATCH --partition=large96s
#SBATCH --ntasks=1
#SBATCH --time=48:00:00
#SBATCH --array=0-9
#SBATCH --cpus-per-task=16
#SBATCH --output=%x-%A_%a.out
#SBATCH --error=%x-%A_%a.err
# Optional:
##SBATCH --mem=64G
##SBATCH --mail-type=END,FAIL
##SBATCH --mail-user=sergej.ruff@tiho-hannover.de

set -euo pipefail

# ---------------------------------------------------------------------------
# Paths
# ---------------------------------------------------------------------------
PROJ=/mnt/ceph-hdd/cold/nhr_ni_starter_26854
CODE=${PROJ}/bulk_deconvolution/proportion_decon_benchmark/methods_r/dissect_r
VENV=/mnt/vast-nhr/home/sergej.ruff01/u25889/envs/dissect

OUTPUT_ROOT=${PROJ}/bulk_deconvolution/output/dissect_cov_10seeds
LOG_DIR=${OUTPUT_ROOT}/slurm_logs

mkdir -p "${OUTPUT_ROOT}" "${LOG_DIR}"

# Write stdout and stderr into the DISSECT output folder.
# LOG_BASE=${SLURM_JOB_NAME}-${SLURM_ARRAY_JOB_ID}_${SLURM_ARRAY_TASK_ID}
# exec > >(tee -a "${LOG_DIR}/${LOG_BASE}.out") \
#      2> >(tee -a "${LOG_DIR}/${LOG_BASE}.err" >&2)

# ---------------------------------------------------------------------------
# Activate DISSECT environment
# ---------------------------------------------------------------------------
source "${VENV}/bin/activate"

export CUDA_VISIBLE_DEVICES=-1
export TF_NUM_INTRAOP_THREADS="${SLURM_CPUS_PER_TASK}"
export TF_NUM_INTEROP_THREADS=1

# Restrict numerical libraries to the allocated CPU count.
export OMP_NUM_THREADS="${SLURM_CPUS_PER_TASK}"
export MKL_NUM_THREADS="${SLURM_CPUS_PER_TASK}"
export OPENBLAS_NUM_THREADS="${SLURM_CPUS_PER_TASK}"
export NUMEXPR_NUM_THREADS="${SLURM_CPUS_PER_TASK}"
export PYTHONUNBUFFERED=1

echo "Job:         ${SLURM_JOB_NAME} (${SLURM_JOB_ID})"
echo "Array task: ${SLURM_ARRAY_TASK_ID}"
echo "Node:        $(hostname)"
echo "CPUs:        ${SLURM_CPUS_PER_TASK}"
echo "Started:     $(date)"
echo "Code:        ${CODE}"
echo "Environment: ${VENV}"
echo "Output root: ${OUTPUT_ROOT}"
echo "Python:      $(which python)"
python --version
echo "-----------------------------------------------------------------------"

python -c "import tensorflow as tf; print('Visible GPUs:', tf.config.list_physical_devices('GPU'))"
# ---------------------------------------------------------------------------
# Run 10-seed DISSECT workflow on CPU
# ---------------------------------------------------------------------------
cd "${CODE}"

set +e
# srun python -u run_dissect_10seeds.py
srun stdbuf -oL -eL python -u run_dissect_10seeds.py
status=$?
set -e

echo "-----------------------------------------------------------------------"
echo "Finished:    $(date)"
echo "Exit code:   ${status}"

deactivate || true
exit "${status}"
