#!/bin/bash
#SBATCH --job-name=dissect_covid
#SBATCH --partition=large96s
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=16
#SBATCH --time=08:00:00
#SBATCH --array=0-9
#SBATCH --output=/dev/null
#SBATCH --error=/dev/null

set -uo pipefail

# Paths
CODE=/mnt/ceph-hdd/cold/nhr_ni_starter_26854/bulk_deconvolution/proportion_decon_benchmark/methods_python
PROJ=/mnt/ceph-hdd/cold/nhr_ni_starter_26854
SIF=${PROJ}/bulk_deconvolution/code/container/deconv-gpu.sif
# Patched DISSECT fork. Must be on PYTHONPATH: the upstream DISSECT baked into
# the container still has `from keras.layers.merge import ...` in
# dissect_expr.py, which fails under the container's Keras 3.
DISSECT_SRC=${PROJ}/bulk_deconvolution/DISSECT

# ---------------------------------------------------------------------------
# Automatically create Slurm log directory and redirect output
# ---------------------------------------------------------------------------
LOGDIR=${PROJ}/bulk_deconvolution/output/dissect_covid/slurm_logs

mkdir -p "${LOGDIR}" || exit 1

LOG_PREFIX="${LOGDIR}/${SLURM_JOB_NAME}-${SLURM_ARRAY_JOB_ID}_${SLURM_ARRAY_TASK_ID}"

exec 1>"${LOG_PREFIX}.out" 2>"${LOG_PREFIX}.err"

# ---------------------------------------------------------------------------
# Settings
# ---------------------------------------------------------------------------
export OVERWRITE="${OVERWRITE:-FALSE}"

module load apptainer

export CUDA_VISIBLE_DEVICES=""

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
echo "DISSECT src: ${DISSECT_SRC}"
echo "Device:      cpu"
echo "-----------------------------------------------------------------------"

if [ ! -f "${DISSECT_SRC}/dissect/__init__.py" ]; then
    echo "ERROR: ${DISSECT_SRC}/dissect/__init__.py not found." >&2
    exit 1
fi

# ---------------------------------------------------------------------------
# Run DISSECT 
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
    --env PYTHONPATH="${DISSECT_SRC}" \
    --pwd "${CODE}" \
    "${SIF}" \
    /opt/conda/envs/deconv/bin/python -u run_dissect.py "${SLURM_ARRAY_TASK_ID}"

status=$?

echo "-----------------------------------------------------------------------"
echo "Finished:    $(date)"
echo "Exit code:   ${status}"

exit "${status}"