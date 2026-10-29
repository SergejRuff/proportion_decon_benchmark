#!/bin/bash
#SBATCH --job-name=tape_realdata_noadapt
#SBATCH --partition=grete:shared,grete-h100:shared
#SBATCH --gpus=1
# One full A100 or H100 per task; keep the GPU request with these partitions.
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --time=01:00:00
#SBATCH --array=0-7
#SBATCH --output=/dev/null
#SBATCH --error=/dev/null
set -euo pipefail

# Set TRUE to replace existing results; also accepts OVERWRITE=TRUE sbatch ...
export OVERWRITE="${OVERWRITE:-FALSE}"

# Keep numerical-library threads within the CPU allocation.
export OMP_NUM_THREADS="${SLURM_CPUS_PER_TASK:-1}"
export MKL_NUM_THREADS="${SLURM_CPUS_PER_TASK:-1}"
export OPENBLAS_NUM_THREADS="${SLURM_CPUS_PER_TASK:-1}"
export NUMEXPR_NUM_THREADS="${SLURM_CPUS_PER_TASK:-1}"
PROJ=/mnt/ceph-hdd/cold/nhr_ni_starter_26854
CODE=${PROJ}/bulk_deconvolution/proportion_decon_benchmark/methods_python/run_meth_realbulk/dissect_tape_baseline
SIF=${PROJ}/bulk_deconvolution/code/container/deconv-gpu.sif
OUTPUT_ROOT=${PROJ}/bulk_deconvolution/output/tape_realdata_results
LOG_DIR=${OUTPUT_ROOT}/slurm_logs
mkdir -p "${OUTPUT_ROOT}" "${LOG_DIR}"
LOG_BASE=${SLURM_JOB_NAME}-${SLURM_ARRAY_JOB_ID}_${SLURM_ARRAY_TASK_ID}
exec > >(tee -a "${LOG_DIR}/${LOG_BASE}.out") \
     2> >(tee -a "${LOG_DIR}/${LOG_BASE}.err" >&2)
echo "Overwrite existing results: ${OVERWRITE}"
echo "Array job:  ${SLURM_ARRAY_JOB_ID}"
echo "Task ID:    ${SLURM_ARRAY_TASK_ID}"
echo "Node:       $(hostname)"
echo "Started:    $(date)"
echo "Code:       ${CODE}"
echo "Container:  ${SIF}"
echo "Output:     ${OUTPUT_ROOT}"
echo "CUDA:       ${CUDA_VISIBLE_DEVICES:-not set}"
module load cuda/12.6.2 apptainer
apptainer exec --nv \
    --bind "${PROJ}:${PROJ}" \
    --env OVERWRITE="${OVERWRITE}" \
    --env OMP_NUM_THREADS="${OMP_NUM_THREADS}" \
    --env MKL_NUM_THREADS="${MKL_NUM_THREADS}" \
    --env OPENBLAS_NUM_THREADS="${OPENBLAS_NUM_THREADS}" \
    --env NUMEXPR_NUM_THREADS="${NUMEXPR_NUM_THREADS}" \
    --env "SLURM_ARRAY_TASK_ID=${SLURM_ARRAY_TASK_ID}" \
    --pwd "${CODE}" \
    "${SIF}" \
    env -u BASH_ENV bash --noprofile --norc -s <<'CONTAINER_SCRIPT'
set -euo pipefail
echo "Inside container"
echo "Python: /opt/conda/envs/deconv/bin/python"
/opt/conda/envs/deconv/bin/python --version
/opt/conda/envs/deconv/bin/python - <<'PY_CHECK'
import torch
print("PyTorch:", torch.__version__)
print("CUDA available:", torch.cuda.is_available())
if torch.cuda.is_available():
    print("CUDA device:", torch.cuda.get_device_name(0))
PY_CHECK
/opt/conda/envs/deconv/bin/python -u tape_realbulk_no_adaptation.py
CONTAINER_SCRIPT
echo "Finished: $(date)"
