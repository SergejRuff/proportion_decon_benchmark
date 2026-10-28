#!/bin/bash
#SBATCH --job-name=omics_otsweep
#SBATCH --partition=grete:shared
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=16
#SBATCH --gpus=A100:1
#SBATCH --time=48:00:00
#SBATCH --array=0-14
# One task per OT weight; each task processes all eight real-bulk datasets.
#SBATCH --output=/dev/null
#SBATCH --error=/dev/null

set -euo pipefail

# Set TRUE to replace existing results; also accepts OVERWRITE=TRUE sbatch ...
export OVERWRITE="${OVERWRITE:-FALSE}"

PROJ=/mnt/ceph-hdd/cold/nhr_ni_starter_26854
CODE=${PROJ}/bulk_deconvolution/proportion_decon_benchmark/methods_python/run_meth_realbulk/omics_ot_influence
OMICS=${PROJ}/bulk_deconvolution/OmicsTweezer
SIF=${PROJ}/bulk_deconvolution/code/container/deconv-gpu.sif

OUTPUT_ROOT=${PROJ}/bulk_deconvolution/output/omics_realdata_otsweep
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
echo "OmicsTweezer: ${OMICS}"
echo "Container:  ${SIF}"
echo "Output:     ${OUTPUT_ROOT}"
echo "CUDA:       ${CUDA_VISIBLE_DEVICES:-not set}"

module load cuda/12.6.2 apptainer

apptainer exec --nv \
  --bind "${PROJ}:${PROJ}" \
  --env OVERWRITE="${OVERWRITE}" \
  --env SLURM_ARRAY_TASK_ID="${SLURM_ARRAY_TASK_ID}" \
  --env PYTHONPATH="${OMICS}" \
  --pwd "${CODE}" \
  "${SIF}" \
  env -u BASH_ENV bash --noprofile --norc -c '
        set -euo pipefail

        echo "Inside container"
        echo "Python: /opt/conda/envs/deconv/bin/python"
        /opt/conda/envs/deconv/bin/python --version
        echo "PYTHONPATH: ${PYTHONPATH:-not set}"

        /opt/conda/envs/deconv/bin/python - <<PY_CHECK
import torch
print("PyTorch:", torch.__version__)
print("CUDA available:", torch.cuda.is_available())
if torch.cuda.is_available():
    print("CUDA device:", torch.cuda.get_device_name(0))

import OmicsTweezer
print("OmicsTweezer:", OmicsTweezer.__file__)
PY_CHECK

        /opt/conda/envs/deconv/bin/python -u omics_otsweep.py "${SLURM_ARRAY_TASK_ID}"
    '

echo "Finished: $(date)"
