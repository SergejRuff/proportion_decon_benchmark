#!/usr/bin/env bash
set -euo pipefail

export OVERWRITE="${OVERWRITE:-FALSE}"
CODE=/mnt/ceph-hdd/cold/nhr_ni_starter_26854/bulk_deconvolution/proportion_decon_benchmark/methods_python
SIF=/mnt/ceph-hdd/cold/nhr_ni_starter_26854/bulk_deconvolution/code/container/deconv-gpu.sif
PROJ=/mnt/ceph-hdd/cold/nhr_ni_starter_26854

# Manual run processes all ten files; the .sbatch array allows three hours per file.
srun -p large96s -c 16 -t 8:00:00 \
  bash -c '
    set -euo pipefail
    module load apptainer
    export CUDA_VISIBLE_DEVICES=""
    export OMP_NUM_THREADS="${SLURM_CPUS_PER_TASK:-16}"
    export MKL_NUM_THREADS="${OMP_NUM_THREADS}"
    export OPENBLAS_NUM_THREADS="${OMP_NUM_THREADS}"
    export NUMEXPR_NUM_THREADS="${OMP_NUM_THREADS}"
    apptainer exec \
      --bind "$1:$1" \
      --env OVERWRITE="${OVERWRITE}" \
      --env CUDA_VISIBLE_DEVICES="" \
      --env OMP_NUM_THREADS="${OMP_NUM_THREADS}" \
      --env MKL_NUM_THREADS="${MKL_NUM_THREADS}" \
      --env OPENBLAS_NUM_THREADS="${OPENBLAS_NUM_THREADS}" \
      --env NUMEXPR_NUM_THREADS="${NUMEXPR_NUM_THREADS}" \
      --env PYTHONPATH="$5" \
      --pwd "$2" \
      "$3" \
      /opt/conda/envs/deconv/bin/python -u "$4"
  ' bash "${PROJ}" "${CODE}" "${SIF}" run_dissect.py "${PROJ}/bulk_deconvolution/DISSECT"
