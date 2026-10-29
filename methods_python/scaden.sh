#!/usr/bin/env bash
set -euo pipefail

export OVERWRITE="${OVERWRITE:-FALSE}"
CODE=/mnt/ceph-hdd/cold/nhr_ni_starter_26854/bulk_deconvolution/proportion_decon_benchmark/methods_python
SIF=/mnt/ceph-hdd/cold/nhr_ni_starter_26854/bulk_deconvolution/code/container/deconv-gpu.sif
PROJ=/mnt/ceph-hdd/cold/nhr_ni_starter_26854

# Manual run of all ten datasets; use the .sbatch launcher for one-hour array tasks.
srun -p grete:shared,grete-h100:shared -G 1 -c 1 -t 8:00:00 \
  bash -c '
    set -euo pipefail
    module load cuda/12.6.2 apptainer
    export OMP_NUM_THREADS="${SLURM_CPUS_PER_TASK:-1}"
    export MKL_NUM_THREADS="${SLURM_CPUS_PER_TASK:-1}"
    export OPENBLAS_NUM_THREADS="${SLURM_CPUS_PER_TASK:-1}"
    export NUMEXPR_NUM_THREADS="${SLURM_CPUS_PER_TASK:-1}"
    export TF_NUM_INTRAOP_THREADS="${SLURM_CPUS_PER_TASK:-1}"
    export TF_NUM_INTEROP_THREADS="${SLURM_CPUS_PER_TASK:-1}"
    apptainer exec --nv \
      --bind "$1:$1" \
      --env OVERWRITE="${OVERWRITE}" \
      --env OMP_NUM_THREADS="${OMP_NUM_THREADS}" \
      --env MKL_NUM_THREADS="${MKL_NUM_THREADS}" \
      --env OPENBLAS_NUM_THREADS="${OPENBLAS_NUM_THREADS}" \
      --env NUMEXPR_NUM_THREADS="${NUMEXPR_NUM_THREADS}" \
      --env TF_NUM_INTRAOP_THREADS="${TF_NUM_INTRAOP_THREADS}" \
      --env TF_NUM_INTEROP_THREADS="${TF_NUM_INTEROP_THREADS}" \
      --pwd "$2" \
      "$3" \
      /opt/conda/envs/deconv/bin/python -u "$4"
  ' bash "${PROJ}" "${CODE}" "${SIF}" run_scaden.py
