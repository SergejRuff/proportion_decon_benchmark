#!/usr/bin/env bash
set -euo pipefail

export OVERWRITE="${OVERWRITE:-FALSE}"
PROJ=/mnt/ceph-hdd/cold/nhr_ni_starter_26854
CODE=${PROJ}/bulk_deconvolution/proportion_decon_benchmark/methods_r/omics_tweezer_r
SIF=${PROJ}/bulk_deconvolution/code/container/r-torch.sif

# Manual single-seed run. Use omics_100seed.sbatch for the ten-file/ten-seed array.
srun -p grete:shared,grete-h100:shared -G 1 -c 1 -t 1:00:00 \
  bash -c '
    set -euo pipefail
    module load cuda/12.6.2 apptainer
    CUDA_HOME=$(dirname "$(dirname "$(command -v nvcc)")")
    export APPTAINERENV_LD_LIBRARY_PATH="${CUDA_HOME}/lib64:${LD_LIBRARY_PATH:-}"
    apptainer exec --nv \
      --bind "$1:$1" \
      --bind "${CUDA_HOME}:${CUDA_HOME}" \
      --env OVERWRITE="${OVERWRITE}" \
      --env SLURM_ARRAY_TASK_ID="${SLURM_ARRAY_TASK_ID:-}" \
      --env OMP_NUM_THREADS=1 \
      --env MKL_NUM_THREADS=1 \
      --env OPENBLAS_NUM_THREADS=1 \
      --pwd "$2" \
      "$3" \
      Rscript run_cov_omicstweezer.R
  ' bash "${PROJ}" "${CODE}" "${SIF}"
