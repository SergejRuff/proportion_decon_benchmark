#!/usr/bin/env bash
set -euo pipefail

export OVERWRITE="${OVERWRITE:-FALSE}"
CODE=/mnt/ceph-hdd/cold/nhr_ni_starter_26854/bulk_deconvolution/proportion_decon_benchmark/methods_python
SIF=/mnt/ceph-hdd/cold/nhr_ni_starter_26854/bulk_deconvolution/code/container/deconv-gpu.sif
PROJ=/mnt/ceph-hdd/cold/nhr_ni_starter_26854

srun -p grete:shared -G 1 -c 16 -t 8:00:00 \
  bash -c '
    set -euo pipefail
    module load cuda/12.6.2 apptainer
    apptainer exec --nv \
      --bind "$1:$1" \
      --env OVERWRITE="${OVERWRITE}" \
      --pwd "$2" \
      "$3" \
      /opt/conda/envs/deconv/bin/python -u "$4"
  ' bash "${PROJ}" "${CODE}" "${SIF}" run_dissect.py
