#!/bin/bash

set -euo pipefail

PROJ=/mnt/ceph-hdd/cold/nhr_ni_starter_26854
CODE=${PROJ}/bulk_deconvolution/proportion_decon_benchmark/methods_python/missing_rare_permutation_test
DATA=${PROJ}/bulk_deconvolution/data/data_derived/covid_immune_atlas/missing_rare_permutation

BENCHMARKS=${BENCHMARKS:-noise missing rare}
METHODS=${METHODS:-quasar bayesprism dissect mead music omicstweezer rnasieve scaden tape_overall tape_highres}
MAX_PARALLEL=${MAX_PARALLEL:-}

cd "${CODE}"

for benchmark in ${BENCHMARKS}; do
  manifest=${DATA}/manifest_${benchmark}.tsv

  if [[ ! -f "${manifest}" ]]; then
    echo "manifest not found: ${manifest} (run prepare_data.sbatch first)" >&2
    exit 1
  fi

  n_tasks=$(( $(wc -l < "${manifest}") - 1 ))
  array="0-$(( n_tasks - 1 ))${MAX_PARALLEL:+%${MAX_PARALLEL}}"

  for method in ${METHODS}; do
    echo "${method} / ${benchmark}: ${n_tasks} tasks (--array=${array})"
    sbatch --array="${array}" --job-name="${method}_${benchmark}" \
      "${CODE}/${method}.sbatch" "${benchmark}"
  done
done
