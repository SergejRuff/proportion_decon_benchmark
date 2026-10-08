#!/bin/bash

set -euo pipefail

PROJ=/mnt/ceph-hdd/cold/nhr_ni_starter_26854
CODE=${PROJ}/bulk_deconvolution/proportion_decon_benchmark/methods_python/missing_rare_permutation_test
DATA=${PROJ}/bulk_deconvolution/data/data_derived/covid_immune_atlas/missing_rare_permutation

BENCHMARKS=${BENCHMARKS:-noise}
METHODS=${METHODS:-quasar bayesprism dissect mead music omicstweezer rnasieve scaden tape_overall tape_highres}
MAX_PARALLEL=${MAX_PARALLEL:-}

cd "${CODE}"

for benchmark in ${BENCHMARKS}; do
  manifest=${DATA}/manifest_${benchmark}.tsv
  if [[ ${benchmark} == noise ]]; then manifest=${DATA}/manifest_noise_decode.tsv; fi

  if [[ ! -f "${manifest}" ]]; then
    echo "manifest not found: ${manifest} (run prepare_data.sbatch first)" >&2
    exit 1
  fi

  n_tasks=$(( $(wc -l < "${manifest}") - 1 ))
  for method in ${METHODS}; do
    pending=$(python3 "${CODE}/pending_tasks.py" --manifest "${manifest}" \
      --output-root "${PROJ}/bulk_deconvolution/output/missing_rare_permutation" --method "${method}")
    if [[ -z ${pending} ]]; then
      echo "${method} / ${benchmark}: all results exist; skipping."
      continue
    fi
    array="${pending}${MAX_PARALLEL:+%${MAX_PARALLEL}}"
    echo "${method} / ${benchmark}: unfinished tasks out of ${n_tasks} (--array=${array})"
    sbatch --array="${array}" --job-name="${method}_${benchmark}" \
      "${CODE}/${method}.sbatch" "${benchmark}"
  done
done
