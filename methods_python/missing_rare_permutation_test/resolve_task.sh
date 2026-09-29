BENCH_DATA=/mnt/ceph-hdd/cold/nhr_ni_starter_26854/bulk_deconvolution/data/data_derived/covid_immune_atlas/missing_rare_permutation

declare -A DEFAULT_TASKS=([noise]=30 [missing]=100 [rare]=100)

BENCHMARK=${1:-all}
TASK_ID=${SLURM_ARRAY_TASK_ID:-0}

if [[ ${BENCHMARK} == all ]]; then
  offset=0
  for b in noise missing rare; do
    manifest=${BENCH_DATA}/manifest_${b}.tsv
    if [[ -f ${manifest} ]]; then
      n=$(( $(wc -l < "${manifest}") - 1 ))
    else
      n=${DEFAULT_TASKS[$b]}
    fi
    if (( TASK_ID < offset + n )); then
      BENCHMARK=${b}
      TASK_ID=$(( TASK_ID - offset ))
      break
    fi
    offset=$(( offset + n ))
  done
fi
