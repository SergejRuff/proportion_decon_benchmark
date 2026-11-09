BENCH_DATA=/mnt/ceph-hdd/cold/nhr_ni_starter_26854/bulk_deconvolution/data/data_derived/covid_immune_atlas/missing_rare_permutation_v2

declare -A DEFAULT_TASKS=([baseline]=2 [noise]=8 [missing]=10 [rare]=10 [shift]=36)

BENCHMARK=${1:-noise}
TASK_ID=${SLURM_ARRAY_TASK_ID:-0}

if [[ ${BENCHMARK} == all ]]; then
  offset=0
  for b in baseline noise missing rare shift; do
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

# A direct sbatch invocation may have more slots than an edited manifest.
# Exit cleanly for out-of-range tasks.
if [[ ${BENCHMARK} != all ]]; then
  manifest=${BENCH_DATA}/manifest_${BENCHMARK}.tsv
  if [[ ! -f ${manifest} ]]; then
    echo "manifest not found: ${manifest}; run prepare_data.sbatch first" >&2
    exit 1
  fi
  n=$(( $(wc -l < "${manifest}") - 1 ))
  if (( TASK_ID < 0 || TASK_ID >= n )); then
    echo "Task ${TASK_ID} is outside ${BENCHMARK} manifest; skipping."
    exit 0
  fi
fi
