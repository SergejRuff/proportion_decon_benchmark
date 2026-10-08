BENCH_DATA=/mnt/ceph-hdd/cold/nhr_ni_starter_26854/bulk_deconvolution/data/data_derived/covid_immune_atlas/missing_rare_permutation

declare -A DEFAULT_TASKS=([noise]=80 [missing]=100 [rare]=100)

BENCHMARK=${1:-noise}
TASK_ID=${SLURM_ARRAY_TASK_ID:-0}

if [[ ${BENCHMARK} == all ]]; then
  offset=0
  for b in noise missing rare; do
    manifest=${BENCH_DATA}/manifest_${b}.tsv
    if [[ ${b} == noise ]]; then manifest=${BENCH_DATA}/manifest_noise_decode.tsv; fi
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
# Reject legacy noise manifests and exit cleanly for out-of-range tasks.
if [[ ${BENCHMARK} != all ]]; then
  manifest=${BENCH_DATA}/manifest_${BENCHMARK}.tsv
  if [[ ${BENCHMARK} == noise ]]; then manifest=${BENCH_DATA}/manifest_noise_decode.tsv; fi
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
