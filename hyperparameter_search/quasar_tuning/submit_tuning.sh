#!/bin/bash
set -euo pipefail

cd "$(dirname "$0")"

USE_H100=${USE_H100:-FALSE}
if [[ "${USE_H100}" == "TRUE" ]]; then
  A100_TASKS=${A100_TASKS:-10-49}
  H100_TASKS=${H100_TASKS:-0-9}
else
  A100_TASKS=${A100_TASKS:-0-49}
  H100_TASKS=""
fi
CHAIN=${CHAIN:-FALSE}

TUNING_JOBS=""

if [[ -n "${A100_TASKS}" ]]; then
  A100_JOB=$(sbatch --parsable --array="${A100_TASKS}" \
    --partition=grete:shared --gpus=A100:1 hp_quasar_tuning.sbatch)
  echo "A100 tuning (grete:shared, tasks ${A100_TASKS}):      job ${A100_JOB}"
  TUNING_JOBS="${TUNING_JOBS}:${A100_JOB}"
fi

if [[ -n "${H100_TASKS}" ]]; then
  H100_JOB=$(sbatch --parsable --array="${H100_TASKS}" \
    --partition=grete-h100:shared --gpus=H100:1 hp_quasar_tuning.sbatch)
  echo "H100 tuning (grete-h100:shared, tasks ${H100_TASKS}): job ${H100_JOB}"
  TUNING_JOBS="${TUNING_JOBS}:${H100_JOB}"
fi

if [[ -z "${TUNING_JOBS}" ]]; then
  echo "No tuning tasks given (A100_TASKS and H100_TASKS are empty)." >&2
  exit 1
fi

if [[ "${CHAIN}" == "TRUE" ]]; then
  COLLECT_JOB=$(sbatch --parsable --dependency=afterok${TUNING_JOBS} hp_quasar_collect.sbatch)
  echo "Collect (starts after all tuning tasks succeeded):  job ${COLLECT_JOB}"
  TEST_JOB=$(sbatch --parsable --dependency=afterok:${COLLECT_JOB} hp_quasar_final_test.sbatch)
  echo "Final test (starts after collect succeeded):        job ${TEST_JOB}"
fi
