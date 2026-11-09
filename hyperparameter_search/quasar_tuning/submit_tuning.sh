#!/bin/bash
set -euo pipefail

cd "$(dirname "$0")"

A100_TASKS=${A100_TASKS:-108-587}
H100_TASKS=${H100_TASKS:-0-107}
CHAIN=${CHAIN:-FALSE}

A100_JOB=$(sbatch --parsable --array="${A100_TASKS}" \
  --partition=grete:shared --gpus=A100:1 hp_quasar_tuning.sbatch)
echo "A100 tuning (grete:shared, tasks ${A100_TASKS}):      job ${A100_JOB}"

H100_JOB=$(sbatch --parsable --array="${H100_TASKS}" \
  --partition=grete-h100:shared --gpus=H100:1 hp_quasar_tuning.sbatch)
echo "H100 tuning (grete-h100:shared, tasks ${H100_TASKS}): job ${H100_JOB}"

if [[ "${CHAIN}" == "TRUE" ]]; then
  COLLECT_JOB=$(sbatch --parsable --dependency=afterok:${A100_JOB}:${H100_JOB} hp_quasar_collect.sbatch)
  echo "Collect (starts after all tuning tasks succeeded):  job ${COLLECT_JOB}"
  TEST_JOB=$(sbatch --parsable --dependency=afterok:${COLLECT_JOB} hp_quasar_final_test.sbatch)
  echo "Final test (starts after collect succeeded):        job ${TEST_JOB}"
fi
