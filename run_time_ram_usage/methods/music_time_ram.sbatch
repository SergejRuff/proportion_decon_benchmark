#!/usr/bin/env bash
#SBATCH --job-name=music_time_ram
#SBATCH --cpus-per-task=1
#SBATCH --mem=300G
#SBATCH --time=2-00:00:00
#SBATCH --array=0-9%10
#SBATCH --output=/mnt/ceph-hdd/cold/nhr_ni_starter_26854/bulk_deconvolution/proportion_decon_benchmark/run_time_ram_usage/output/music/slurm-%A_%a.out
#SBATCH --error=/mnt/ceph-hdd/cold/nhr_ni_starter_26854/bulk_deconvolution/proportion_decon_benchmark/run_time_ram_usage/output/music/slurm-%A_%a.err
set -euo pipefail
# Submit with:
#   sbatch music_time_ram.sbatch
BASE_DIR="/mnt/ceph-hdd/cold/nhr_ni_starter_26854/bulk_deconvolution"
BULK_DIR="${BASE_DIR}/data/data_derived/dengue/time_ram/test_time_ram"
R_SCRIPT="${BASE_DIR}/proportion_decon_benchmark/run_time_ram_usage/methods/music_time_ram.R"
OUTPUT_DIR="${BASE_DIR}/proportion_decon_benchmark/run_time_ram_usage/output/music"
# Change these only if the metadata fields have different names.
CELLTYPE_COLUMN="cell_type"
PATIENT_COLUMN="patient"
: "${SLURM_ARRAY_TASK_ID:?Submit with sbatch --array=0-N}"
mkdir -p "${OUTPUT_DIR}"
# Keep one CPU thread per array task.
export OMP_NUM_THREADS="${SLURM_CPUS_PER_TASK:-1}"
export OPENBLAS_NUM_THREADS="${SLURM_CPUS_PER_TASK:-1}"
export MKL_NUM_THREADS="${SLURM_CPUS_PER_TASK:-1}"
mapfile -t BULK_FILES < <(
  find "${BULK_DIR}" -maxdepth 1 -type f -name 'test_bulk_n*.rds' -print | sort -V
)
if (( ${#BULK_FILES[@]} == 0 )); then
  echo "No test bulk files found in ${BULK_DIR}" >&2
  exit 1
fi
if (( SLURM_ARRAY_TASK_ID >= ${#BULK_FILES[@]} )); then
  echo "Array index ${SLURM_ARRAY_TASK_ID} is out of range; found ${#BULK_FILES[@]} files" >&2
  exit 1
fi
BULK_FILE="${BULK_FILES[SLURM_ARRAY_TASK_ID]}"
BULK_NAME="$(basename "${BULK_FILE}" .rds)"
METRICS_FILE="${OUTPUT_DIR}/${BULK_NAME}_music_time_ram.txt"
{
  echo "bulk_file=${BULK_FILE}"
  echo "array_task_id=${SLURM_ARRAY_TASK_ID}"
  echo "slurm_job_id=${SLURM_JOB_ID}"
  echo "started_at=$(date --iso-8601=seconds)"
} > "${METRICS_FILE}"
echo "Running MuSiC for ${BULK_FILE}"
# GNU time reports elapsed wall time and peak resident RAM for the full R job.
set +e
/usr/bin/time \
  --append \
  --output="${METRICS_FILE}" \
  --format=$'elapsed_seconds=%e\npeak_rss_kb=%M\nexit_status=%x' \
  Rscript "${R_SCRIPT}" \
    "${BULK_FILE}" \
    "${CELLTYPE_COLUMN}" \
    "${PATIENT_COLUMN}"
R_STATUS=$?
set -e
echo "finished_at=$(date --iso-8601=seconds)" >> "${METRICS_FILE}"
echo "Metrics written to ${METRICS_FILE}"
exit "${R_STATUS}"