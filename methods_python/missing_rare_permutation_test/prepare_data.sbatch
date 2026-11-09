#!/bin/bash
#SBATCH --job-name=mrp_prepare
#SBATCH --partition=standard96s:shared,large96s
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=128G
#SBATCH --time=24:00:00
#SBATCH --output=/dev/null
#SBATCH --error=/dev/null

set -euo pipefail

STEPS=${*:-base missing rare shift}

PROJ=/mnt/ceph-hdd/cold/nhr_ni_starter_26854
CODE=${PROJ}/bulk_deconvolution/proportion_decon_benchmark/methods_python/missing_rare_permutation_test
SIF=${PROJ}/bulk_deconvolution/code/container/r-torch.sif
LOGDIR=${CODE}/slurm_logs/prepare

mkdir -p "${LOGDIR}"
exec > "${LOGDIR}/${SLURM_JOB_NAME}-${SLURM_JOB_ID}.log" 2>&1

trap 'rc=$?; echo "Finished:   $(date) (exit ${rc})"' EXIT

SCRIPTS=""
for step in ${STEPS}; do
  case "${step}" in
    base)    SCRIPTS="${SCRIPTS} 00_make_base_data.R" ;;
    missing) SCRIPTS="${SCRIPTS} 02_make_missing_celltype_refs.R" ;;
    rare)    SCRIPTS="${SCRIPTS} 03_make_rare_testsets.R" ;;
    shift)   SCRIPTS="${SCRIPTS} 04_make_shift_testsets.R" ;;
    *) echo "unknown step: ${step} (use base, missing, rare, shift; base must run first)" >&2; exit 1 ;;
  esac
done

module load apptainer

echo "Job:        ${SLURM_JOB_NAME} (${SLURM_JOB_ID})"
echo "Steps:      ${STEPS}"
echo "Scripts:   ${SCRIPTS}"
echo "Node:       $(hostname)"
echo "CPUs:       ${SLURM_CPUS_PER_TASK}"
echo "Memory:     ${SLURM_MEM_PER_NODE:-unset} MB"
echo "Started:    $(date)"
echo "Container:  ${SIF}"
echo "-------------------------------------------------------------------"

apptainer exec \
  --bind "${PROJ}:${PROJ}" \
  --pwd "${CODE}" \
  "${SIF}" \
  bash -lc "
    set -euo pipefail
    Rscript -e 'for (p in c(\"torch\", \"SeuratObject\", \"Matrix\", \"MCMCpack\", \"rhdf5\")) cat(p, \": \", tryCatch(as.character(packageVersion(p)), error = function(e) \"NOT INSTALLED\"), \"\n\", sep = \"\")'
    for script in ${SCRIPTS}; do
      echo
      echo \"=== \${script} (\$(date)) ===\"
      Rscript \"\${script}\"
    done
  "
