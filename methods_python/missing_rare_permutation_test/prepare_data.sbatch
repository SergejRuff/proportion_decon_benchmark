#!/bin/bash
#SBATCH --job-name=mrp_prepare
#SBATCH --partition=grete:shared
#SBATCH --gpus=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=16
#SBATCH --mem=250G
#SBATCH --time=48:00:00
#SBATCH --output=/dev/null
#SBATCH --error=/dev/null

set -euo pipefail

STEPS=${*:-base noise missing rare shift}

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
    noise)   SCRIPTS="${SCRIPTS} 01_make_noise_testsets.R" ;;
    missing) SCRIPTS="${SCRIPTS} 02_make_missing_celltype_refs.R" ;;
    rare)    SCRIPTS="${SCRIPTS} 03_make_rare_testsets.R" ;;
    shift)   SCRIPTS="${SCRIPTS} 04_make_shift_testsets.R" ;;
    *) echo "unknown step: ${step} (use base, noise, missing, rare, shift; base must run first)" >&2; exit 1 ;;
  esac
done

module load cuda/12.6.2 apptainer

CUDA_HOME=$(dirname "$(dirname "$(which nvcc)")")

export APPTAINERENV_LD_LIBRARY_PATH="${CUDA_HOME}/lib64:${LD_LIBRARY_PATH:-}"

echo "Job:        ${SLURM_JOB_NAME} (${SLURM_JOB_ID})"
echo "Steps:      ${STEPS}"
echo "Scripts:   ${SCRIPTS}"
echo "Node:       $(hostname)"
echo "CPUs:       ${SLURM_CPUS_PER_TASK}"
echo "Memory:     ${SLURM_MEM_PER_NODE:-unset} MB"
echo "Started:    $(date)"
echo "Container:  ${SIF}"
echo "CUDA_HOME:  ${CUDA_HOME}"
echo "-------------------------------------------------------------------"

apptainer exec --nv \
  --bind "${PROJ}:${PROJ}" \
  --bind "${CUDA_HOME}:${CUDA_HOME}" \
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
