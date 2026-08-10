#!/bin/bash
#SBATCH --job-name=hpc_info
#SBATCH --partition=grete:shared
#SBATCH --gpus=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=16
#SBATCH --mem=180G
#SBATCH --time=00:10:00
#SBATCH --output=/mnt/ceph-hdd/cold/nhr_ni_starter_26854/bulk_deconvolution/output/hpc_info/hpc_info-%j.txt
#SBATCH --error=/mnt/ceph-hdd/cold/nhr_ni_starter_26854/bulk_deconvolution/output/hpc_info/hpc_info-%j.txt

set -uo pipefail

PROJ=/mnt/ceph-hdd/cold/nhr_ni_starter_26854
SIF=${PROJ}/bulk_deconvolution/code/container/deconv-gpu.sif

module load cuda apptainer

echo "============================================================"
echo "HPC SYSTEM INFORMATION"
echo "============================================================"
echo "Date: $(date)"
echo

echo "===== HOST ====="
hostname
echo

echo "===== OPERATING SYSTEM ====="
cat /etc/os-release
echo

echo "===== KERNEL ====="
uname -r
echo

echo "===== CPU ====="
lscpu | grep -E "Model name|Socket|Core|Thread|^CPU\(s\)"
echo

echo "===== MEMORY ====="
free -h
echo

echo "===== SLURM ALLOCATION ====="
echo "Job ID: ${SLURM_JOB_ID:-not set}"
echo "Job name: ${SLURM_JOB_NAME:-not set}"
echo "Partition: ${SLURM_JOB_PARTITION:-not set}"
echo "Node list: ${SLURM_JOB_NODELIST:-not set}"
echo "Tasks: ${SLURM_NTASKS:-not set}"
echo "CPUs per task: ${SLURM_CPUS_PER_TASK:-not set}"
echo "Memory per node: ${SLURM_MEM_PER_NODE:-not set} MB"
echo "CUDA_VISIBLE_DEVICES: ${CUDA_VISIBLE_DEVICES:-not set}"
echo

echo "===== SLURM JOB DETAILS ====="
scontrol show job "${SLURM_JOB_ID}"
echo

echo "===== SLURM NODE ====="
scontrol show node "$(hostname)"
echo

echo "===== GPU ====="
nvidia-smi --query-gpu=name,memory.total,driver_version \
    --format=csv,noheader
echo

echo "===== NVIDIA-SMI ====="
nvidia-smi
echo

echo "===== CUDA ON HOST ====="
nvcc --version 2>/dev/null || echo "nvcc not available"
echo

echo "============================================================"
echo "CONTAINER SOFTWARE INFORMATION"
echo "Container: ${SIF}"
echo "============================================================"

apptainer exec --nv \
    --bind "${PROJ}:${PROJ}" \
    "${SIF}" \
    bash <<'CONTAINER'

echo
echo "===== CONTAINER OPERATING SYSTEM ====="
cat /etc/os-release 2>/dev/null || echo "OS information not available"
echo

echo "===== PYTHON ====="
which python 2>/dev/null || true
python --version 2>&1 || echo "Python not available"
echo

echo "===== PYTHON PACKAGES ====="
python - <<'PY'
import importlib
import importlib.metadata as md

packages = [
    "torch",
    "tensorflow",
    "numpy",
    "scipy",
    "pandas",
    "scanpy",
    "anndata"
]

for pkg in packages:
    try:
        print(f"{pkg}: {md.version(pkg)}")
    except Exception:
        print(f"{pkg}: not installed")

print()

try:
    import torch
    print("===== PYTORCH / CUDA =====")
    print("PyTorch:", torch.__version__)
    print("CUDA compiled:", torch.version.cuda)
    print("CUDA available:", torch.cuda.is_available())

    if torch.cuda.is_available():
        print("GPU:", torch.cuda.get_device_name(0))
        props = torch.cuda.get_device_properties(0)
        print("GPU memory [GB]:", props.total_memory / 1024**3)
        print("CUDA device count:", torch.cuda.device_count())
except Exception as e:
    print("PyTorch information unavailable:", e)

print()

try:
    import tensorflow as tf
    print("===== TENSORFLOW / GPU =====")
    print("TensorFlow:", tf.__version__)
    gpus = tf.config.list_physical_devices("GPU")
    print("GPUs visible:", len(gpus))
    for gpu in gpus:
        print("GPU:", gpu)
except Exception as e:
    print("TensorFlow information unavailable:", e)
PY

echo
echo "===== CUDA INSIDE CONTAINER ====="
nvcc --version 2>/dev/null || echo "nvcc not available inside container"

echo
echo "===== NVIDIA-SMI INSIDE CONTAINER ====="
nvidia-smi --query-gpu=name,memory.total,driver_version \
    --format=csv,noheader 2>/dev/null || echo "nvidia-smi not available"

echo
echo "===== R ====="
if command -v R >/dev/null 2>&1; then
    R --version | head -n 1

    echo
    echo "===== R TORCH ====="
    R --vanilla --slave -e '
        if (requireNamespace("torch", quietly = TRUE)) {
            cat("R torch:", as.character(packageVersion("torch")), "\n")
            cat("CUDA available:", torch::cuda_is_available(), "\n")
        } else {
            cat("R torch: not installed\n")
        }
    '
else
    echo "R not available inside container"
fi

CONTAINER

echo
echo "============================================================"
echo "FINISHED"
echo "============================================================"
echo "Date: $(date)"