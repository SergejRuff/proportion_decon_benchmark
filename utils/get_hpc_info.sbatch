#!/bin/bash
#SBATCH --job-name=hpc_system_info
#SBATCH --partition=grete:shared
#SBATCH --gpus=1
#SBATCH --constraint=80gb
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=16
#SBATCH --mem=180G
#SBATCH --time=00:20:00
#SBATCH --output=/mnt/ceph-hdd/cold/nhr_ni_starter_26854/bulk_deconvolution/output/hpc_info/hpc_system_info-%j.txt
#SBATCH --error=/mnt/ceph-hdd/cold/nhr_ni_starter_26854/bulk_deconvolution/output/hpc_info/hpc_system_info-%j.err

set -uo pipefail

PROJ=/mnt/ceph-hdd/cold/nhr_ni_starter_26854

PY_SIF=${PROJ}/bulk_deconvolution/code/container/deconv-gpu.sif
R_SIF=${PROJ}/bulk_deconvolution/code/container/r-torch.sif

OUT=${PROJ}/bulk_deconvolution/output/hpc_info

mkdir -p "${OUT}"

module load cuda/12.6.2 apptainer

CUDA_HOME=$(dirname "$(dirname "$(which nvcc)")")

echo "======================================================================"
echo "HPC SYSTEM AND SOFTWARE INFORMATION"
echo "======================================================================"
echo
echo "Date: $(date)"
echo "SLURM job ID: ${SLURM_JOB_ID}"
echo

echo "######################################################################"
echo "# 1. COMPUTE NODE"
echo "######################################################################"
echo

echo "===== HOSTNAME ====="
hostname
hostname -f 2>/dev/null || true
echo

echo "===== OPERATING SYSTEM ====="
cat /etc/os-release
echo

echo "===== KERNEL ====="
uname -a
echo

echo "===== CPU ====="
lscpu
echo

echo "===== CPU SUMMARY ====="
lscpu | grep -E \
"Model name|Socket|Core|Thread|NUMA|^CPU\(s\)|CPU max MHz|CPU min MHz"
echo

echo "===== SYSTEM MEMORY ====="
free -h
echo

echo "===== /PROC/MEMINFO ====="
grep -E \
"MemTotal|MemFree|MemAvailable|SwapTotal|SwapFree" \
/proc/meminfo
echo

echo "===== SLURM VERSION ====="
srun --version
echo

echo "===== SLURM JOB ALLOCATION ====="
echo "Job ID:             ${SLURM_JOB_ID:-not set}"
echo "Job name:           ${SLURM_JOB_NAME:-not set}"
echo "Partition:          ${SLURM_JOB_PARTITION:-not set}"
echo "Node list:          ${SLURM_JOB_NODELIST:-not set}"
echo "Number of nodes:    ${SLURM_NNODES:-not set}"
echo "Number of tasks:    ${SLURM_NTASKS:-not set}"
echo "CPUs per task:      ${SLURM_CPUS_PER_TASK:-not set}"
echo "Memory per node:    ${SLURM_MEM_PER_NODE:-not set} MB"
echo "GPUs:               ${SLURM_GPUS:-not set}"
echo "GPUs on node:       ${SLURM_GPUS_ON_NODE:-not set}"
echo "CUDA_VISIBLE_DEVICES=${CUDA_VISIBLE_DEVICES:-not set}"
echo

echo "===== COMPLETE SLURM JOB DESCRIPTION ====="
scontrol show job "${SLURM_JOB_ID}"
echo

echo "===== CURRENT NODE DESCRIPTION ====="
scontrol show node "$(hostname)"
echo

echo "######################################################################"
echo "# 2. GRETE:SHARED PARTITION"
echo "######################################################################"
echo

echo "===== PARTITION CONFIGURATION ====="
scontrol show partition grete
echo

echo "===== GRETE NODE SUMMARY ====="
sinfo \
    --partition=grete \
    --Node \
    --format="%N %P %c %m %G %f %t"
echo

echo "===== GRETE NODE GPU CONFIGURATIONS ====="
sinfo \
    --partition=grete \
    --Node \
    --format="NODE=%N CPUS=%c MEMORY_MB=%m GRES=%G FEATURES=%f STATE=%t"
echo

echo "===== GPU TYPES AVAILABLE ACCORDING TO SLURM ====="
sinfo \
    --partition=grete \
    -o "%N | %G | %f"
echo

echo "######################################################################"
echo "# 3. GPU ASSIGNED TO THIS JOB"
echo "######################################################################"
echo

echo "===== NVIDIA-SMI SUMMARY ====="
nvidia-smi \
    --query-gpu=index,name,uuid,memory.total,driver_version,compute_cap \
    --format=csv
echo

echo "===== FULL NVIDIA-SMI ====="
nvidia-smi
echo

echo "===== GPU TOPOLOGY ====="
nvidia-smi topo -m 2>/dev/null || true
echo

echo "######################################################################"
echo "# 4. HOST SOFTWARE ENVIRONMENT"
echo "######################################################################"
echo

echo "===== LOADED MODULES ====="
module list 2>&1
echo

echo "===== CUDA MODULE ====="
module list 2>&1 | grep -i cuda || true
echo

echo "===== CUDA HOME ====="
echo "${CUDA_HOME}"
echo

echo "===== NVCC ====="
which nvcc || true
nvcc --version 2>/dev/null || echo "nvcc not available"
echo

echo "===== CUDA LIBRARIES ====="
find "${CUDA_HOME}" \
    -maxdepth 3 \
    \( -name "libcudart.so*" \
    -o -name "libnvrtc.so*" \
    -o -name "libcublas.so*" \
    -o -name "libcudnn.so*" \) \
    2>/dev/null | head -n 50
echo

echo "===== APPTAINER ====="
which apptainer
apptainer --version
echo

echo "===== GCC ====="
gcc --version 2>/dev/null | head -n 1 || true
echo

echo "===== G++ ====="
g++ --version 2>/dev/null | head -n 1 || true
echo


echo "######################################################################"
echo "# 5. PYTHON / DECONV-GPU CONTAINER"
echo "######################################################################"
echo

echo "Container:"
echo "${PY_SIF}"
echo

apptainer exec --nv \
    --bind "${PROJ}:${PROJ}" \
    --bind "${CUDA_HOME}:${CUDA_HOME}" \
    --env CUDA_HOME="${CUDA_HOME}" \
    --env LD_LIBRARY_PATH="${CUDA_HOME}/lib64:${LD_LIBRARY_PATH:-}" \
    "${PY_SIF}" \
    bash <<'PY_CONTAINER'

echo "======================================================================"
echo "DECONV-GPU.SIF"
echo "======================================================================"

echo
echo "===== CONTAINER OS ====="
cat /etc/os-release 2>/dev/null || true

echo
echo "===== KERNEL ====="
uname -a

echo
echo "===== PYTHON ====="
which python 2>/dev/null || true
python --version 2>&1 || true

echo
echo "===== PIP ====="
python -m pip --version 2>/dev/null || true

echo
echo "===== IMPORTANT PYTHON PACKAGE VERSIONS ====="

python - <<'PY'
import importlib.metadata as md

packages = [
    "numpy",
    "scipy",
    "pandas",
    "scikit-learn",
    "torch",
    "torchvision",
    "tensorflow",
    "keras",
    "scanpy",
    "anndata",
    "h5py",
    "matplotlib",
    "numba"
]

for package in packages:
    try:
        print(f"{package}: {md.version(package)}")
    except Exception:
        print(f"{package}: not installed")
PY

echo
echo "===== PYTORCH INFORMATION ====="

python - <<'PY'
try:
    import torch

    print("PyTorch version:", torch.__version__)
    print("CUDA compiled version:", torch.version.cuda)
    print("CUDA available:", torch.cuda.is_available())
    print("cuDNN version:", torch.backends.cudnn.version())
    print("GPU count:", torch.cuda.device_count())

    if torch.cuda.is_available():
        for i in range(torch.cuda.device_count()):
            p = torch.cuda.get_device_properties(i)

            print(f"GPU {i}: {torch.cuda.get_device_name(i)}")
            print(f"GPU {i} memory [GiB]: {p.total_memory / 1024**3:.2f}")
            print(f"GPU {i} compute capability: {p.major}.{p.minor}")

except Exception as e:
    print("PyTorch unavailable:", e)
PY

echo
echo "===== TENSORFLOW INFORMATION ====="

python - <<'PY'
try:
    import tensorflow as tf

    print("TensorFlow version:", tf.__version__)

    try:
        print("Build information:", tf.sysconfig.get_build_info())
    except Exception:
        pass

    gpus = tf.config.list_physical_devices("GPU")

    print("GPUs visible:", len(gpus))

    for gpu in gpus:
        print(gpu)

except Exception as e:
    print("TensorFlow unavailable:", e)
PY

echo
echo "===== NVIDIA-SMI INSIDE CONTAINER ====="

nvidia-smi \
    --query-gpu=name,memory.total,driver_version \
    --format=csv,noheader 2>/dev/null || true

echo
echo "===== NVCC INSIDE CONTAINER ====="

nvcc --version 2>/dev/null || \
echo "nvcc unavailable inside container"

echo
echo "===== R INSIDE PYTHON CONTAINER ====="

if command -v R >/dev/null 2>&1
then
    R --version | head -n 1
else
    echo "R not installed"
fi

PY_CONTAINER


echo
echo "######################################################################"
echo "# 6. R-TORCH CONTAINER"
echo "######################################################################"
echo

echo "Container:"
echo "${R_SIF}"
echo

export APPTAINERENV_LD_LIBRARY_PATH="${CUDA_HOME}/lib64:${LD_LIBRARY_PATH:-}"
export APPTAINERENV_CUDA_HOME="${CUDA_HOME}"

apptainer exec --nv \
    --bind "${PROJ}:${PROJ}" \
    --bind "${CUDA_HOME}:${CUDA_HOME}" \
    "${R_SIF}" \
    env CUDA_HOME="${CUDA_HOME}" \
    bash <<'R_CONTAINER'

echo "======================================================================"
echo "R-TORCH.SIF"
echo "======================================================================"

echo
echo "===== CONTAINER OS ====="
cat /etc/os-release 2>/dev/null || true

echo
echo "===== KERNEL ====="
uname -a

echo
echo "===== R ====="
which R 2>/dev/null || true
R --version | head -n 2

echo
echo "===== RSCRIPT ====="
which Rscript 2>/dev/null || true

echo
echo "===== R SESSION INFO ====="

Rscript --vanilla - <<'RS'
sessionInfo()
RS

echo
echo "===== IMPORTANT R PACKAGES ====="

Rscript --vanilla - <<'RS'

packages <- c(
    "torch",
    "coro",
    "Matrix",
    "dplyr",
    "data.table",
    "ggplot2",
    "Seurat",
    "SingleCellExperiment",
    "Biobase",
    "limma",
    "edgeR"
)

for (p in packages) {

    if (requireNamespace(p, quietly = TRUE)) {

        cat(
            p,
            ": ",
            as.character(packageVersion(p)),
            "\n",
            sep = ""
        )

    } else {

        cat(
            p,
            ": not installed\n",
            sep = ""
        )

    }
}
RS

echo
echo "===== R TORCH / CUDA ====="

Rscript --vanilla - <<'RS'

if (requireNamespace("torch", quietly = TRUE)) {

    library(torch)

    cat(
        "R torch version:",
        as.character(packageVersion("torch")),
        "\n"
    )

    cat(
        "CUDA available:",
        cuda_is_available(),
        "\n"
    )

    if (cuda_is_available()) {

        x <- torch_tensor(
            c(1, 2, 3),
            device = "cuda"
        )

        cat(
            "CUDA tensor device:",
            as.character(x$device),
            "\n"
        )

        print(x)
    }

} else {

    cat("R torch not installed\n")
}
RS

echo
echo "===== PYTHON INSIDE R CONTAINER ====="

if command -v python >/dev/null 2>&1
then
    which python
    python --version
else
    echo "Python not installed"
fi

echo
echo "===== NVIDIA-SMI INSIDE CONTAINER ====="

nvidia-smi \
    --query-gpu=name,memory.total,driver_version \
    --format=csv,noheader 2>/dev/null || true

echo
echo "===== NVCC INSIDE CONTAINER ====="

nvcc --version 2>/dev/null || \
echo "nvcc unavailable inside container"

R_CONTAINER


echo
echo "######################################################################"
echo "# 7. SUMMARY"
echo "######################################################################"
echo

echo "Host: $(hostname)"

echo -n "OS: "
grep '^PRETTY_NAME=' /etc/os-release

echo -n "CPU: "
lscpu | awk -F: '/Model name/{gsub(/^[ \t]+/,"",$2); print $2; exit}'

echo -n "Allocated CPUs: "
echo "${SLURM_CPUS_PER_TASK:-unknown}"

echo -n "Allocated memory: "
echo "${SLURM_MEM_PER_NODE:-unknown} MB"

echo "GPU:"
nvidia-smi \
    --query-gpu=name,memory.total,driver_version \
    --format=csv,noheader

echo -n "CUDA module: "
nvcc --version 2>/dev/null | grep release || true

echo -n "Apptainer: "
apptainer --version

echo
echo "Python container:"
echo "${PY_SIF}"

echo "R container:"
echo "${R_SIF}"

echo
echo "======================================================================"
echo "FINISHED"
echo "======================================================================"
echo "Finished: $(date)"