# srun -p grete:shared -G 1 -c 16 -t 4:00:00 \
#   bash -c 'module load cuda apptainer; \
#     apptainer exec --nv \
#       --bind /mnt/ceph-hdd/cold/nhr_ni_starter_26854:/mnt/ceph-hdd/cold/nhr_ni_starter_26854 \
#       --pwd /mnt/ceph-hdd/cold/nhr_ni_starter_26854/bulk_deconvolution/proportion_decon_benchmark/methods_python \
#       /mnt/ceph-hdd/cold/nhr_ni_starter_26854/bulk_deconvolution/code/container/r-torch.sif \
#       Rscript quasar_run.R'

PROJ=/mnt/ceph-hdd/cold/nhr_ni_starter_26854
CODE=${PROJ}/bulk_deconvolution/proportion_decon_benchmark/methods_python
SIF=${PROJ}/bulk_deconvolution/code/container/r-torch.sif

srun -p grete:shared -G 1 -c 16 -t 1:00:00 \
  bash -lc '
    module load cuda/12.6.2 apptainer

    CUDA_HOME=$(dirname "$(dirname "$(which nvcc)")")

    echo "CUDA_HOME=${CUDA_HOME}"
    echo "Host libnvrtc:"
    find "${CUDA_HOME}" -name "libnvrtc.so.12*" 2>/dev/null | head

    export APPTAINERENV_LD_LIBRARY_PATH="${CUDA_HOME}/lib64:${LD_LIBRARY_PATH:-}"

    apptainer exec --nv \
      --bind /mnt/ceph-hdd/cold/nhr_ni_starter_26854:/mnt/ceph-hdd/cold/nhr_ni_starter_26854 \
      --bind "${CUDA_HOME}:${CUDA_HOME}" \
      --pwd /mnt/ceph-hdd/cold/nhr_ni_starter_26854/bulk_deconvolution/proportion_decon_benchmark/methods_python \
      /mnt/ceph-hdd/cold/nhr_ni_starter_26854/bulk_deconvolution/code/container/r-torch.sif \
      bash -lc "
        echo Inside container
        echo LD_LIBRARY_PATH=\$LD_LIBRARY_PATH
        echo Container libnvrtc:
        find ${CUDA_HOME} -name \"libnvrtc.so.12*\" 2>/dev/null | head

        Rscript -e '\''library(torch); cat(\"CUDA available:\", cuda_is_available(), \"\n\"); x <- torch_tensor(c(1,2,3), device=\"cuda\"); print(x)'\''
        Rscript quasar_run.R
      "
  '