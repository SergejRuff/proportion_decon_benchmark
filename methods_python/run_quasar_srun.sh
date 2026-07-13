srun -p grete:shared -G 1 -c 16 -t 4:00:00 \
  bash -c 'module load cuda apptainer; \
    apptainer exec --nv \
      --bind /mnt/ceph-hdd/cold/nhr_ni_starter_26854:/mnt/ceph-hdd/cold/nhr_ni_starter_26854 \
      --pwd /mnt/ceph-hdd/cold/nhr_ni_starter_26854/bulk_deconvolution/proportion_decon_benchmark/methods_python \
      /mnt/ceph-hdd/cold/nhr_ni_starter_26854/bulk_deconvolution/code/container/r-torch.sif \
      Rscript quasar_run.R'