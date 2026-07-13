CODE=/mnt/ceph-hdd/cold/nhr_ni_starter_26854/bulk_deconvolution/proportion_decon_benchmark/methods_python
SIF=/mnt/ceph-hdd/cold/nhr_ni_starter_26854/bulk_deconvolution/code/container/r-torch.sif   
PROJ=/mnt/ceph-hdd/cold/nhr_ni_starter_26854


srun -p grete:shared -G 1 -c 16 -t 8:00:00 \
  bash -c "module load cuda apptainer; \
           apptainer exec --nv \
             --bind $PROJ \
             --pwd $CODE \
             $SIF Rscript quasar_run.R"