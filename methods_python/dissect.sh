CODE=/mnt/ceph-hdd/cold/nhr_ni_starter_26854/bulk_deconvolution/proportion_decon_benchmark/methods_python
SIF=/mnt/ceph-hdd/cold/nhr_ni_starter_26854/bulk_deconvolution/code/container/deconv-gpu.sif
PROJ=/mnt/ceph-hdd/cold/nhr_ni_starter_26854

srun -p grete:shared -G 1 -c 16 -t 8:00:00 \
  bash -c "module load cuda; \
           apptainer exec --nv \
             --bind ${PROJ}:${PROJ} \
             ${SIF} \
             bash -lc 'cd ${CODE} && python -u run_dissect.py'"