

CODE=/mnt/ceph-hdd/cold/nhr_ni_starter_26854/bulk_deconvolution/proportion_decon_benchmark/methods_python
SIF=/mnt/ceph-hdd/cold/nhr_ni_starter_26854/bulk_deconvolution/code/container/deconv-gpu.sif  
PROJ=/mnt/ceph-hdd/cold/nhr_ni_starter_26854

# ---------- 1) PYTHON TAPE (venv, GPU) ----------
srun -p grete:shared -G 1 -c 16 -t 8:00:00 \
  bash -c "module load cuda; \
           source /user/sergej.ruff01/u25889/envs/tape/bin/activate; \
           cd $CODE; \
           python -u run_tape.py"

