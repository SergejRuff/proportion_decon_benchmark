#!/usr/bin/env python
"""
omicstweezer_time_ram.py

Runtime / memory benchmark for OmicsTweezer, using the .h5ad files written by
convert_time_ram_to_h5ad.R. Predictions are discarded; only timings and memory
are written.

Training and inference are timed apart by calling deconvolution.train() and
deconvolution.predict() directly.

  --phase both     train, then predict, and record all three times (default)
  --phase train    train and save the ensemble, record T_train
  --phase predict  load a saved ensemble and score, record T_inference

Two scaling experiments (task -> condition):
  tasks  0-9   TRAINING-SIZE : train size varies, test fixed at 1,000
  tasks 10-19  TEST-SIZE     : test size varies, train fixed at 10,000
  task  20     REFERENCE     : 10,000 train / 1,000 test

Gene intersection, MinMax scaling and ProcessInputData are run but never
counted towards any reported time.

Units: time in milliseconds, memory in MiB.
"""

import argparse
import os
import sys
import time
import warnings
from pathlib import Path

# OmicsTweezer.utils draws histograms inside ProcessInputData, so pin a
# non-interactive backend before anything imports pyplot.
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

import numpy as np
import pandas as pd
import scipy.sparse as sp
import scanpy as sc
import torch
from sklearn.preprocessing import MinMaxScaler

from OmicsTweezer import deconvolution

warnings.filterwarnings("ignore")

PROJ = Path("/mnt/ceph-hdd/cold/nhr_ni_starter_26854/bulk_deconvolution")
H5AD = PROJ / "data/data_derived/dengue/time_ram/h5ad"
TRAIN_DIR = H5AD / "train_time_ram"
TEST_DIR = H5AD / "test_time_ram"
STD_TRAIN = H5AD / "standard" / "train_bulk_n10000_trainstandard.h5ad"
STD_TEST = H5AD / "standard" / "test_bulk_n1000_teststandard.h5ad"

BASE = PROJ / "proportion_decon_benchmark/run_time_ram_usage"
OUT_DIR = BASE / "output/omicstweezer_python"
MODEL_ROOT = BASE / "models/omicstweezer_python"

OUT_DIR.mkdir(parents=True, exist_ok=True)
MODEL_ROOT.mkdir(parents=True, exist_ok=True)

TRAIN_SIZES = [1000, 1668, 2783, 4642, 7743, 12915, 21544, 35938, 59948, 100000]
TEST_SIZES = [100, 278, 774, 2154, 5995, 16681, 46416, 129155, 359381, 1000000]
STD_TRAIN_N = 10000
STD_TEST_N = 1000

SCALE = os.environ.get("OT_SCALE", "1") != "0"
OT_WEIGHT = float(os.environ.get("OT_WEIGHT", 1))
BATCH_SIZE = int(os.environ.get("OT_BATCH_SIZE", 128))
EPOCHS = int(os.environ.get("OT_EPOCHS", 30))
SEED = int(os.environ.get("OT_SEED", 42))
CELLTYPE_UNS_KEY = "cell_types"


# ---------------------------------------------------------------- memory ----

def _status_mb(field):
    try:
        with open("/proc/self/status") as fh:
            for line in fh:
                if line.startswith(field + ":"):
                    return int(line.split()[1]) / 1024          # kB -> MiB
    except OSError:
        pass
    return float("nan")


def peak_rss_mb():
    return _status_mb("VmHWM")


def current_rss_mb():
    return _status_mb("VmRSS")


def reset_peak_rss():
    try:
        with open("/proc/self/clear_refs", "w") as fh:
            fh.write("5")
        return True
    except OSError:
        return False


def gpu_peak_mb():
    if not torch.cuda.is_available():
        return float("nan")
    return torch.cuda.max_memory_allocated() / 1024 ** 2


def gpu_reset():
    if torch.cuda.is_available():
        torch.cuda.empty_cache()
        torch.cuda.reset_peak_memory_stats()


# ----------------------------------------------------------- preparation ----

def densify(x):
    return x.toarray() if sp.issparse(x) else np.asarray(x)


def get_celltypes(adata):
    uns_ct = adata.uns.get(CELLTYPE_UNS_KEY, None)
    if uns_ct is not None and len(list(uns_ct)) > 0:
        return list(uns_ct)
    numeric = adata.obs.select_dtypes(include=[np.number])
    if numeric.shape[1] == 0:
        raise SystemExit(
            "\nThe training .h5ad has no cell-type proportion columns in .obs "
            "and no uns['cell_types'].\nOmicsTweezer trains its predictor "
            "supervised and cannot run without ground-truth fractions."
        )
    return list(numeric.columns)


def prepare(train_path, test_path):
    """
    Intersect genes, scale, attach placeholder target obs and run
    ProcessInputData. Never counted towards any reported time.
    """
    train_adata = sc.read_h5ad(train_path)
    train_adata.var_names_make_unique()
    test_adata = sc.read_h5ad(test_path)
    test_adata.var_names_make_unique()

    test_genes = set(map(str, test_adata.var_names))
    common = [g for g in map(str, train_adata.var_names) if g in test_genes]
    if not common:
        raise SystemExit("No intersecting genes between train and test.")
    train_sub = train_adata[:, common].copy()
    test_sub = test_adata[:, common].copy()
    print("Intersected gene number:", len(common), flush=True)

    celltypes = get_celltypes(train_sub)
    train_sub.uns[CELLTYPE_UNS_KEY] = list(celltypes)
    train_sub.obs = train_sub.obs.loc[:, celltypes].copy()
    train_sub.obs = train_sub.obs.apply(pd.to_numeric).astype(np.float32)

    train_sub.X = densify(train_sub.X).astype(np.float32)
    test_sub.X = densify(test_sub.X).astype(np.float32)

    if SCALE:
        print("MinMax scaling source and target", flush=True)
        scaler = MinMaxScaler()
        train_sub.X = scaler.fit_transform(train_sub.X)
        test_sub.X = scaler.transform(test_sub.X)

    n_train_samples = int(train_sub.n_obs)
    n_test_samples = int(test_sub.n_obs)

    # OmicsTweezer expects cell-type columns in target obs.
    if test_sub.n_obs > train_sub.n_obs:
        raise SystemExit(
            f"The target has {test_sub.n_obs} samples but the training "
            f"pseudobulk only {train_sub.n_obs}. OmicsTweezer tiles the "
            f"training obs as placeholder target labels and cannot go past "
            f"that. Use a larger training pseudobulk for this condition."
        )
    placeholder = train_sub.obs.iloc[:test_sub.n_obs].copy()
    placeholder.index = test_sub.obs_names
    test_sub.obs = placeholder

    (
        train_x,
        train_y,
        test_x,
        genename,
        ct_out,
        samplename,
    ) = deconvolution.prepare_inputs(
        train_sub,
        test_sub,
        sep="\t",
        sparse=False,
        seed=SEED,
    )

    plt.close("all")            # ProcessInputData leaves figures open

    return {
        "train_x": train_x,
        "train_y": train_y,
        "test_x": test_x,
        "test_y": test_sub.obs,
        "celltypes": celltypes,
        "n_train_samples": n_train_samples,
        "n_test_samples": n_test_samples,
        "n_genes": train_x.shape[1],
    }


# ------------------------------------------------------------------ jobs ----

def build_jobs():
    jobs = [("training_size", n, STD_TEST_N) for n in TRAIN_SIZES]
    jobs += [("test_size", STD_TRAIN_N, n) for n in TEST_SIZES]
    jobs.append(("reference", STD_TRAIN_N, STD_TEST_N))
    return jobs


def train_file_for(series, n):
    return TRAIN_DIR / f"train_bulk_n{n}.h5ad" if series == "training_size" else STD_TRAIN


def test_file_for(series, n):
    return TEST_DIR / f"test_bulk_n{n}.h5ad" if series == "test_size" else STD_TEST


# ------------------------------------------------------------------ main ----

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("task", nargs="?", type=int, default=None)
    ap.add_argument("--phase", choices=["train", "predict", "both"], default="both")
    opts = ap.parse_args()

    jobs = build_jobs()

    if opts.task is not None and opts.task == -1:
        for i, (series, tr, te) in enumerate(jobs):
            print(f"  task {i:2d}  {series:14s} train={tr:>7}  test={te:>7}")
        return

    task = opts.task
    if task is None:
        task = int(os.environ.get("SLURM_ARRAY_TASK_ID", -2))
    if not 0 <= task < len(jobs):
        raise SystemExit(f"task id {task} out of range (0-{len(jobs) - 1})")

    series, train_n, test_n = jobs[task]
    train_path = train_file_for(series, train_n)
    test_path = test_file_for(series, test_n)

    condition = f"{series}_train{train_n:09d}_test{test_n:09d}"
    model_dir = MODEL_ROOT / condition
    target_cache = model_dir / "processed_target.npy"
    out_file = OUT_DIR / f"omicstweezer_{opts.phase}_{condition}.txt"

    print(f"phase:  {opts.phase}\nseries: {series}\ntrain:  {train_path}\n"
          f"test:   {test_path}\nmodels: {model_dir}\nout:    {out_file}",
          flush=True)

    # ---- preparation (never timed) -----------------------------------------
    prep_start = time.perf_counter()

    if opts.phase == "predict" and target_cache.exists():
        # the processed target was cached by the train phase, so the h5ad
        # files and ProcessInputData are not needed at all
        test_x = np.load(target_cache)
        data = {
            "test_x": test_x,
            "n_train_samples": -1,
            "n_test_samples": test_x.shape[0],
            "n_genes": test_x.shape[1],
            "celltypes": [],
        }
        print(f"loaded cached processed target {test_x.shape}", flush=True)
    else:
        for p in (train_path, test_path):
            if not p.exists():
                raise SystemExit(
                    f"{p} not found - run convert_time_ram_to_h5ad.R first"
                )
        data = prepare(train_path, test_path)

    prep_seconds = time.perf_counter() - prep_start

    rss_after_prep = current_rss_mb()
    peak_after_prep = peak_rss_mb()
    reset_ok = reset_peak_rss()
    gpu_reset()

    status = "ok"
    t_train = float("nan")
    t_inference = float("nan")
    peak_train = float("nan")
    gpu_train = float("nan")
    models = None

    # ---- T_train ------------------------------------------------------------
    if opts.phase in ("train", "both"):
        print("\n=== training ===", flush=True)
        deconvolution.set_seed(SEED)
        t0 = time.perf_counter()
        try:
            models = deconvolution.train(
                train_x=data["train_x"],
                train_y=data["train_y"],
                test_x=data["test_x"],
                test_y=data["test_y"],
                ot_weight=OT_WEIGHT,
                batch_size=BATCH_SIZE,
                epochs=EPOCHS,
                device=None,
                seed=SEED,
                model_dir=str(model_dir),
            )
            t_train = time.perf_counter() - t0
        except Exception as exc:
            t_train = time.perf_counter() - t0
            status = f"train error: {exc!r}"

        peak_train = peak_rss_mb()
        gpu_train = gpu_peak_mb()

        # cache the processed target so --phase predict needs nothing else
        if status == "ok":
            model_dir.mkdir(parents=True, exist_ok=True)
            np.save(target_cache, np.asarray(data["test_x"], dtype=np.float32))

    # ---- T_inference --------------------------------------------------------
    if opts.phase in ("predict", "both") and not status.startswith("train error"):
        print("\n=== inference ===", flush=True)
        gpu_reset()
        t1 = time.perf_counter()
        try:
            if models is not None:
                result = deconvolution.predict(models=models)
            else:
                result = deconvolution.predict(
                    model_dir=str(model_dir),
                    target_data=data["test_x"],
                    device=None,
                )
            t_inference = time.perf_counter() - t1
            status = f"ok ({result['average'].shape[0]} samples predicted)"
            del result                       # predictions are not exported
        except Exception as exc:
            t_inference = time.perf_counter() - t1
            status = f"predict error: {exc!r}"

    t_total = np.nansum([t_train, t_inference])

    peak_total = np.nanmax([peak_after_prep, peak_rss_mb()])
    gpu_total = gpu_peak_mb()

    print("\nstatus:", status, flush=True)

    # ---- write measurements -------------------------------------------------
    lines = [
        "method: OmicsTweezer (Python)",
        f"status: {status}",
        f"phase: {opts.phase}",
        "units: time in milliseconds, memory in MiB (1 MiB = 1024 KiB, as sacct reports)",
        "note: gene intersection, scaling and ProcessInputData are excluded "
        "from all reported times",
        "note: train() consumes the target for domain adaptation, so t_train "
        "varies with test size as well as train size",
        f"series: {series}",
        f"train_file: {train_path.name}",
        f"test_file: {test_path.name}",
        f"model_dir: {model_dir}",
        f"n_train_samples: {data['n_train_samples']}",
        f"n_test_samples: {data['n_test_samples']}",
        f"n_genes: {data['n_genes']}",
        f"n_celltypes: {len(data['celltypes'])}",
        f"epochs: {EPOCHS}",
        f"batch_size: {BATCH_SIZE}",
        f"ot_weight: {OT_WEIGHT}",
        f"minmax_scaled: {SCALE}",
        f"seed: {SEED}",
        f"cuda_available: {torch.cuda.is_available()}",
        "",
        f"t_train_ms: {t_train * 1000:.3f}",
        f"t_inference_ms: {t_inference * 1000:.3f}",
        f"t_total_ms: {t_total * 1000:.3f}",
        f"t_train_seconds: {t_train:.3f}",
        f"t_inference_seconds: {t_inference:.3f}",
        f"t_total_seconds: {t_total:.3f}",
        f"preprocessing_seconds_not_counted: {prep_seconds:.3f}",
        "",
        f"rss_after_preprocessing_mb: {rss_after_prep:.1f}",
        f"peak_rss_after_preprocessing_mb: {peak_after_prep:.1f}",
        f"peak_rss_train_mb: {peak_train:.1f}",
        f"peak_rss_total_mb: {peak_total:.1f}",
        f"gpu_peak_train_mb: {gpu_train:.1f}",
        f"gpu_peak_total_mb: {gpu_total:.1f}",
        f"peak_reset_supported: {reset_ok}",
        "",
        f"host: {os.uname().nodename}",
        f"slurm_job: {os.environ.get('SLURM_ARRAY_JOB_ID', 'local')}",
        f"slurm_task: {os.environ.get('SLURM_ARRAY_TASK_ID', 'NA')}",
        f"cpus: {os.environ.get('SLURM_CPUS_PER_TASK', 'NA')}",
        f"python_version: {sys.version.split()[0]}",
        f"torch_version: {torch.__version__}",
        f"finished_at: {time.strftime('%Y-%m-%d %H:%M:%S')}",
    ]

    out_file.write_text("\n".join(lines) + "\n")
    print("\n" + "\n".join(lines), flush=True)
    print(f"\nwrote {out_file}", flush=True)


if __name__ == "__main__":
    main()