#!/usr/bin/env python
"""
tape_highres_time_ram.py

Runtime / memory benchmark for the Python TAPE implementation, adaptive
mode = "high-resolution", using the .h5ad files written by convert_time_ram_to_h5ad.R.
Predictions are discarded; only timings and memory are written.

Training and inference are timed apart by calling TAPE's train_model() and
predict() directly. No change to TAPE was needed: they are already separate
functions.

Two scaling experiments (task -> condition):
  tasks  0-9   TRAINING-SIZE : train size varies, test fixed at 1,000
  tasks 10-19  TEST-SIZE     : test size varies, train fixed at 10,000
  task  20     REFERENCE     : 10,000 train / 1,000 test

Gene intersection, variance filtering, log1p and scaling are run but never
counted towards any reported time.

NOTE ON THE TEST-SIZE SERIES
TAPE's adaptive stage refines the model against the target and lives inside
predict(), so the target-dependent adaptation is re-run for every test size and
is counted as inference, not training.

Units: time in milliseconds, memory in MiB.

  python tape_highres_time_ram.py <task_id>
  python tape_highres_time_ram.py --list
"""

import argparse
import os
import sys
import time
import warnings
from pathlib import Path

# TAPE's train_model() calls showloss(), which draws with pyplot. Pin a
# non-interactive backend before anything imports it.
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

import numpy as np
import pandas as pd
import scipy.sparse as sp
import anndata
import scanpy as sc
import torch
from sklearn.preprocessing import MinMaxScaler, StandardScaler

try:
    from TAPE.train import train_model, predict
except ImportError:
    try:
        from TAPE import train_model, predict
    except ImportError as exc:
        raise SystemExit(
            "Could not import TAPE's train_model / predict.\n"
            "Set PYTHONPATH to the TAPE checkout, or adjust the import.\n"
            f"Last error: {exc!r}"
        )

warnings.filterwarnings("ignore")

ADAPTIVE_MODE = "high-resolution"

PROJ = Path("/mnt/ceph-hdd/cold/nhr_ni_starter_26854/bulk_deconvolution")
H5AD = PROJ / "data/data_derived/dengue/time_ram/h5ad"
TRAIN_DIR = H5AD / "train_time_ram"
TEST_DIR = H5AD / "test_time_ram"
STD_TRAIN = H5AD / "standard" / "train_bulk_n10000_trainstandard.h5ad"
STD_TEST = H5AD / "standard" / "test_bulk_n1000_teststandard.h5ad"

BASE = PROJ / "proportion_decon_benchmark/run_time_ram_usage"
OUT_DIR = BASE / "output/tape_highres"
WORK_ROOT = Path(os.environ.get("TMPDIR", "/tmp")) / "tape_highres_time_ram"

OUT_DIR.mkdir(parents=True, exist_ok=True)

TRAIN_SIZES = [1000, 1668, 2783, 4642, 7743, 12915, 21544, 35938, 59948, 100000]
TEST_SIZES = [100, 278, 774, 2154, 5995, 16681, 46416, 129155, 359381, 1000000]
STD_TRAIN_N = 10000
STD_TEST_N = 1000

VARIANCE_THRESHOLD = float(os.environ.get("TAPE_VARIANCE_THRESHOLD", 0.98))
SCALER = os.environ.get("TAPE_SCALER", "mms")
BATCH_SIZE = int(os.environ.get("TAPE_BATCH_SIZE", 128))
EPOCHS = int(os.environ.get("TAPE_EPOCHS", 128))
SEED = int(os.environ.get("TAPE_SEED", 1))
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


def adata_to_df(adata):
    df = pd.DataFrame(
        densify(adata.X),
        index=adata.obs_names.astype(str),
        columns=adata.var_names.astype(str),
    )
    return df.loc[:, ~df.columns.duplicated(keep="first")]


def get_train_proportions(train_adata):
    uns_ct = train_adata.uns.get(CELLTYPE_UNS_KEY, None)
    if uns_ct is not None and len(list(uns_ct)) > 0:
        y = train_adata.obs.loc[:, list(uns_ct)].copy()
    else:
        y = train_adata.obs.select_dtypes(include=[np.number]).copy()
    if y.shape[1] == 0:
        raise SystemExit(
            "\nThe training .h5ad has no cell-type proportion columns in .obs "
            "and no uns['cell_types'].\nTAPE trains its encoder supervised and "
            "cannot run without ground-truth fractions."
        )
    y.index = train_adata.obs_names.astype(str)
    return y.apply(pd.to_numeric)


def prepare(train_path, test_path):
    """Variance filter, intersect, log1p and scale. Never timed."""
    train_adata = sc.read_h5ad(train_path)
    train_adata.var_names_make_unique()
    test_adata = sc.read_h5ad(test_path)
    test_adata.var_names_make_unique()

    train_x = adata_to_df(train_adata)
    train_y = get_train_proportions(train_adata)
    train_y = train_y.loc[train_x.index, :]

    test_x = adata_to_df(test_adata)

    print("Cutting variance", flush=True)
    train_var = train_x.var(axis=0)
    test_var = test_x.var(axis=0)

    train_idx = min(int(train_x.shape[1] * VARIANCE_THRESHOLD), len(train_var) - 1)
    test_idx = min(int(test_x.shape[1] * VARIANCE_THRESHOLD), len(test_var) - 1)

    train_cutoff = train_var.sort_values(ascending=False).iloc[train_idx]
    test_cutoff = test_var.sort_values(ascending=False).iloc[test_idx]

    train_x = train_x.loc[:, train_var > train_cutoff]
    test_x = test_x.loc[:, test_var > test_cutoff]

    genes = train_x.columns.intersection(test_x.columns)
    if len(genes) == 0:
        raise SystemExit("No intersecting genes between train and test.")
    train_x = train_x.loc[:, genes]
    test_x = test_x.loc[:, genes]
    print("Intersected gene number:", len(genes), flush=True)

    celltypes = list(train_y.columns)
    samplenames = list(test_x.index)

    train_x = np.log1p(train_x)
    test_x = np.log1p(test_x)

    if SCALER == "mms":
        scaler = MinMaxScaler()
    elif SCALER == "ss":
        scaler = StandardScaler()
    else:
        raise SystemExit("TAPE_SCALER must be 'mms' or 'ss'")

    train_x_scaled = scaler.fit_transform(train_x.T).T
    test_x_scaled = scaler.fit_transform(test_x.T).T

    return {
        "train_x": train_x_scaled.astype(np.float32),
        "train_y": train_y.values.astype(np.float32),
        "test_x": test_x_scaled.astype(np.float32),
        "genes": list(genes),
        "celltypes": celltypes,
        "samplenames": samplenames,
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
    ap.add_argument("--list", action="store_true")
    opts = ap.parse_args()

    jobs = build_jobs()

    if opts.list:
        for i, (series, tr, te) in enumerate(jobs):
            print(f"  task {i:2d}  {series:14s} train={tr:>7}  test={te:>7}")
        return

    task = opts.task
    if task is None:
        task = int(os.environ.get("SLURM_ARRAY_TASK_ID", -1))
    if not 0 <= task < len(jobs):
        raise SystemExit(f"task id {task} out of range (0-{len(jobs) - 1})")

    series, train_n, test_n = jobs[task]
    train_path = train_file_for(series, train_n)
    test_path = test_file_for(series, test_n)

    condition = f"{series}_train{train_n:09d}_test{test_n:09d}"
    out_file = OUT_DIR / f"tape_highres_{condition}.txt"

    work = WORK_ROOT / condition
    work.mkdir(parents=True, exist_ok=True)

    print(f"mode:   {ADAPTIVE_MODE}\nseries: {series}\ntrain:  {train_path}\n"
          f"test:   {test_path}\nwork:   {work}\nout:    {out_file}", flush=True)

    for p in (train_path, test_path):
        if not p.exists():
            raise SystemExit(f"{p} not found - run convert_time_ram_to_h5ad.R first")

    # TAPE's predict() writes model.pth into the working directory
    os.chdir(work)

    # ---- preparation (never timed) -----------------------------------------
    prep_start = time.perf_counter()
    data = prepare(train_path, test_path)
    plt.close("all")
    prep_seconds = time.perf_counter() - prep_start

    print(f"train {data['train_x'].shape} | test {data['test_x'].shape} | "
          f"{len(data['celltypes'])} cell types", flush=True)

    rss_after_prep = current_rss_mb()
    peak_after_prep = peak_rss_mb()
    reset_ok = reset_peak_rss()
    gpu_reset()

    status = "ok"
    t_train = float("nan")
    t_inference = float("nan")
    peak_train = float("nan")
    gpu_train = float("nan")
    model = None

    # ---- T_train ------------------------------------------------------------
    print("\n=== training ===", flush=True)
    t0 = time.perf_counter()
    try:
        model = train_model(
            data["train_x"],
            data["train_y"],
            batch_size=BATCH_SIZE,
            epochs=EPOCHS,
        )
        t_train = time.perf_counter() - t0
    except Exception as exc:
        t_train = time.perf_counter() - t0
        status = f"train error: {exc!r}"

    plt.close("all")
    peak_train = peak_rss_mb()
    gpu_train = gpu_peak_mb()

    # ---- T_inference (includes the adaptive stage) --------------------------
    if model is not None:
        print(f"\n=== inference (adaptive = {ADAPTIVE_MODE}) ===", flush=True)
        gpu_reset()
        t1 = time.perf_counter()
        try:
            result = predict(
                test_x=data["test_x"],
                genename=data["genes"],
                celltypes=data["celltypes"],
                samplename=data["samplenames"],
                model=model,
                adaptive=True,
                mode=ADAPTIVE_MODE,
            )
            t_inference = time.perf_counter() - t1
            pred = result[1] if isinstance(result, tuple) else result
            status = f"ok ({np.asarray(pred).shape[0]} samples predicted)"
            del result, pred                 # predictions are not exported
        except Exception as exc:
            t_inference = time.perf_counter() - t1
            status = f"predict error: {exc!r}"

    t_total = np.nansum([t_train, t_inference])

    peak_total = np.nanmax([peak_after_prep, peak_rss_mb()])
    gpu_total = gpu_peak_mb()

    print("\nstatus:", status, flush=True)

    # ---- write measurements -------------------------------------------------
    lines = [
        f"method: TAPE (Python) | adaptive mode = {ADAPTIVE_MODE}",
        f"status: {status}",
        "units: time in milliseconds, memory in MiB (1 MiB = 1024 KiB, as sacct reports)",
        "note: variance filtering, intersection, log1p and scaling are excluded "
        "from all reported times",
        "note: the adaptive stage runs inside predict(), so target-dependent "
        "adaptation is counted as inference",
        f"adaptive_mode: {ADAPTIVE_MODE}",
        f"series: {series}",
        f"train_file: {train_path.name}",
        f"test_file: {test_path.name}",
        f"n_train_samples: {data['train_x'].shape[0]}",
        f"n_test_samples: {data['test_x'].shape[0]}",
        f"n_genes: {data['train_x'].shape[1]}",
        f"n_celltypes: {len(data['celltypes'])}",
        f"epochs: {EPOCHS}",
        f"batch_size: {BATCH_SIZE}",
        f"variance_threshold: {VARIANCE_THRESHOLD}",
        f"scaler: {SCALER}",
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