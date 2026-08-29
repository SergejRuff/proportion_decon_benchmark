#!/usr/bin/env python
"""
scaden_py_time_ram.py

Runtime / memory benchmark for the official Python Scaden, using the .h5ad
files written by convert_time_ram_to_h5ad.R. Predictions are discarded;
only timings and memory are written.

Two scaling experiments (task -> condition):

  tasks  0-9   TRAINING-SIZE : train size varies, test fixed at 1,000
  tasks 10-19  TEST-SIZE     : test size varies, train fixed at 10,000
  task  20     REFERENCE     : 10,000 train / 1,000 test

Three times are recorded per run:
  T_train      scaden.train.training()
  T_inference  scaden.predict.prediction()
  T_total      T_train + T_inference

scaden.process.processing(), the h5ad -> txt conversion and all file I/O are
run but NEVER counted: preprocessing time is excluded from all three figures.

Units: time in milliseconds, memory in MiB.

  python scaden_py_time_ram.py <task_id>
  python scaden_py_time_ram.py list
"""

import os
import shutil
import sys
import time
import warnings
from pathlib import Path

import numpy as np
import pandas as pd
import scipy.sparse as sp
import scanpy as sc

warnings.filterwarnings("ignore")

# =============================================================================
# Scaden entry points
# =============================================================================
from scaden.process import processing          # noqa: E402
from scaden.train import training              # noqa: E402
from scaden.predict import prediction          # noqa: E402

# =============================================================================
# Paths
# =============================================================================

PROJ = Path("/mnt/ceph-hdd/cold/nhr_ni_starter_26854/bulk_deconvolution")
H5AD = PROJ / "data/data_derived/dengue/time_ram/h5ad"

TRAIN_DIR = H5AD / "train_time_ram"
TEST_DIR = H5AD / "test_time_ram"
STD_TRAIN = H5AD / "standard" / "train_bulk_n10000_trainstandard.h5ad"
STD_TEST = H5AD / "standard" / "test_bulk_n1000_teststandard.h5ad"

OUT_DIR = PROJ / "proportion_decon_benchmark/run_time_ram_usage/output/scaden_python"
WORK_ROOT = Path(os.environ.get("TMPDIR", "/tmp")) / "scaden_py_time_ram"

OUT_DIR.mkdir(parents=True, exist_ok=True)

TRAIN_SIZES = [1000, 1668, 2783, 4642, 7743, 12915, 21544, 35938, 59948, 100000]
TEST_SIZES = [100, 278, 774, 2154, 5995, 16681, 46416, 129155, 359381, 1000000]
STD_TRAIN_N = 10000
STD_TEST_N = 1000

# =============================================================================
# Settings (Scaden defaults, overridable from the environment)
# =============================================================================

VAR_CUTOFF = float(os.environ.get("SCADEN_VAR_CUTOFF", 0.1))
BATCH_SIZE = int(os.environ.get("SCADEN_BATCH_SIZE", 128))
LEARNING_RATE = float(os.environ.get("SCADEN_LEARNING_RATE", 1e-4))
NUM_STEPS = int(os.environ.get("SCADEN_NUM_STEPS", 5000))
SEED = int(os.environ.get("SCADEN_SEED", 0))
TRAIN_DATASETS = ""

# Scaden trains for a FIXED number of steps, so training time does not depend
# on the training-set size. Setting SCADEN_EPOCHS derives the step count from
# the data instead (ceil(n_train / batch) * epochs), which makes the
# training-size experiment measure something.
EPOCHS = os.environ.get("SCADEN_EPOCHS", "")
EPOCHS = int(EPOCHS) if EPOCHS else None

KEEP_WORK = os.environ.get("SCADEN_KEEP_WORK", "0") != "0"

# =============================================================================
# Memory helpers (MiB)
# =============================================================================


def _status_mb(field):
    try:
        with open("/proc/self/status") as fh:
            for line in fh:
                if line.startswith(field + ":"):
                    return int(line.split()[1]) / 1024        # kB -> MiB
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
    try:
        import tensorflow as tf
        gpus = tf.config.list_physical_devices("GPU")
        if not gpus:
            return float("nan")
        return tf.config.experimental.get_memory_info("GPU:0")["peak"] / 1024 ** 2
    except Exception:
        return float("nan")


def gpu_reset():
    try:
        import tensorflow as tf
        if tf.config.list_physical_devices("GPU"):
            tf.config.experimental.reset_memory_stats("GPU:0")
    except Exception:
        pass


# =============================================================================
# Preparation (never timed)
# =============================================================================


def densify(x):
    return x.toarray() if sp.issparse(x) else np.asarray(x)


def infer_celltypes(adata):
    uns_ct = adata.uns.get("cell_types", None)
    if uns_ct is not None and len(list(uns_ct)) > 0:
        return list(uns_ct)
    numeric = adata.obs.select_dtypes(include=[np.number])
    if numeric.shape[1] == 0:
        raise SystemExit(
            f"\nThe training .h5ad has no cell-type proportion columns in .obs "
            f"and no uns['cell_types'].\nScaden is supervised and cannot be "
            f"trained without ground-truth fractions.\nRegenerate the training "
            f"pseudobulks keeping ground_truth_proportions, and convert them "
            f"with quasar_h5adexporter(..., fractions = <props>, "
            f"fractions_to = 'both')."
        )
    return list(numeric.columns)


def prepare_training_h5ad(train_path, out_path):
    """Add uns['cell_types'] and obs['ds'], as Scaden expects."""
    adata = sc.read_h5ad(train_path)
    adata.var_names_make_unique()
    celltypes = infer_celltypes(adata)

    frac = adata.obs[celltypes].to_numpy(dtype=float)
    row_sums = frac.sum(axis=1)
    if not np.allclose(row_sums, 1.0, atol=0.05):
        warnings.warn(
            f"training fractions do not all sum to ~1 "
            f"(min={row_sums.min():.3f}, max={row_sums.max():.3f})"
        )

    adata.uns["cell_types"] = list(celltypes)
    if "ds" not in adata.obs.columns:
        adata.obs["ds"] = "train_bulk"
    adata.write_h5ad(out_path)
    return list(celltypes), adata.n_obs, adata.n_vars


def h5ad_to_bulk_txt(test_path, out_txt):
    """Scaden's bulk format: tab separated, genes in rows, samples in columns."""
    adata = sc.read_h5ad(test_path)
    adata.var_names_make_unique()
    x = densify(adata.X).astype(np.float32)
    df = pd.DataFrame(
        x,
        index=adata.obs_names.astype(str),
        columns=adata.var_names.astype(str),
    ).T
    df.index.name = "gene"
    df.to_csv(out_txt, sep="\t")
    return adata.n_obs, adata.n_vars


# =============================================================================
# Task table
# =============================================================================


def build_jobs():
    jobs = []
    for n in TRAIN_SIZES:
        jobs.append(("training_size", n, STD_TEST_N))
    for n in TEST_SIZES:
        jobs.append(("test_size", STD_TRAIN_N, n))
    jobs.append(("reference", STD_TRAIN_N, STD_TEST_N))
    return jobs


def train_file_for(series, n):
    return TRAIN_DIR / f"train_bulk_n{n}.h5ad" if series == "training_size" else STD_TRAIN


def test_file_for(series, n):
    return TEST_DIR / f"test_bulk_n{n}.h5ad" if series == "test_size" else STD_TEST


# =============================================================================
# Main
# =============================================================================


def main():
    jobs = build_jobs()

    if len(sys.argv) > 1 and sys.argv[1].lower() == "list":
        for i, (series, tr, te) in enumerate(jobs):
            print(f"  task {i:2d}  {series:14s} train={tr:>7}  test={te:>7}")
        return

    if len(sys.argv) > 1:
        task = int(sys.argv[1])
    else:
        task = int(os.environ.get("SLURM_ARRAY_TASK_ID", -1))
    if not 0 <= task < len(jobs):
        raise SystemExit(f"task id {task} out of range (0-{len(jobs) - 1})")

    series, train_n, test_n = jobs[task]
    train_path = train_file_for(series, train_n)
    test_path = test_file_for(series, test_n)

    out_file = OUT_DIR / f"scaden_python_{series}_train{train_n:09d}_test{test_n:09d}.txt"
    work = WORK_ROOT / f"task{task}"
    if work.exists():
        shutil.rmtree(work, ignore_errors=True)
    work.mkdir(parents=True, exist_ok=True)

    print(f"series: {series}\ntrain:  {train_path}\ntest:   {test_path}\n"
          f"work:   {work}\nout:    {out_file}", flush=True)

    for p in (train_path, test_path):
        if not p.exists():
            raise SystemExit(f"{p} not found - run convert_time_ram_to_h5ad.R first")

    # ---- preparation (NOT timed) -------------------------------------------
    prep_start = time.perf_counter()

    scaden_train = work / "scaden_train.h5ad"
    celltypes, n_train_samples, n_train_genes = prepare_training_h5ad(
        train_path, scaden_train
    )
    print(f"cell types ({len(celltypes)}): {celltypes}", flush=True)

    bulk_txt = work / "bulk.txt"
    n_test_samples, n_test_genes = h5ad_to_bulk_txt(test_path, bulk_txt)
    print(f"bulk txt: {bulk_txt} | {n_test_samples} samples x {n_test_genes} genes",
          flush=True)

    processed = work / "processed.h5ad"
    model_dir = work / "model"
    model_dir.mkdir(parents=True, exist_ok=True)

    print("scaden process (not timed)", flush=True)
    processing(
        data_path=str(bulk_txt),
        training_data=str(scaden_train),
        processed_path=str(processed),
        var_cutoff=VAR_CUTOFF,
    )

    num_steps = NUM_STEPS
    if EPOCHS is not None:
        num_steps = int(np.ceil(n_train_samples / BATCH_SIZE)) * EPOCHS
        print(f"num_steps derived from {EPOCHS} epochs: {num_steps}", flush=True)

    prep_seconds = time.perf_counter() - prep_start

    rss_after_prep = current_rss_mb()
    peak_after_prep = peak_rss_mb()
    reset_ok = reset_peak_rss()
    gpu_reset()

    # ---- T_train ------------------------------------------------------------
    print("\n=== training ===", flush=True)
    status = "ok"
    t_train = float("nan")
    train_started = time.perf_counter()
    cpu_before = time.process_time()
    try:
        training(
            data_path=str(processed),
            train_datasets=TRAIN_DATASETS,
            model_dir=str(model_dir),
            batch_size=BATCH_SIZE,
            learning_rate=LEARNING_RATE,
            num_steps=num_steps,
            seed=SEED,
        )
        t_train = time.perf_counter() - train_started
    except Exception as exc:
        t_train = time.perf_counter() - train_started
        status = f"train error: {exc!r}"

    peak_train = peak_rss_mb()
    gpu_train = gpu_peak_mb()

    # ---- T_inference --------------------------------------------------------
    t_inference = float("nan")
    if status == "ok":
        print("\n=== inference ===", flush=True)
        pred_file = work / "predictions.txt"
        infer_started = time.perf_counter()
        try:
            prediction(
                model_dir=str(model_dir),
                data_path=str(bulk_txt),
                out_name=str(pred_file),
                seed=SEED,
            )
            t_inference = time.perf_counter() - infer_started
            status = f"ok ({n_test_samples} samples predicted)"
        except Exception as exc:
            t_inference = time.perf_counter() - infer_started
            status = f"predict error: {exc!r}"
        # predictions are not exported
        pred_file.unlink(missing_ok=True)

    cpu_seconds = time.process_time() - cpu_before
    t_total = t_train + (0.0 if np.isnan(t_inference) else t_inference)

    peak_total = np.nanmax([peak_after_prep, peak_rss_mb()])
    gpu_total = gpu_peak_mb()

    print("\nstatus:", status, flush=True)

    # ---- write measurements -------------------------------------------------
    lines = [
        "method: Scaden (Python)",
        f"status: {status}",
        "units: time in milliseconds, memory in MiB (1 MiB = 1024 KiB, as sacct reports)",
        "note: preprocessing (h5ad->txt, scaden process) is excluded from all reported times",
        f"series: {series}",
        f"train_file: {train_path.name}",
        f"test_file: {test_path.name}",
        f"n_train_samples: {n_train_samples}",
        f"n_test_samples: {n_test_samples}",
        f"n_train_genes: {n_train_genes}",
        f"n_test_genes: {n_test_genes}",
        f"n_celltypes: {len(celltypes)}",
        f"num_steps: {num_steps}",
        f"epochs_requested: {EPOCHS if EPOCHS is not None else 'NA (fixed num_steps)'}",
        f"batch_size: {BATCH_SIZE}",
        f"learning_rate: {LEARNING_RATE}",
        f"var_cutoff: {VAR_CUTOFF}",
        f"seed: {SEED}",
        "",
        f"t_train_ms: {t_train * 1000:.3f}",
        f"t_inference_ms: {t_inference * 1000:.3f}",
        f"t_total_ms: {t_total * 1000:.3f}",
        f"t_train_seconds: {t_train:.3f}",
        f"t_inference_seconds: {t_inference:.3f}",
        f"t_total_seconds: {t_total:.3f}",
        f"cpu_ms: {cpu_seconds * 1000:.3f}",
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
        f"finished_at: {time.strftime('%Y-%m-%d %H:%M:%S')}",
    ]

    out_file.write_text("\n".join(lines) + "\n")
    print("\n" + "\n".join(lines), flush=True)
    print(f"\nwrote {out_file}", flush=True)

    if not KEEP_WORK:
        shutil.rmtree(work, ignore_errors=True)
        print(f"removed scratch {work}", flush=True)


if __name__ == "__main__":
    main()