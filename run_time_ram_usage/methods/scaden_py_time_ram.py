#!/usr/bin/env python
"""
scaden_py_time_ram.py

Runtime / memory benchmark for the official Python Scaden, using the .h5ad
files written by convert_time_ram_to_h5ad.R. Predictions are discarded;
only timings and memory are written.

Two scaling experiments on the HIV pseudobulks (train 100 ... 20,000, test 10 ... 5,000):

  TRAINING-SIZE : train size varies, test fixed at 1,000
  TEST-SIZE     : test size varies, train fixed at 5,000

Each of the 20 conditions is run 5 times with a different seed per repeat
(time_ram_config.py): tasks 0-19 are repeat 1, 20-39 repeat 2, ... 80-99
repeat 5. The 5,000 / 1,000 reference condition is part of both series.

Model-phase times are recorded alongside whole_run:
  T_train      scaden.train.training()
  T_inference  scaden.predict.prediction()
  T_total      T_train + T_inference

scaden.process.processing() and h5ad -> txt conversion are included in
whole_run and excluded from the three model-phase timings.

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

import time_ram_config as cfg                  # noqa: E402

# =============================================================================
# Paths
# =============================================================================

OUT_DIR = cfg.method_out_dir("scaden_python")
WORK_ROOT = Path(os.environ.get("TMPDIR", "/tmp")) / "scaden_py_time_ram"

# =============================================================================
# Settings (Scaden defaults, overridable from the environment)
# The seed is not a setting: it comes from the repeat (time_ram_config.py).
# =============================================================================

VAR_CUTOFF = float(os.environ.get("SCADEN_VAR_CUTOFF", 0.1))
BATCH_SIZE = int(os.environ.get("SCADEN_BATCH_SIZE", 128))
LEARNING_RATE = float(os.environ.get("SCADEN_LEARNING_RATE", 1e-4))
NUM_STEPS = int(os.environ.get("SCADEN_NUM_STEPS", 5000))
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
# Preparation (included in whole_run)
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
# Main
# =============================================================================


def main():
    jobs = cfg.expand_repeats(cfg.dl_conditions())

    if len(sys.argv) > 1 and sys.argv[1].lower() == "list":
        cfg.print_jobs(jobs)
        return

    task, (series, train_n, test_n, rep, seed) = cfg.resolve_task(
        int(sys.argv[1]) if len(sys.argv) > 1 else None, jobs
    )
    train_path = cfg.train_file_for(series, train_n)
    test_path = cfg.test_file_for(series, test_n)

    condition = cfg.condition_tag(series, train_n, test_n, rep)
    out_file = OUT_DIR / f"scaden_python_{condition}.txt"
    if cfg.result_done(out_file):
        return

    # Whole-run measurement includes loading and preprocessing.
    monitor = cfg.MemoryMonitor(out_file)
    work = WORK_ROOT / f"task{task}"
    if work.exists():
        shutil.rmtree(work, ignore_errors=True)
    work.mkdir(parents=True, exist_ok=True)

    print(f"series: {series}\nrepeat: {rep}\nseed:   {seed}\ntrain:  {train_path}\n"
          f"test:   {test_path}\nwork:   {work}\nout:    {out_file}", flush=True)

    for p in (train_path, test_path):
        if not p.exists():
            raise SystemExit(f"{p} not found - run convert_time_ram_to_h5ad.R first")

    # ---- preparation (included in whole_run) -------------------------------------------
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

    print("scaden process (included in whole_run)", flush=True)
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
    train_epoch = time.time()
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
            seed=seed,
        )
        t_train = time.perf_counter() - train_started
    except Exception as exc:
        t_train = time.perf_counter() - train_started
        status = f"train error: {exc!r}"

    peak_train = peak_rss_mb()
    gpu_train = gpu_peak_mb()

    # ---- T_inference --------------------------------------------------------
    t_inference = float("nan")
    infer_epoch = peak_infer = gpu_infer = cfg.NAN
    reset_inf = False
    if status == "ok":
        print("\n=== inference ===", flush=True)
        pred_file = work / "predictions.txt"
        reset_inf = reset_peak_rss()
        gpu_reset()
        infer_epoch = time.time()
        infer_started = time.perf_counter()
        try:
            prediction(
                model_dir=str(model_dir),
                data_path=str(bulk_txt),
                out_name=str(pred_file),
                seed=seed,
            )
            t_inference = time.perf_counter() - infer_started
            status = f"ok ({n_test_samples} samples predicted)"
        except Exception as exc:
            t_inference = time.perf_counter() - infer_started
            status = f"predict error: {exc!r}"
        peak_infer = peak_rss_mb()
        gpu_infer = gpu_peak_mb()
        # predictions are not exported
        pred_file.unlink(missing_ok=True)

    cpu_seconds = time.process_time() - cpu_before
    t_total = t_train + (0.0 if np.isnan(t_inference) else t_inference)

    peak_total = np.nanmax([peak_after_prep, peak_rss_mb()])
    gpu_total = np.nanmax([gpu_train, gpu_infer])

    ram_samples = monitor.stop()
    phases = {
        "train": cfg.phase_metrics(ram_samples, [(train_epoch, t_train)],
                                   peak_train if reset_ok else cfg.NAN, gpu_train),
        "inference": cfg.phase_metrics(ram_samples, [(infer_epoch, t_inference)],
                                       peak_infer if reset_inf else cfg.NAN, gpu_infer),
    }
    phases["total"] = cfg.total_metrics(ram_samples, phases)

    print("\nstatus:", status, flush=True)

    # ---- write measurements -------------------------------------------------
    lines = [
        "method: Scaden (Python)",
        f"status: {status}",
        "units: time in milliseconds, memory in MiB (1 MiB = 1024 KiB, as sacct reports)",
        "note: preprocessing (h5ad->txt, scaden process) is included in whole_run, excluded from model-phase times",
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
        f"repeat: {rep}",
        f"seed: {seed}",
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

    lines += cfg.metric_lines("scaden_python", series, train_n, test_n, phases)

    cfg.write_measurements(out_file, lines, phases, ram_samples)
    print("\n" + "\n".join(lines), flush=True)
    print(f"\nwrote {out_file}", flush=True)

    if not KEEP_WORK:
        shutil.rmtree(work, ignore_errors=True)
        print(f"removed scratch {work}", flush=True)


if __name__ == "__main__":
    main()