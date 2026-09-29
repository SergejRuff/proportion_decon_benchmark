"""
time_ram_config.py

Shared settings for the HIV time/RAM benchmark, mirroring time_ram_config.R.
The Python method scripts live next to this file and import it directly.
"""

import math
import os
import subprocess
import tempfile
import time
from pathlib import Path

PROJ = Path("/mnt/ceph-hdd/cold/nhr_ni_starter_26854/bulk_deconvolution")

DATA = PROJ / "data/data_derived/hiv_data/time_ram"
H5AD = DATA / "h5ad"
BASE = PROJ / "proportion_decon_benchmark/run_time_ram_usage"
OUT_ROOT = BASE / "output/hiv"

TRAIN_H5AD_DIR = H5AD / "train_time_ram"
TEST_H5AD_DIR = H5AD / "test_time_ram"
REF_H5AD = H5AD / "reference" / "train_hiv.h5ad"

CELLTYPE_COLUMN = "cell_type"
PATIENT_COLUMN = "subject_id"

TRAIN_SIZES = [100, 200, 500, 1000, 2000, 5000, 10000, 20000, 50000, 100000]
TEST_SIZES = [10, 20, 50, 100, 200, 500, 1000, 2000, 3000, 5000]
STD_TRAIN_N = 10000
STD_TEST_N = 1000

N_REPEATS = 5
SEED_STRIDE = 1000

# existing results are kept and their runs skipped; OVERWRITE=1 in the
# environment (e.g. OVERWRITE=1 sbatch ...) recomputes them
OVERWRITE = os.environ.get("OVERWRITE", "0") == "1"


def result_done(out_file, overwrite=None):
    """A run counts as done when its result file reports status ok and carries
    the standardized metrics block; failed or incomplete runs are recomputed."""
    overwrite = OVERWRITE if overwrite is None else overwrite
    out_file = Path(out_file)
    if overwrite or not out_file.exists():
        return False
    lines = out_file.read_text().splitlines()
    status = [l for l in lines if l.startswith("status: ")]
    done = (bool(status) and status[0].startswith("status: ok")
            and any(l.startswith("method_id: ") for l in lines))
    if done:
        print(f"result already present, skipping (OVERWRITE=1 to rerun): {out_file}",
              flush=True)
    return done


def repeat_seed(rep):
    return SEED_STRIDE * int(rep)


def method_out_dir(method):
    d = OUT_ROOT / method
    d.mkdir(parents=True, exist_ok=True)
    return d


def train_h5ad(n):
    return TRAIN_H5AD_DIR / f"train_bulk_n{n}.h5ad"


def test_h5ad(n):
    return TEST_H5AD_DIR / f"test_bulk_n{n}.h5ad"


STD_TRAIN = train_h5ad(STD_TRAIN_N)
STD_TEST = test_h5ad(STD_TEST_N)


def dl_conditions():
    conds = [("training_size", n, STD_TEST_N) for n in TRAIN_SIZES]
    conds += [("test_size", STD_TRAIN_N, n) for n in TEST_SIZES]
    return conds


def expand_repeats(conditions):
    """Repeat-major order, matching expand_repeats() in time_ram_config.R."""
    jobs = []
    for rep in range(1, N_REPEATS + 1):
        for cond in conditions:
            jobs.append((*cond, rep, repeat_seed(rep)))
    return jobs


def train_file_for(series, n):
    return train_h5ad(n) if series == "training_size" else STD_TRAIN


def test_file_for(series, n):
    return test_h5ad(n) if series == "test_size" else STD_TEST


def resolve_task(task, jobs):
    if task is None:
        task = int(os.environ.get("SLURM_ARRAY_TASK_ID", -1))
    if not 0 <= task < len(jobs):
        raise SystemExit(f"task id {task} out of range (0-{len(jobs) - 1})")
    return task, jobs[task]


def print_jobs(jobs):
    for i, job in enumerate(jobs):
        series, tr, te, rep, seed = job
        print(f"  task {i:3d}  {series:14s} train={tr!s:>7}  test={te:>7}  "
              f"rep={rep}  seed={seed}")


def condition_tag(series, train_n, test_n, rep):
    return f"{series}_train{int(train_n):09d}_test{int(test_n):09d}_rep{rep}"


# =============================================================================
# Runtime and RAM of the timed phases (mirrors time_ram_config.R)
#
# mem_sampler.sh records the resident memory of this process plus all of its
# child processes every MEM_INTERVAL seconds. Per phase (train, inference,
# total) the scripts report runtime_s, peak_ram_mb = max(sampled peak, kernel
# VmHWM of the phase when available) and mean_ram_mb (time-averaged sampled
# RAM); collect_results.R turns the 5 repeats into mean +- sd.
# =============================================================================

MEM_SAMPLER = Path(__file__).resolve().parent.parent / "mem_sampler.sh"
MEM_INTERVAL = float(os.environ.get("MEM_SAMPLE_INTERVAL", 0.25))
NAN = float("nan")


class MemoryMonitor:
    def __init__(self):
        if not MEM_SAMPLER.exists():
            raise SystemExit(f"memory sampler not found: {MEM_SAMPLER}")
        self.dir = Path(tempfile.mkdtemp(prefix="memmon_"))
        self.samples_file = self.dir / "samples.txt"
        self.stop_file = self.dir / "stop"
        self.proc = subprocess.Popen(
            ["bash", str(MEM_SAMPLER), str(os.getpid()), str(self.samples_file),
             str(self.stop_file), str(MEM_INTERVAL)],
            stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL,
        )
        waited = 0.0
        while waited < 10 and (not self.samples_file.exists()
                               or self.samples_file.stat().st_size == 0):
            time.sleep(0.05)
            waited += 0.05

    def stop(self):
        self.stop_file.touch()
        try:
            self.proc.wait(timeout=10 + 2 * MEM_INTERVAL)
        except subprocess.TimeoutExpired:
            self.proc.kill()
        samples = []
        if self.samples_file.exists():
            for line in self.samples_file.read_text().splitlines():
                parts = line.split()
                if len(parts) == 2:
                    samples.append((float(parts[0]), float(parts[1])))
        for f in (self.samples_file, self.stop_file):
            f.unlink(missing_ok=True)
        self.dir.rmdir()
        return samples


def _finite_max(*values):
    vals = [v for v in values if v is not None and not math.isnan(v)]
    return max(vals) if vals else NAN


def mem_window_stats(samples, windows):
    """Samples inside any (from, to) window; a window shorter than the sampling
    interval falls back to the samples just before and after it."""
    idx = set()
    for t_from, t_to in windows:
        if math.isnan(t_from) or math.isnan(t_to):
            continue
        inside = [i for i, (t, _) in enumerate(samples) if t_from <= t <= t_to]
        if not inside:
            before = [i for i, (t, _) in enumerate(samples) if t < t_from]
            after = [i for i, (t, _) in enumerate(samples) if t > t_to]
            inside = ([before[-1]] if before else []) + ([after[0]] if after else [])
        idx.update(inside)
    if not idx:
        return NAN, NAN, 0
    rss = [samples[i][1] / 1024 for i in sorted(idx)]
    return max(rss), sum(rss) / len(rss), len(rss)


def phase_metrics(samples, windows, vmhwm_mb=NAN, gpu_peak_mb=NAN):
    """windows: list of (from_epoch, runtime_s); a phase may have several."""
    windows = [(f, r) for f, r in windows if not (math.isnan(f) or math.isnan(r))]
    if not windows:
        return {"windows": [], "runtime_s": NAN, "peak_ram_mb": NAN,
                "mean_ram_mb": NAN, "n_samples": 0, "gpu_peak_mb": gpu_peak_mb}
    spans = [(f, f + r) for f, r in windows]
    peak, mean, n = mem_window_stats(samples, spans)
    return {"windows": spans, "runtime_s": sum(r for _, r in windows),
            "peak_ram_mb": _finite_max(peak, vmhwm_mb), "mean_ram_mb": mean,
            "n_samples": n, "gpu_peak_mb": gpu_peak_mb}


def total_metrics(samples, phases, gpu_peak_mb=NAN):
    spans = [s for p in phases.values() for s in p["windows"]]
    peak, mean, n = mem_window_stats(samples, spans)
    runtimes = [p["runtime_s"] for p in phases.values() if not math.isnan(p["runtime_s"])]
    return {"windows": spans, "runtime_s": sum(runtimes) if runtimes else NAN,
            "peak_ram_mb": _finite_max(peak, *[p["peak_ram_mb"] for p in phases.values()]),
            "mean_ram_mb": mean, "n_samples": n,
            "gpu_peak_mb": _finite_max(gpu_peak_mb, *[p["gpu_peak_mb"] for p in phases.values()])}


def metric_lines(method_id, series, train_n, test_n, phases):
    """The standardized block every result file carries; collect_results.R reads it."""
    def fmt(x, digits):
        return "NA" if x is None or math.isnan(x) else f"{x:.{digits}f}"
    lines = [
        "",
        "# ---- standardized metrics (collect_results.R) ----",
        f"method_id: {method_id}",
        f"benchmark_series: {series}",
        f"train_n: {'NA' if train_n is None else int(train_n)}",
        f"test_n: {int(test_n)}",
        f"ram_sample_interval_s: {MEM_INTERVAL}",
    ]
    for name, m in phases.items():
        lines += [
            f"{name}_runtime_s: {fmt(m['runtime_s'], 3)}",
            f"{name}_peak_ram_mb: {fmt(m['peak_ram_mb'], 1)}",
            f"{name}_mean_ram_mb: {fmt(m['mean_ram_mb'], 1)}",
            f"{name}_ram_samples: {int(m['n_samples'])}",
            f"{name}_gpu_peak_mb: {fmt(m['gpu_peak_mb'], 1)}",
        ]
    return lines
