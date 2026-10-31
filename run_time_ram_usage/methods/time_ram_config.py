"""
time_ram_config.py

Shared settings for the HIV time/RAM benchmark, mirroring time_ram_config.R.
The Python method scripts live next to this file and import it directly.
"""

import csv
import math
import statistics
import os
import subprocess
import tempfile
import time
from pathlib import Path

PROJ = Path("/mnt/ceph-hdd/cold/nhr_ni_starter_26854/bulk_deconvolution")

DATA = Path(os.environ.get("TR_DATA_ROOT", PROJ / "data/data_derived/hiv_data/time_ram"))
H5AD = DATA / "h5ad"
BASE = PROJ / "proportion_decon_benchmark/run_time_ram_usage"
BENCHMARK_ID = "size_scaling_v2"
OUT_ROOT = Path(os.environ.get("TR_OUTPUT_ROOT", BASE / "output/hiv" / BENCHMARK_ID))

TRAIN_H5AD_DIR = H5AD / "train_time_ram"
TEST_H5AD_DIR = H5AD / "test_time_ram"
REF_H5AD = H5AD / "reference" / "train_hiv.h5ad"

CELLTYPE_COLUMN = "cell_type"
PATIENT_COLUMN = "subject_id"

TRAIN_SIZES = [100, 250, 500, 1000, 2000, 3000, 5000, 7500, 10000, 20000]
TEST_SIZES = [10, 25, 50, 100, 250, 500, 1000, 2000, 3500, 5000]
STD_TRAIN_N = 5000
STD_TEST_N = 1000

N_REPEATS = 3
SEED_STRIDE = 1000

# existing results are kept and their runs skipped; OVERWRITE=1 in the
# environment (e.g. OVERWRITE=1 sbatch ...) recomputes them
OVERWRITE = os.environ.get("OVERWRITE", "FALSE").lower() in {"1", "true", "yes"}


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
            and any(l.startswith("method_id: ") for l in lines)
            and f"benchmark_id: {BENCHMARK_ID}" in lines
            and measurement_path(out_file).exists() and ram_trace_path(out_file).exists()
            and timing_path(out_file).exists())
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
# VmHWM of the phase when available) and mean_ram_mb (arithmetic mean of sampled
# RAM); collect_results.R turns the 3 repeats into mean +- sd.
# =============================================================================

MEM_SAMPLER = Path(__file__).resolve().parent.parent / "mem_sampler.sh"
MEM_INTERVAL = float(os.environ.get("MEM_SAMPLE_INTERVAL", 0.25))
if not math.isfinite(MEM_INTERVAL) or MEM_INTERVAL <= 0:
    raise ValueError("MEM_SAMPLE_INTERVAL must be positive and finite")
NAN = float("nan")


class MemorySamples(list):
    pass


class MemoryMonitor:
    def __init__(self, out_file=None):
        if not MEM_SAMPLER.exists():
            raise SystemExit(f"memory sampler not found: {MEM_SAMPLER}")
        self.dir = Path(tempfile.mkdtemp(prefix="memmon_"))
        self.samples_file = (ram_trace_path(out_file) if out_file is not None
                             else self.dir / "samples.csv")
        self.samples_file.parent.mkdir(parents=True, exist_ok=True)
        # Invalidate an older completion marker before replacing this run's trace.
        if out_file is not None:
            Path(out_file).unlink(missing_ok=True)
        self.samples_file.unlink(missing_ok=True)
        self.stop_file = self.dir / "stop"
        self.proc = subprocess.Popen(
            ["bash", str(MEM_SAMPLER), str(os.getpid()), str(self.samples_file),
             str(self.stop_file), str(MEM_INTERVAL)],
            stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL,
        )
        waited = 0.0
        while waited < 10 and (not self.samples_file.exists()
                               or len(self.samples_file.read_text().splitlines()) < 2):
            time.sleep(0.05)
            waited += 0.05
        if waited >= 10:
            self.proc.terminate()
            self.proc.wait()
            raise RuntimeError("Memory sampler produced no samples; model run was not started")
        self.started = time.time()

    def stop(self):
        finished = time.time()
        self.stop_file.touch()
        try:
            self.proc.wait(timeout=10 + 2 * MEM_INTERVAL)
        except subprocess.TimeoutExpired:
            self.proc.kill()
            self.proc.wait()
        samples = MemorySamples()
        samples.started, samples.finished = self.started, finished
        samples.trace_file = str(self.samples_file)
        if self.samples_file.exists():
            with self.samples_file.open(newline="") as fh:
                for row in csv.DictReader(fh):
                    try:
                        sample = (float(row["epoch_s"]), float(row["rss_kib"]))
                        if all(math.isfinite(v) for v in sample):
                            samples.append(sample)
                    except (ValueError, TypeError):
                        continue  # an interrupted final sample
        self.stop_file.unlink(missing_ok=True)
        Path(str(self.stop_file) + ".done").unlink(missing_ok=True)
        if self.samples_file.parent == self.dir:
            self.samples_file.unlink(missing_ok=True)
        self.dir.rmdir()
        return samples


def _finite_max(*values):
    vals = [v for v in values if v is not None and math.isfinite(v)]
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
        return NAN, NAN, NAN, NAN, 0
    rss = [samples[i][1] / 1024 for i in sorted(idx)]
    return (max(rss), statistics.mean(rss), min(rss),
            statistics.stdev(rss) if len(rss) > 1 else NAN, len(rss))


def phase_metrics(samples, windows, vmhwm_mb=NAN, gpu_peak_mb=NAN):
    """windows: list of (from_epoch, runtime_s); a phase may have several."""
    windows = [(f, r) for f, r in windows if not (math.isnan(f) or math.isnan(r))]
    if not windows:
        return {"windows": [], "runtime_s": NAN, "peak_ram_mb": NAN,
                "mean_ram_mb": NAN, "min_ram_mb": NAN, "sd_ram_mb": NAN, "n_samples": 0, "gpu_peak_mb": gpu_peak_mb}
    spans = [(f, f + r) for f, r in windows]
    peak, mean, minimum, sd, n = mem_window_stats(samples, spans)
    return {"windows": spans, "runtime_s": sum(r for _, r in windows),
            "peak_ram_mb": _finite_max(peak, vmhwm_mb), "mean_ram_mb": mean, "min_ram_mb": minimum, "sd_ram_mb": sd,
            "n_samples": n, "gpu_peak_mb": gpu_peak_mb}


def total_metrics(samples, phases, gpu_peak_mb=NAN):
    spans = [s for p in phases.values() for s in p["windows"]]
    peak, mean, minimum, sd, n = mem_window_stats(samples, spans)
    runtimes = [p["runtime_s"] for p in phases.values() if not math.isnan(p["runtime_s"])]
    return {"windows": spans, "runtime_s": sum(runtimes) if runtimes else NAN,
            "peak_ram_mb": _finite_max(peak, *[p["peak_ram_mb"] for p in phases.values()]),
            "mean_ram_mb": mean, "min_ram_mb": minimum, "sd_ram_mb": sd, "n_samples": n,
            "gpu_peak_mb": _finite_max(gpu_peak_mb, *[p["gpu_peak_mb"] for p in phases.values()])}


def metric_lines(method_id, series, train_n, test_n, phases):
    """The standardized block every result file carries; collect_results.R reads it."""
    def fmt(x, digits):
        return "NA" if x is None or math.isnan(x) else f"{x:.{digits}f}"
    lines = [
        "",
        "# ---- standardized metrics (collect_results.R) ----",
        f"method_id: {method_id}",
        f"benchmark_id: {BENCHMARK_ID}",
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


def measurement_path(out_file):
    out_file = Path(out_file)
    return out_file.parent / "measurements" / (out_file.stem + ".csv")


def ram_trace_path(out_file):
    out_file = Path(out_file)
    return out_file.parent / "ram_samples" / (out_file.stem + ".csv")


def timing_path(out_file):
    out_file = Path(out_file)
    return out_file.parent / "timing_windows" / (out_file.stem + ".csv")


def atomic_write_csv(rows, path):
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = None
    try:
        with tempfile.NamedTemporaryFile(mode="w", newline="", encoding="utf-8",
                                         dir=path.parent, delete=False) as fh:
            tmp = Path(fh.name)
            writer = csv.DictWriter(fh, fieldnames=list(rows[0]))
            writer.writeheader()
            for row in rows:
                writer.writerow({k: "NA" if v is None or isinstance(v, float) and math.isnan(v)
                                 else v for k, v in row.items()})
        os.replace(tmp, path)
    finally:
        if tmp is not None:
            tmp.unlink(missing_ok=True)


def write_measurements(out_file, lines, phases, samples):
    kv = {}
    for line in lines:
        if ": " in line:
            key, value = line.split(": ", 1)
            kv.setdefault(key, value)
    def number(key):
        value = kv.get(key, "NA")
        return None if value == "NA" else int(value)

    whole = phase_metrics(samples, [(samples.started, samples.finished - samples.started)])
    prep_peaks = [float(v) for k, v in kv.items()
                  if k.startswith("peak_rss_after_") and k.endswith("_mb")]
    whole["peak_ram_mb"] = _finite_max(whole["peak_ram_mb"], *prep_peaks,
                                       *[m["peak_ram_mb"] for m in phases.values()])
    whole["gpu_peak_mb"] = _finite_max(*[m["gpu_peak_mb"] for m in phases.values()])
    phases = {"model_total" if k == "total" else k: v for k, v in phases.items()}
    phases["whole_run"] = whole
    windows = [dict(phase=phase, window=i, started_epoch_s=start,
                    finished_epoch_s=end, runtime_s=end-start)
               for phase, m in phases.items()
               for i, (start, end) in enumerate(m["windows"], 1)]
    atomic_write_csv(windows, timing_path(out_file))
    series, tr, te = kv["benchmark_series"], number("train_n"), number("test_n")
    rows = []
    for phase, m in phases.items():
        rows.append(dict(
            benchmark_id=BENCHMARK_ID, method_id=kv["method_id"], run_id=Path(out_file).stem,
            series=series, train_n=tr, test_n=te,
            varying_n=tr if series == "training_size" else te,
            rep=number("repeat"), seed=number("seed"), run_scope=kv.get("phase", "both"),
            phase=phase, status=kv.get("status", ""), ok=kv.get("status", "").startswith("ok"),
            runtime_s=m["runtime_s"], runtime_ms=m["runtime_s"] * 1000,
            peak_ram_mib=m["peak_ram_mb"], mean_ram_mib=m["mean_ram_mb"],
            min_ram_mib=m["min_ram_mb"], sd_ram_mib=m["sd_ram_mb"],
            ram_samples=m["n_samples"], gpu_peak_mib=m["gpu_peak_mb"],
            run_started_epoch_s=samples.started, run_finished_epoch_s=samples.finished,
            ram_sample_interval_s=MEM_INTERVAL, host=kv.get("host", ""),
            slurm_job=kv.get("slurm_job", ""), slurm_task=kv.get("slurm_task", ""),
            cpus=kv.get("cpus", ""), cuda_visible_devices=os.environ.get("CUDA_VISIBLE_DEVICES", ""),
            finished_at=kv.get("finished_at", ""),
            ram_trace_file=str(Path("ram_samples") / ram_trace_path(out_file).name),
            timing_file=str(Path("timing_windows") / timing_path(out_file).name),
            details_file=Path(out_file).name,
        ))
    atomic_write_csv(rows, measurement_path(out_file))
    Path(out_file).write_text("\n".join(lines) + "\n")
