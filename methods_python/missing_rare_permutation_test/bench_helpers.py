import os
import sys
from pathlib import Path

import pandas as pd


PROJ = Path("/mnt/ceph-hdd/cold/nhr_ni_starter_26854/bulk_deconvolution")

BENCH_DATA = PROJ / "data/data_derived/covid_immune_atlas/missing_rare_permutation"
BENCH_OUT = PROJ / "output/missing_rare_permutation"

BENCHMARKS = ("noise", "missing", "rare")

# Never replace completed predictions, even if an old job environment requests it.
OVERWRITE = False
PATH_COLS = ("train_rds", "train_h5ad", "sc_rds", "test_rds", "test_h5ad")


def read_task(argv=None):
    argv = sys.argv[1:] if argv is None else list(argv)

    if not argv or argv[0] not in BENCHMARKS:
        raise SystemExit(
            f"first argument must be one of: {', '.join(BENCHMARKS)}"
        )

    benchmark = argv[0]
    raw_id = argv[1] if len(argv) > 1 else os.environ.get("SLURM_ARRAY_TASK_ID")

    if raw_id is None or raw_id == "":
        raise SystemExit("no array task id given")

    task_id = int(raw_id)

    manifest_file = BENCH_DATA / (
        "manifest_noise_decode.tsv" if benchmark == "noise" else f"manifest_{benchmark}.tsv"
    )
    if not manifest_file.exists():
        raise FileNotFoundError(f"manifest not found: {manifest_file}")

    manifest = pd.read_csv(manifest_file, sep="\t")
    row = manifest.loc[manifest["task_id"] == task_id]

    if len(row) != 1:
        raise IndexError(
            f"task {task_id} not in {manifest_file} "
            f"({len(manifest)} tasks, 0-{len(manifest) - 1})"
        )

    task = row.iloc[0].to_dict()
    task["task_id"] = int(task["task_id"])
    task["dataset"] = str(task["dataset"])

    for key in PATH_COLS:
        task[key] = Path(task[key])

    print(f"benchmark {benchmark} | task {task_id} | dataset {task['dataset']}",
          flush=True)
    for key in PATH_COLS:
        print(f"  {key:<10} {task[key]}", flush=True)

    return task


def require_files(task, keys):
    missing = [str(task[k]) for k in keys if not Path(task[k]).exists()]
    if missing:
        raise FileNotFoundError("missing input file(s):\n  " + "\n  ".join(missing))


def method_dir(task, method, *parts):
    d = BENCH_OUT.joinpath(task["benchmark"], method, *parts)
    d.mkdir(parents=True, exist_ok=True)
    return d


def write_summary(task, method, summary):
    row = {
        "task_id": task["task_id"],
        "benchmark": task["benchmark"],
        "scenario": task["scenario"],
        "run": task["run"],
        "dataset": task["dataset"],
        "method": method,
        "train_h5ad": str(task["train_h5ad"]),
        "test_h5ad": str(task["test_h5ad"]),
    }
    row.update(summary)

    out_file = method_dir(task, method, "logs") / f"{task['dataset']}_summary.tsv"
    pd.DataFrame([row]).to_csv(out_file, sep="\t", index=False)
    print("Summary saved in:", out_file, flush=True)
    return out_file
