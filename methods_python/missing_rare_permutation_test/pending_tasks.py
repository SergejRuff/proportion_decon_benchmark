#!/usr/bin/env python3
"""Print only unfinished Slurm task IDs; use the same final files as each runner."""
import argparse
import csv
from pathlib import Path

PREDICTIONS = {
    "quasar": ("quasar/predictions/mean", "_quasar_mean.tsv"),
    "bayesprism": ("bayesprism/predictions", "_bayesprism.tsv"),
    "dissect": ("dissect/predictions", "_dissect_fractions.tsv"),
    "mead": ("mead/predictions/mean", "_mead_mean.tsv"),
    "music": ("music/predictions", "_music.tsv"),
    "omicstweezer": ("omicstweezer/predictions", "_omicstweezer_proportions.tsv"),
    "rnasieve": ("rnasieve/predictions", "_rnasieve_proportions.tsv"),
    "scaden": ("scaden/predictions", "_scaden_predictions.txt"),
    "tape_overall": ("tape_overall/predictions", "_overall_adapted_proportions.tsv"),
    "tape_highres": ("tape_high_resolution/predictions", "_high_resolution_adapted_proportions.tsv"),
}


def pending_tasks(manifest, output_root, method):
    directory, suffix = PREDICTIONS[method]
    with Path(manifest).open(newline="") as stream:
        rows = list(csv.DictReader(stream, delimiter="\t"))
    ids = [int(row["task_id"]) for row in rows]
    if ids != list(range(len(rows))):
        raise ValueError("Manifest task IDs must be contiguous and zero-based")
    pending = []
    for row in rows:
        if row["benchmark"] == "noise" and not row["dataset"].startswith(
            ("noise_uniform_genes", "noise_binary_genes")
        ):
            raise ValueError("Legacy noise manifest: run prepare_data.sbatch first")
        prediction = Path(output_root) / row["benchmark"] / directory / (row["dataset"] + suffix)
        if not prediction.exists():
            pending.append(row["task_id"])
    return pending


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--manifest", required=True, type=Path)
    parser.add_argument("--output-root", required=True, type=Path)
    parser.add_argument("--method", required=True, choices=PREDICTIONS)
    args = parser.parse_args()
    print(",".join(pending_tasks(args.manifest, args.output_root, args.method)))
