"""Run the paired B04 natural rebuild ladder and retain raw per-block records."""

import argparse
import csv
import json
import os
from pathlib import Path
import random
import statistics
import subprocess

from triclinic_neighbors import make_snapshot, sha, source_identity, write_new


def summarize(rows):
    ratios = [int(row["fractional_ns"]) / int(row["scalar_ns"]) for row in rows]
    randomizer = random.Random(20261129)
    groups = [ratios[i:i + 4] for i in range(0, len(ratios), 4)]
    bootstrap = sorted(statistics.median(value for group in randomizer.choices(groups, k=len(groups))
                                         for value in group) for _ in range(10_000))
    rebuilt = sum(int(row["fractional_rebuilds"]) for row in rows)
    selected = sum(int(row["fractional_selected"]) for row in rows)
    median = statistics.median(ratios)
    interval = [bootstrap[249], bootstrap[9749]]
    order_drift = abs(statistics.median(ratios[::2]) / statistics.median(ratios[1::2]) - 1)
    time_drift = abs(statistics.median(ratios[:10]) / statistics.median(ratios[10:]) - 1)
    interval_span = (interval[1] - interval[0]) / median
    return {
        "paired_median_ratio": median,
        "bootstrap_ci_95": interval,
        "order_ratio_drift": order_drift, "first_last_ratio_drift": time_drift,
        "relative_interval_width": interval_span,
        "within_g4_noise_limits": max(order_drift, time_drift, interval_span) <= 0.10,
        "natural_rebuilds_per_replica": rebuilt,
        "fractional_rebuilds": selected,
        "maximum_parity_error": max(float(row["relative_state_error"]) for row in rows),
        "status": "measured" if rebuilt >= 2 and selected > 0 else "inconclusive_rebuilds",
    }


def run(binary, directory):
    directory.mkdir()
    cases = ((2048, 1), (8192, 1), (2048, 4), (8192, 4))
    snapshots = {}
    for n, _ in cases[:2]:
        snapshot = directory / f"moderate-{n}.json"
        write_new(snapshot, make_snapshot(n, "moderate"))
        snapshots[n] = snapshot
    revision, source_hash = source_identity()
    write_new(directory / "manifest.json", {
        "binary_sha256": sha(binary),
        "runner_revision": revision, "runner_source_sha256": source_hash,
        "driver_sha256": sha(Path(__file__)),
        "snapshot_sha256": {n: sha(path) for n, path in snapshots.items()},
        "timestep": 0.002, "velocity_scale": 12, "skin": 0.3,
        "warmup_blocks": 5, "measured_blocks": 20, "block_steps": 40,
        "cases": cases, "replicas": 2,
    })
    results = {}
    for repeat in (1, 2):
        order = cases if repeat == 1 else tuple(reversed(cases))
        for n, threads in order:
            name = f"n{n}-t{threads}-r{repeat}"
            env = dict(os.environ, RAYON_NUM_THREADS=str(threads))
            env.pop("B04_REVERSE_ORDER", None)
            if repeat == 2:
                env["B04_REVERSE_ORDER"] = "1"
            with (directory / f"{name}.csv").open("x") as out, (directory / f"{name}.stderr").open("x") as err:
                subprocess.run([str(binary), str(snapshots[n])], env=env, stdout=out,
                               stderr=err, check=True, timeout=900)
            with (directory / f"{name}.csv").open() as source:
                rows = list(csv.DictReader(source))
            if len(rows) != 20 or any(int(row["atoms"]) != n or int(row["threads"]) != threads for row in rows):
                raise ValueError(f"incomplete run {name}")
            results[name] = summarize(rows)
            print(name, json.dumps(results[name]), flush=True)
    write_new(directory / "summary.json", results)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("binary", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    run(args.binary.resolve(strict=True), args.output.resolve())


if __name__ == "__main__":
    main()
