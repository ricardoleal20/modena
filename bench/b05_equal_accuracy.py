"""Compare higher SPME mesh cutoffs with converged direct Ewald on frozen B05 cases."""

import argparse
import hashlib
import json
import os
from pathlib import Path
import statistics
import subprocess


def write_json(path, value):
    path.write_text(json.dumps(value, indent=2, allow_nan=False) + "\n", encoding="utf-8")


def accepted(errors, target):
    a = 2.2
    limits = {"force_rms": target / a**2, "force_relative_rms": target,
              "force_max": 10 * target / a**2, "energy_per_atom": target / a,
              "virial_per_atom": 10 * target / a, "tensor_max_per_atom": 10 * target / a}
    return all(errors[key] <= limit for key, limit in limits.items())


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def run(binary, frozen, output, replicas):
    fixtures = []
    atoms = 8 * replicas**3
    for family in ("cubic", "ortho"):
        directory = frozen / f"{family}-{replicas}-threads-1" / "prepared" / "fixtures"
        fixtures.extend(directory / f"{family}-{atoms}-neutral-seed-{seed}.json" for seed in (31, 59))
    output.mkdir()
    targets = (1e-3, 1e-4)
    write_json(output / "manifest.json", {
        "inputs": {path.name: sha(path) for path in fixtures}, "binary_sha256": sha(binary),
        "targets": targets, "atoms": atoms, "threads": 1, "reference": {"kappa_a": 6, "kcut_a": 80},
        "timed_direct": {"kappa_a": 5.5, "kcut_a": 64},
        "reference_relative_rms_limit": 1e-6, "reference_other_limit": 1e-8,
    })
    encounters = {}
    source_baselines = []
    references_passed = True
    for path in fixtures:
        proc = subprocess.run([str(binary), str(path)], text=True,
                              capture_output=True, env={**os.environ, "RAYON_NUM_THREADS": "1"},
                              timeout=900)
        (output / f"{path.stem}.json").write_text(proc.stdout, encoding="utf-8")
        (output / f"{path.stem}.stderr").write_text(proc.stderr, encoding="utf-8")
        proc.check_returncode()
        data = json.loads(proc.stdout)
        if data["atoms"] != atoms or data["threads"] != 1 or len(data["rows"]) != 2:
            raise ValueError("fixture size, thread count or translation coverage differs from the plan")
        for row in data["rows"]:
            errors = row["reference_convergence"]
            references_passed &= all(value <= (1e-6 if key == "force_relative_rms" else 1e-8)
                                     for key, value in errors.items())
            direct = statistics.median(row["direct_baseline_timing_ns_per_eval"])
            source_baselines.append(direct)
            for candidate in row["candidates"]:
                params = (candidate["method"], candidate["kappa_a"], candidate["kcut_a"])
                timing = statistics.median(candidate["timing_ns_per_eval"])
                encounters.setdefault(params, []).append((candidate["errors"], timing))
        print(data["fixture"], flush=True)
    comparisons = []
    for (method, kappa, kcut), rows in encounters.items():
        times = [timing for _, timing in rows]
        if len(times) != len(source_baselines):
            raise ValueError(f"incomplete timing ladder for {method} with κa {kappa} and kcut a {kcut}")
        against_reference = [time / direct for time, direct in zip(times, source_baselines)]
        comparisons.append({
            "method": method, "kappa_a": kappa, "kcut_a": kcut, "evaluations": len(rows),
            "maximum_force_relative_rms": max(errors["force_relative_rms"] for errors, _ in rows),
            "timing_fraction_of_converged_direct": [min(against_reference), max(against_reference)],
            "median_ns": statistics.median(times), "medians_by_snapshot_ns": times,
            "targets_passed": [target for target in targets if references_passed and
                               all(accepted(errors, target) for errors, _ in rows)],
        })
    report = {"reference_converged": references_passed, "comparisons": comparisons, "matched": {}}
    for target in targets:
        fastest = {}
        for method in ("spme", "direct"):
            eligible = [row for row in comparisons if target in row["targets_passed"] and row["method"] == method]
            if eligible:
                fastest[method] = min(eligible, key=lambda row: row["median_ns"])
        report["matched"][target] = fastest
    write_json(output / "summary.json", report)
    return int(not references_passed)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("binary", "frozen", "output"):
        parser.add_argument(name, type=Path)
    parser.add_argument("--replicas", type=int, choices=(2, 3), default=2)
    args = parser.parse_args()
    return run(args.binary.resolve(strict=True), args.frozen.resolve(strict=True), args.output.resolve(), args.replicas)


if __name__ == "__main__":
    raise SystemExit(main())
