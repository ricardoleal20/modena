"""Evaluate frozen B08 chains against the independent rigid-gas volume law."""

import argparse
import json
import math
import statistics
from pathlib import Path

from b08_ideal_volume import ideal_volume_reference

PROBES = (200.0, 300.0, 500.0, 700.0, 900.0)


def effective_sample_size(values):
    """Geyer initial positive sequence ESS with biased FFT autocovariances."""
    import numpy as np

    centered = values - np.mean(values)
    size = len(values)
    spectrum = np.fft.rfft(centered, 2 * size)
    autocov = np.fft.irfft(np.abs(spectrum) ** 2, 2 * size)[:size]
    if autocov[0] <= 0:
        return 0.0
    pairs = autocov[: size // 2 * 2].reshape(-1, 2).sum(axis=1)
    stops = np.flatnonzero(pairs <= 0)
    positive = pairs[: stops[0]] if len(stops) else pairs
    tau = -1.0 + 2.0 * np.sum(positive) / autocov[0]
    return float(size / max(1.0, tau))


def analyze(directory):
    import numpy as np

    protocol = json.loads((directory / "protocol.json").read_text(encoding="utf-8"))
    recorded = json.loads((directory / "results.json").read_text(encoding="utf-8"))
    if (
        protocol["seeds"] != list(range(401, 409))
        or protocol["molecules"] != 4
        or protocol["min_volume"] != 64.0
        or protocol["burn_in_attempts"] != 4096
        or protocol["retained_attempts"] != 65536
        or protocol["maximum_bond_error"] != 1e-10
        or recorded["equivalent_image_attempts"] != 1024
        or [chain["seed"] for chain in recorded["chains"]] != protocol["seeds"]
    ):
        raise ValueError("chains do not match the registered protocol")
    reference = ideal_volume_reference(4, 0.01, 64.0, PROBES)
    exact = {
        "mean": reference["mean"],
        "variance_about_exact_mean": reference["variance"],
        **{f"cdf_{probe:g}": cdf for probe, cdf in zip(PROBES, reference["cdf"], strict=True)},
    }
    tolerance = {
        "mean": exact["mean"] * 0.02,
        "variance_about_exact_mean": exact["variance_about_exact_mean"] * 0.08,
        **{f"cdf_{probe:g}": 0.02 for probe in PROBES},
    }
    chains = []
    for chain in recorded["chains"]:
        draws = np.fromfile(directory / chain["volume_file"], dtype="<f8")
        if (
            len(draws) != 69632 or not np.all(np.isfinite(draws)) or np.any(draws <= 64.0)
            or chain["attempted"] != len(draws) or not 0 <= chain["accepted"] <= len(draws)
        ):
            raise ValueError(f"invalid volume history at seed {chain['seed']}")
        kept = draws[4096:]
        observables = {
            "mean": kept,
            "variance_about_exact_mean": (kept - exact["mean"]) ** 2,
            **{f"cdf_{probe:g}": (kept <= probe).astype(float) for probe in PROBES},
        }
        chains.append({
            "seed": chain["seed"],
            "acceptance": chain["accepted"] / chain["attempted"],
            "maximum_bond_error": chain["maximum_bond_error"],
            "observables": {
                name: {"estimate": float(np.mean(series)), "ess": effective_sample_size(series)}
                for name, series in observables.items()
            },
        })

    gates = {}
    for name, expected in exact.items():
        estimates = [chain["observables"][name]["estimate"] for chain in chains]
        mean = statistics.mean(estimates)
        half_width = 4.5 * statistics.stdev(estimates) / math.sqrt(len(estimates))
        low, high = mean - half_width, mean + half_width
        allowed_min, allowed_max = expected - tolerance[name], expected + tolerance[name]
        esses = [chain["observables"][name]["ess"] for chain in chains]
        pooled_ess = math.fsum(esses)
        outcome = "inconclusive"
        if min(esses) >= 100 and pooled_ess >= 1000:
            if allowed_min <= low <= high <= allowed_max:
                outcome = "passed"
            elif high < allowed_min or low > allowed_max:
                outcome = "failed"
        gates[name] = {
            "reference": expected,
            "estimate": mean,
            "confidence_interval": [low, high],
            "acceptance_interval": [allowed_min, allowed_max],
            "min_chain_ess": min(esses),
            "pooled_ess": pooled_ess,
            "outcome": outcome,
        }
    bonds_passed = all(chain["maximum_bond_error"] <= 1e-10 for chain in chains)
    outcomes = {gate["outcome"] for gate in gates.values()}
    if not bonds_passed or "failed" in outcomes:
        outcome = "failed"
    elif outcomes == {"passed"}:
        outcome = "passed"
    else:
        outcome = "inconclusive"
    return {"outcome": outcome, "bonds_passed": bonds_passed, "gates": gates, "chains": chains}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("chain_directory", type=Path)
    args = parser.parse_args()
    report = analyze(args.chain_directory)
    print(json.dumps(report, allow_nan=False, indent=2))
    return 0 if report["outcome"] == "passed" else 1


if __name__ == "__main__":
    raise SystemExit(main())
