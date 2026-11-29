"""Run and analyze the registered 64-water B08 density and RDF comparison."""

import argparse
from concurrent.futures import ThreadPoolExecutor
from dataclasses import asdict, dataclass
import hashlib
import json
import math
import os
from pathlib import Path
import statistics
import subprocess
import sys

import numpy as np

from b08_analyze_ideal import effective_sample_size
from b08_liquid_pilot import MASS_DENSITY_NUMERATOR, Protocol, WATERS, maximum_bond_error, run_native, run_openmm

TIMESTEPS_PS = (0.0005, 0.00025)
SAMPLE_PS = 0.05
RDF_EDGES = np.linspace(0.0, 5.4, 109)
RDF_CENTERS = (RDF_EDGES[:-1] + RDF_EDGES[1:]) / 2
RDF_REGION = RDF_CENTERS >= 2.2
PAIR_I, PAIR_J = np.triu_indices(WATERS, k=1)
LIMITS = {"density_g_cm3": 0.03, "coordination": 0.25, "rdf_rms": 0.15}


@dataclass(frozen=True)
class Campaign:
    burn_ps: float
    production_ps: float
    move_ps: float
    seeds: tuple[int, ...]
    parallel_cases: int


CAMPAIGNS = {
    "baseline": Campaign(5.0, 15.0, 0.01, (611, 612, 613, 614), 2),
    "extended": Campaign(10.0, 50.0, 0.005, (715, 716, 717, 718), 3),
}


def registered_protocol(dt, seed, short, campaign, platform):
    duration = 0.1 if short else campaign.burn_ps + campaign.production_ps
    return Protocol(
        dt_ps=dt, seed=seed, steps=round(duration / dt),
        move_every=round(campaign.move_ps / dt), sample_every=round(SAMPLE_PS / dt),
        kspace_cutoff=5.0, native_timeout_seconds=10_800, openmm_platform=platform,
    )


def observables(positions, volumes):
    volume = np.asarray(volumes)
    edges = np.cbrt(volume)
    if (np.any(edges <= 11.0) or positions.shape != (len(volume), WATERS, 3)
            or not np.all(np.isfinite(positions)) or not np.all(np.isfinite(edges))):
        raise ValueError("cells outside the registered domain or frames misaligned")
    delta = positions[:, PAIR_I] - positions[:, PAIR_J]
    delta -= edges[:, None, None] * np.rint(delta / edges[:, None, None])
    distances = np.linalg.norm(delta, axis=2)
    histogram = np.array([np.histogram(row, RDF_EDGES)[0] for row in distances])
    shells = (4.0 / 3.0) * math.pi * np.diff(RDF_EDGES**3)
    return {
        "density_g_cm3": MASS_DENSITY_NUMERATOR / volume,
        "coordination": 2.0 * np.count_nonzero(distances < 3.35, axis=1) / WATERS,
        "rdf": histogram * volume[:, None] / (len(PAIR_I) * shells),
    }


def run_pair(binary, directory, cfg):
    directory.mkdir()
    frames, native_volumes, native_wall, native_bonds = run_native(binary, directory, cfg)
    volumes, coordinates, reference_bonds = run_openmm(frames[0], native_volumes[0], cfg)
    reference_positions = 10 * coordinates
    np.savez_compressed(
        directory / "samples.npz",
        step=list(native_volumes),
        modena_volume=list(native_volumes.values()),
        modena_oxygen=np.asarray(frames)[:, ::3, :],
        openmm_volume=volumes,
        openmm_oxygen=reference_positions[:, :, 0, :],
        openmm_positions=reference_positions,
    )
    record = {
        "settings": asdict(cfg),
        "maximum_bond_error_angstrom": {"modena": native_bonds, "openmm": reference_bonds},
        "openmm_positions_archived": True,
        "native_wall_seconds": native_wall,
    }
    (directory / "pair.json").write_text(json.dumps(record, indent=2, allow_nan=False))
    return int(max(native_bonds, reference_bonds) > 1e-6)


def interval(values):
    estimate = statistics.mean(values)
    margin = 4.5 * statistics.stdev(values) / math.sqrt(len(values))
    return [estimate - margin, estimate + margin]


def agreement(low, high, limit):
    if max(abs(low), abs(high)) <= limit:
        return "passed"
    if high < -limit or low > limit:
        return "failed"
    return "inconclusive"


def compare(left, right):
    result = {}
    for name in ("density_g_cm3", "coordination"):
        values = [a[name] - b[name] for a, b in zip(left, right, strict=True)]
        low, high = interval(values)
        result[name] = {"difference_interval": [low, high], "outcome": agreement(low, high, LIMITS[name])}
    values = [
        float(np.sqrt(np.mean((a["rdf"][RDF_REGION] - b["rdf"][RDF_REGION]) ** 2)))
        for a, b in zip(left, right, strict=True)
    ]
    low, high = interval(values)
    result["rdf_rms"] = {
        "seedwise_rms_interval": [max(0.0, low), high],
        "outcome": agreement(max(0.0, low), high, LIMITS["rdf_rms"]),
    }
    return result


def verify_reference_bonds(data, pair):
    if "openmm_positions" not in data and not pair.get("openmm_positions_archived", False):
        return
    positions = data["openmm_positions"]
    volumes = data["openmm_volume"]
    if (positions.shape != (len(data["step"]), WATERS, 3, 3)
            or not np.array_equal(positions[:, :, 0, :], data["openmm_oxygen"])):
        raise ValueError("archived reference atoms and oxygen samples differ")
    maximum = max(maximum_bond_error(frame, math.cbrt(volume))
                  for frame, volume in zip(positions, volumes, strict=True))
    if maximum > 1e-6 or not math.isclose(maximum, pair["maximum_bond_error_angstrom"]["openmm"],
                                         rel_tol=0.0, abs_tol=1e-12):
        raise ValueError("archived OpenMM bond error differs from the run record")


def analyze(directory, campaign):
    cells = {}
    estimates = {}
    stationarity = {}
    for dt in TIMESTEPS_PS:
        timestep = f"dt-{dt:g}"
        cells[timestep] = {"modena": [], "openmm": []}
        for seed in campaign.seeds:
            case = directory / timestep / str(seed)
            pair = json.loads((case / "pair.json").read_text())
            bond_errors = pair["maximum_bond_error_angstrom"]
            if set(bond_errors) != {"modena", "openmm"} or not all(0.0 <= error <= 1e-6
                                                                for error in bond_errors.values()):
                raise ValueError(f"bond tolerance exceeded in {case}")
            with np.load(case / "samples.npz") as data:
                verify_reference_bonds(data, pair)
                steps = data["step"]
                first = round(campaign.burn_ps / dt)
                kept = steps >= first
                assert np.count_nonzero(kept) == round(campaign.production_ps / SAMPLE_PS) + 1
                for engine in ("modena", "openmm"):
                    obs = observables(data[f"{engine}_oxygen"][kept], data[f"{engine}_volume"][kept])
                    summary = {name: np.mean(values, axis=0) for name, values in obs.items()}
                    ess = {name: effective_sample_size(obs[name]) for name in ("density_g_cm3", "coordination")}
                    summary["ess"] = ess
                    midpoint = len(obs["density_g_cm3"]) // 2
                    summary["half_window_differences"] = {
                        name: float(np.mean(values[midpoint:]) - np.mean(values[:midpoint]))
                        for name, values in obs.items() if name in ess
                    }
                    cells[timestep][engine].append(summary)
        estimates[timestep] = {
            engine: [dict(row, rdf=row["rdf"].tolist()) for row in rows]
            for engine, rows in cells[timestep].items()
        }
        for engine, rows in cells[timestep].items():
            for name in ("density_g_cm3", "coordination"):
                low, high = interval([row["half_window_differences"][name] for row in rows])
                stationarity[f"{timestep}/{engine}/{name}"] = {
                    "difference_interval": [low, high], "outcome": agreement(low, high, LIMITS[name]),
                }
    engine_cases = [cells[f"dt-{dt:g}"] for dt in TIMESTEPS_PS]
    comparisons = {
        **{f"engines_at_{dt:g}": compare(case["modena"], case["openmm"])
           for dt, case in zip(TIMESTEPS_PS, engine_cases, strict=True)},
        **{f"timesteps_in_{engine}": compare(engine_cases[0][engine], engine_cases[1][engine])
           for engine in ("modena", "openmm")},
    }
    sampling_ok = all(
        min(row["ess"].values()) >= 20
        for case in engine_cases for rows in case.values() for row in rows
    )
    outcomes = {gate["outcome"] for case in comparisons.values() for gate in case.values()}
    stable = all(gate["outcome"] == "passed" for gate in stationarity.values())
    outcome = "inconclusive"
    if sampling_ok and stable:
        if outcomes == {"passed"}:
            outcome = "passed"
        elif "failed" in outcomes:
            outcome = "failed"
    return {
        "outcome": outcome,
        "all_scalar_ess_at_least_20": sampling_ok, "limits": LIMITS,
        "rdf_centers_angstrom": RDF_CENTERS.tolist(),
        "seed_estimates": estimates, "comparisons": comparisons, "stationarity": stationarity,
    }


def launch(binary, directory, short, profile, platform):
    import openmm

    directory.mkdir()
    campaign = CAMPAIGNS[profile]
    dts = TIMESTEPS_PS[:1] if short else TIMESTEPS_PS
    seeds = campaign.seeds[:1] if short else campaign.seeds
    cases = [(dt, seed, directory / f"dt-{dt:g}" / str(seed)) for dt in dts for seed in seeds]
    with binary.open("rb") as stream:
        binary_sha = hashlib.file_digest(stream, "sha256").hexdigest()
    manifest = {
        "preflight_only": short, "profile": profile, "burn_ps": campaign.burn_ps,
        "production_ps": campaign.production_ps, "move_ps": campaign.move_ps,
        "sample_ps": SAMPLE_PS, "limits": LIMITS,
        "modena_binary_sha256": binary_sha, "openmm_version": openmm.Platform.getOpenMMVersion(),
        "numpy_version": np.__version__, "openmm_platform": platform, "parallel_cases": campaign.parallel_cases,
        "rdf_edges_angstrom": RDF_EDGES.tolist(),
        "cases": [asdict(registered_protocol(dt, seed, short, campaign, platform)) for dt, seed, _ in cases],
    }
    (directory / "manifest.json").write_text(json.dumps(manifest, indent=2))

    def worker(case):
        dt, seed, path = case
        path.parent.mkdir(parents=True, exist_ok=True)
        with path.with_suffix(".log").open("xb") as log:
            result = subprocess.run(
                [sys.executable, "-B", str(Path(__file__).resolve()), str(binary), str(path),
                 "--case", str(dt), str(seed), "--profile", profile, "--openmm-platform", platform,
                 *(["--preflight"] if short else [])],
                stdout=log, stderr=subprocess.STDOUT,
                env={**os.environ, "OPENMM_CPU_THREADS": "1"},
            )
        return dt, seed, result.returncode

    with ThreadPoolExecutor(max_workers=campaign.parallel_cases) as executor:
        status = list(executor.map(worker, cases))
    (directory / "status.json").write_text(json.dumps(status, indent=2))
    if any(code for _, _, code in status):
        return 1
    if not short:
        report = analyze(directory, campaign)
        (directory / "analysis.json").write_text(json.dumps(report, indent=2, allow_nan=False))
        return int(report["outcome"] != "passed")
    return 0


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("binary", type=Path)
    parser.add_argument("directory", type=Path)
    parser.add_argument("--preflight", action="store_true")
    parser.add_argument("--case", nargs=2, metavar=("TIMESTEP", "SEED"))
    parser.add_argument("--profile", choices=CAMPAIGNS, default="baseline")
    parser.add_argument("--openmm-platform", choices=("Reference", "CPU"), default="Reference")
    args = parser.parse_args()
    binary, directory = args.binary.resolve(strict=True), args.directory.resolve()
    if args.case:
        dt, seed = float(args.case[0]), int(args.case[1])
        cfg = registered_protocol(dt, seed, args.preflight, CAMPAIGNS[args.profile], args.openmm_platform)
        return run_pair(binary, directory, cfg)
    return launch(binary, directory, args.preflight, args.profile, args.openmm_platform)


if __name__ == "__main__":
    raise SystemExit(main())
