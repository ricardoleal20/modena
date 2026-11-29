"""Check the combined FCC Al settings and finite-difference DFT observables."""

import argparse
from concurrent.futures import ThreadPoolExecutor
from dataclasses import asdict
import json
from pathlib import Path

from b10_qe_reference import (
    AL_PSEUDO_SHA256, EV_PER_ANGSTROM3_TO_GPA, STRUCTURES, Settings,
    convergence, run_case, sha256,
)

CANDIDATE = Settings(45, 360, 8, 1e-8)
DIFFERENCE = Settings(45, 360, 8, 1e-10)
FORCE_STEPS = (0.005, 0.0025)
STRAIN_STEPS = (0.002, 0.001)
FORCE_LIMIT = 0.003
STRESS_LIMIT = 0.08
PERTURBED = "shear_displaced"


def differentiate_structure(structure, axis, direction, increment):
    cell, positions = structure
    change = increment * direction
    if axis == "force_x":
        x, y, z = positions[0]
        return cell, ((x + change, y, z), *positions[1:])
    scaled_cell = tuple((x * (1 + change), y, z) for x, y, z in cell)
    scaled_positions = tuple((x * (1 + change), y, z) for x, y, z in positions)
    return scaled_cell, scaled_positions


def run(binary, pseudo, reference_path, directory):
    references = json.loads(reference_path.read_text(encoding="utf-8"))
    cases = {
        f"{family}/combined": (family, "combined", CANDIDATE, None) for family in STRUCTURES
    }
    cases[f"{PERTURBED}/derivative_center"] = (PERTURBED, "derivative_center", DIFFERENCE, None)
    for axis, steps in (("force_x", FORCE_STEPS), ("strain_xx", STRAIN_STEPS)):
        for index, step in enumerate(steps):
            for side, sign in (("plus", 1), ("minus", -1)):
                name = f"{axis}_{index}_{side}"
                geometry = differentiate_structure(STRUCTURES[PERTURBED], axis, sign, step)
                cases[f"{PERTURBED}/{name}"] = (PERTURBED, name, DIFFERENCE, geometry)

    directory.mkdir()
    manifest = {
        "candidate": asdict(CANDIDATE), "finite_difference": asdict(DIFFERENCE),
        "force_steps_angstrom": FORCE_STEPS, "strain_steps": STRAIN_STEPS,
        "maximum_force_difference_ev_per_angstrom": FORCE_LIMIT,
        "maximum_stress_difference_gpa": STRESS_LIMIT,
        "references_sha256": sha256(reference_path),
        "pw_x_sha256": sha256(binary), "pseudopotential_sha256": sha256(pseudo),
        "structures": STRUCTURES, "cases": cases,
    }
    (directory / "manifest.json").write_text(json.dumps(manifest, indent=2, default=asdict))
    with ThreadPoolExecutor(max_workers=2) as executor:
        results = {}
        futures = {
            key: executor.submit(run_case, binary, pseudo, directory, family, name, setting, 1200,
                                 structure=structure)
            for key, (family, name, setting, structure) in cases.items()
        }
        for key, future in futures.items():
            _, _, result = future.result()
            results[key] = result
            print(f"{key}: {'failed' if 'failure' in result else 'finished'}", flush=True)
    (directory / "results.json").write_text(json.dumps(results, indent=2, allow_nan=False))
    if any("failure" in row for row in results.values()):
        return 1

    combined = convergence({
        family: {"high": references[family]["high"], "combined": results[f"{family}/combined"]}
        for family in STRUCTURES
    })
    central = results[f"{PERTURBED}/derivative_center"]
    expected_force = central["forces_ev_per_angstrom"][0][0]
    expected_stress = central["stress_gpa_tensile_positive"][0][0]
    derivatives = {}
    for axis, steps, scale, expected, limit in (
        ("force_x", FORCE_STEPS, -1.0, expected_force, FORCE_LIMIT),
        ("strain_xx", STRAIN_STEPS, EV_PER_ANGSTROM3_TO_GPA / 4.05**3, expected_stress, STRESS_LIMIT),
    ):
        estimates = []
        for index, increment in enumerate(steps):
            plus = results[f"{PERTURBED}/{axis}_{index}_plus"]["free_energy_ev"]
            minus = results[f"{PERTURBED}/{axis}_{index}_minus"]["free_energy_ev"]
            estimates.append(scale * (plus - minus) / (2 * increment))
        derivatives[axis] = {
            "measured": expected, "finite_difference": estimates, "limit": limit,
            "passed": all(abs(value - expected) <= limit for value in estimates),
        }
    passed = all(row["passed"] for row in derivatives.values()) and all(
        row["combined"]["outcome"] == "passed" for row in combined["comparisons"].values()
    )
    report = {"combined": combined, "derivatives": derivatives, "passed": passed}
    (directory / "verification.json").write_text(json.dumps(report, indent=2, allow_nan=False))
    return int(not passed)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("pw_x", "pseudopotential", "reference_results", "output_directory"):
        parser.add_argument(name, type=Path)
    args = parser.parse_args()
    binary, pseudo, reference, output = (
        args.pw_x.resolve(strict=True), args.pseudopotential.resolve(strict=True),
        args.reference_results.resolve(strict=True), args.output_directory.resolve(),
    )
    if sha256(pseudo) != AL_PSEUDO_SHA256:
        raise ValueError("pseudopotential does not match the frozen SSSP aluminium file")
    return run(binary, pseudo, reference, output)


if __name__ == "__main__":
    raise SystemExit(main())
