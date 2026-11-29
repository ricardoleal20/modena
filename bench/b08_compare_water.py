"""Compare frozen MODENA snapshots with independent OpenMM SPC/E evaluations."""

import argparse
import json
import math
from pathlib import Path

from b08_openmm_water import evaluate_snapshot


def differences(left, right, n_waters):
    delta_energy = left["energy_kcal_mol"] - right["energy_kcal_mol"]
    delta_forces = [
        a - b
        for row_left, row_right in zip(
            left["forces_kcal_mol_angstrom"], right["forces_kcal_mol_angstrom"], strict=True,
        )
        for a, b in zip(row_left, row_right, strict=True)
    ]
    return {
        "signed_energy_kcal_mol": delta_energy,
        "energy_per_water_kcal_mol": abs(delta_energy) / n_waters,
        "force_component_rms_kcal_mol_angstrom": math.sqrt(
            math.fsum(value * value for value in delta_forces) / len(delta_forces)
        ),
        "force_component_max_kcal_mol_angstrom": max(map(abs, delta_forces)),
    }


# Limits are energy per water, force component RMS, force component max,
# and total signed energy difference relative to the base-volume snapshot.
LIMITS = {
    "lj": (1e-10, 1e-10, 1e-9, 1e-8),
    "direct_convergence": (2e-7, 2e-6, 2e-5, 2e-5),
    "openmm_convergence": (2e-5, 4e-4, 3e-3, 0.002),
    "direct_vs_openmm": (4e-5, 7e-4, 5e-3, 0.004),
    "spme_12_vs_openmm": (3e-4, 0.015, 0.075, 0.03),
}


def compare(native):
    snapshots = {}
    for snapshot in native["snapshots"]:
        positions = snapshot["positions_angstrom"]
        n_waters = len(positions) // 3
        reference = {
            str(grid): evaluate_snapshot(
                snapshot["cell_angstrom"],
                positions,
                native["cutoff_angstrom"],
                native["kappa_inv_angstrom"],
                [grid] * 3,
            )
            for grid in (48, 64, 80)
        }
        ref = reference["80"]["terms"]
        co = {
            (row["method"], row["kspace_cutoff_inv_angstrom"]): row["result"]
            for row in snapshot["coulomb"]
        }
        pairs = {
            "lj": (snapshot["lj"], ref["lj"]),
            "direct_convergence": (co["direct", 7.0], co["direct", 8.0]),
            "openmm_convergence": (reference["64"]["terms"]["coulomb"], ref["coulomb"]),
            "direct_vs_openmm": (co["direct", 8.0], ref["coulomb"]),
            "spme_6_vs_openmm": (co["spme", 6.0], ref["coulomb"]),
            "spme_12_vs_openmm": (co["spme", 12.0], ref["coulomb"]),
        }
        snapshots[snapshot["name"]] = {
            "reference": reference,
            "differences": {name: differences(*pair, n_waters) for name, pair in pairs.items()},
        }

    base = snapshots["base"]["differences"]
    gates = {}
    for row in snapshots.values():
        for name, values in row["differences"].items():
            volume_energy = abs(
                values["signed_energy_kcal_mol"] - base[name]["signed_energy_kcal_mol"]
            )
            values["volume_energy_error_kcal_mol"] = volume_energy
    for name, limits in LIMITS.items():
        metrics = (
            "energy_per_water_kcal_mol",
            "force_component_rms_kcal_mol_angstrom",
            "force_component_max_kcal_mol_angstrom",
            "volume_energy_error_kcal_mol",
        )
        maxima = {
            metric: max(row["differences"][name][metric] for row in snapshots.values())
            for metric in metrics
        }
        gates[name] = {
            "maxima": maxima,
            "limits": dict(zip(metrics, limits, strict=True)),
            "passed": all(value <= limit for value, limit in zip(maxima.values(), limits, strict=True)),
        }
    return {"passed": all(gate["passed"] for gate in gates.values()), "gates": gates, "snapshots": snapshots}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("native_snapshot_results", type=Path)
    args = parser.parse_args()
    native = json.loads(args.native_snapshot_results.read_text(encoding="utf-8"))
    report = compare(native)
    print(json.dumps(report, allow_nan=False))
    return 0 if report["passed"] else 1


if __name__ == "__main__":
    raise SystemExit(main())
