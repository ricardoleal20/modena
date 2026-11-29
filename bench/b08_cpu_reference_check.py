"""Check OpenMM CPU against Reference for the longer B08 liquid campaign."""

import argparse
from dataclasses import replace
import json
import math
from pathlib import Path
import time

from b08_compare_water import LIMITS, differences
from b08_liquid_pilot import CUTOFF, KAPPA, Protocol, WATERS, run_openmm
from b08_openmm_water import evaluate_snapshot


def snapshots(directory):
    for dt, seed, indices in (("0.0005", 611, (0, 100, 300)), ("0.00025", 614, (100, 300))):
        case = directory / f"dt-{dt}" / str(seed)
        xyz = (case / "positions.xyz").read_text().splitlines()
        pressure = [json.loads(line) for line in (case / "pressure.jsonl").read_text().splitlines()]
        atoms = 3 * WATERS
        for index in indices:
            offset = index * (atoms + 2)
            if int(xyz[offset]) != atoms or xyz[offset + 1].split()[0] != f"step={pressure[index]['step']}":
                raise ValueError(f"misaligned archived snapshot {case} frame {index}")
            positions = [[float(value) for value in line.split()[1:]]
                         for line in xyz[offset + 2:offset + 2 + atoms]]
            yield dt, seed, index, positions, pressure[index]["endpoint"]["volume"]


def check(directory):
    records = []
    base = {}
    first = None
    for dt, seed, frame, positions, volume in snapshots(directory):
        first = first or (positions, volume)
        args = ([math.cbrt(volume)] * 3, positions, CUTOFF, KAPPA, [80] * 3)
        ref = evaluate_snapshot(*args, platform_name="Reference")["terms"]
        cpu = evaluate_snapshot(*args, platform_name="CPU")["terms"]
        values = {}
        for term in ref:
            values[term] = differences(cpu[term], ref[term], WATERS)
            base.setdefault(term, values[term]["signed_energy_kcal_mol"])
            values[term]["volume_energy_error_kcal_mol"] = abs(
                values[term]["signed_energy_kcal_mol"] - base[term]
            )
        records.append({"timestep_ps": dt, "seed": seed, "frame": frame, "volume_angstrom3": volume,
                        "terms": values})
    metrics = ("energy_per_water_kcal_mol", "force_component_rms_kcal_mol_angstrom",
               "force_component_max_kcal_mol_angstrom", "volume_energy_error_kcal_mol")
    precision_ok = all(all(record["terms"][term][key] <= limit
                           for key, limit in zip(metrics, LIMITS["openmm_convergence"], strict=True))
                       for record in records for term in record["terms"])
    pilots = {}
    protocol = Protocol(dt_ps=0.00025, seed=715, steps=400, move_every=20, sample_every=40)
    positions, volume = first
    for platform in ("Reference", "CPU"):
        start = time.perf_counter()
        volumes, _, error = run_openmm(positions, volume, replace(protocol, openmm_platform=platform))
        pilots[platform] = {"wall_seconds": time.perf_counter() - start,
                            "samples": len(volumes), "maximum_bond_error_angstrom": error}
    return {"passed": bool(precision_ok and all(row["maximum_bond_error_angstrom"] <= 1e-6
                                               for row in pilots.values())),
            "snapshot_differences": records, "pilot_runs": pilots}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("campaign", type=Path)
    args = parser.parse_args()
    result = check(args.campaign)
    print(json.dumps(result, indent=2, allow_nan=False))
    return int(not result["passed"])


if __name__ == "__main__":
    raise SystemExit(main())
