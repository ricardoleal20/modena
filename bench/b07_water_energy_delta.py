"""Reconcile archived water energies with the pinned LAMMPS real-space approximations."""

import argparse
import hashlib
import json
import math
from pathlib import Path

from b07_reference.native import N_TABLE, lj
from b07_reference.records import thermo


# LAMMPS revision 9c5ab448c78a14fd534619622162ba418d6a1fb1, ewald_const.h.
ERFC_COEFFICIENTS = (0.254829592, -0.284496736, 1.421413741, -1.453152027, 1.061405429)
FIXTURES = ("interacting32", *(f"interacting32-{seed}" for seed in range(2001, 2005)))


def polynomial_erfc(value):
    t = 1 / (1 + 0.3275911 * value)
    polynomial = 0.0
    for coefficient in reversed(ERFC_COEFFICIENTS):
        polynomial = coefficient + t * polynomial
    return t * polynomial * math.exp(-value * value)


def short_range_deltas(positions, fixture, table_energies):
    cell = [fixture["cell"][k][k] for k in range(3)]
    oxygen_mass = fixture["masses"][0]
    kappa = fixture["kappa"]
    real_cutoff = fixture["real_cutoff"]
    excluded = {(i, j) for i, j, scale in fixture["pair_scales"] if scale == 0.0}
    coulomb, table = [], []
    for i, left in enumerate(positions):
        for j in range(i + 1, len(positions)):
            delta = [a - b for a, b in zip(left, positions[j], strict=True)]
            square = math.fsum((d - l * round(d / l)) ** 2 for d, l in zip(delta, cell, strict=True))
            r = math.sqrt(square)
            if r < real_cutoff:
                x = kappa * r
                q = fixture["charges"][i] * fixture["charges"][j]
                coulomb.append(q / r * (polynomial_erfc(x) - math.erfc(x)))
            if (r < 2.5 and (i, j) not in excluded
                    and fixture["masses"][i] == fixture["masses"][j] == oxygen_mass):
                index = (square - 0.25) * (N_TABLE - 1) / 6
                lo = int(index)
                if not 0 <= index < N_TABLE - 1:
                    raise ValueError("O–O distance outside the registered LJ table")
                tabulated = table_energies[lo] + (index - lo) * (table_energies[lo + 1] - table_energies[lo])
                table.append(tabulated - lj(r)[0])
    return math.fsum(coulomb), math.fsum(table)


def single_row(path):
    row, = path.read_text(encoding="utf-8").splitlines()
    return json.loads(row)


def run(epoch):
    reference = epoch / "reference"
    log = reference / "preflight-water/native.log"
    table = reference / "inputs/oo.table"
    table_energies = [float(fields[2]) for line in table.read_text().splitlines()
                      if len(fields := line.split()) == 4 and fields[0].isdigit()]
    if len(table_energies) != N_TABLE:
        raise ValueError("wrong archived O–O table dimensions")
    rows = []
    geometries = set()
    for fixture_id in FIXTURES:
        fixture = json.loads((epoch / f"inputs/{fixture_id}.json").read_text())
        tag = f"{fixture_id}-r2"
        native, = thermo(log, tag)
        source = single_row(reference / f"{tag}.jsonl")
        geometry = hashlib.sha256(json.dumps(source["positions"], separators=(",", ":")).encode()).hexdigest()
        geometries.add(geometry)
        coulomb, table_delta = short_range_deltas(source["positions"], fixture, table_energies)
        for backend in ("ewald", "ewald-10", "ewald-12"):
            modena = single_row(reference / f"evaluate-{tag}-{backend}.jsonl")
            if modena["frame"]["positions"] != source["positions"]:
                raise ValueError(f"native and MODENA geometry differs for {tag}")
            observed_delta = native["potential_energy"] - modena["potential_energy"]
            rows.append({"fixture": fixture_id, "backend": backend, "geometry_sha256": geometry,
                         "native_minus_modena": observed_delta, "erfc_delta": coulomb,
                         "table_delta": table_delta, "unexplained": observed_delta - coulomb - table_delta})
    return {"native_log_sha256": hashlib.sha256(log.read_bytes()).hexdigest(),
            "lj_table_sha256": hashlib.sha256(table.read_bytes()).hexdigest(),
            "unique_geometries": len(geometries), "rows": rows}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("epoch", type=Path)
    args = parser.parse_args()
    print(json.dumps(run(args.epoch), indent=2, allow_nan=False))


if __name__ == "__main__":
    main()
