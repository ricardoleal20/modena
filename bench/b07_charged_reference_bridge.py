"""Compare charged-pair virial conventions against LAMMPS on six new snapshots."""

import argparse
import json
import math
import os
from pathlib import Path
import subprocess

from b07_reference.native import data_file, section
from b07_reference.records import finite, native_rows
from b07_water_energy_delta import single_row
from b07_water_reference_bridge import LIMIT, normalized_error, sha, write_json


DISTANCES = {"pair-charge": (2.05, 2.65), "pair-excluded-in": (1.65, 1.90),
             "pair-excluded-out": (4.1, 4.1)}
ORIENTATIONS = (((3.0, 5.0, 7.0), (2, -1, 2)), ((10.9, 4.4, 2.3), (2, 2, -1)))


def variant(fixture, index):
    start, direction = ORIENTATIONS[index]
    distance = DISTANCES[fixture["id"]][index]
    end = [x + d * distance / 3 for x, d in zip(start, direction, strict=True)]
    return {**fixture, "positions": [list(start), end]}


def compare(native, modena, fixture):
    if modena["frame"] != native["frame"] or modena["fixture"] != fixture["id"]:
        raise ValueError("native and MODENA state identities differ")
    if (modena["backend"] != "ewald-12" or modena["reciprocal_cutoff"] != 12.0
            or modena["spme_mesh"] is not None):
        raise ValueError("unexpected MODENA force model")
    charge = math.fsum(fixture["charges"])
    volume = math.prod(fixture["cell"][i][i] for i in range(3))
    background = -math.pi * charge**2 / (2 * fixture["kappa"]**2 * volume)
    virial = finite(modena["conservative_tensor"], 6)
    native_virial = native["conservative_tensor"]
    aligned = [value + background if i < 3 else value for i, value in enumerate(native_virial)]
    forces = finite(modena["forces"], 6)
    energy, = finite([modena["potential_energy"]], 1)
    result = {
        "background_diagonal": background,
        "energy": normalized_error(energy, native["potential_energy"]),
        "force": max(normalized_error(x, y) for x, y in zip(forces, native["forces"], strict=True)),
        "virial_raw": max(normalized_error(x, y) for x, y in zip(virial, native_virial, strict=True)),
        "virial_aligned": max(normalized_error(x, y) for x, y in zip(virial, aligned, strict=True)),
    }
    result["passed"] = max(result[field] for field in ("energy", "force", "virial_aligned")) <= LIMIT
    return result


def run(epoch, lammps, directory):
    protocol = epoch / "protocol.json"
    registered = {fixture["id"]: fixture for fixture in json.loads(protocol.read_text())["fixtures"]}
    variants = {f"{name}-{index + 1}": variant(registered[name], index)
                for name in DISTANCES for index in range(len(ORIENTATIONS))}
    modena = epoch / "bin/stress_validation"
    tables = {name: epoch / "reference" / "inputs" / name for name in ("oo.table", "outside.table")}
    directory.mkdir()
    manifest = {"native_tolerance": "1e-11", "normalized_limit": LIMIT, "modena_kcut": 12.0,
                "protocol_sha256": sha(protocol), "lammps_sha256": sha(lammps), "modena_sha256": sha(modena),
                "table_sha256": {name: sha(table) for name, table in tables.items()}, "snapshots": variants}
    write_json(directory / "manifest.json", manifest)
    env = {**os.environ, "B07_PROTOCOL_SHA256": manifest["protocol_sha256"], "RAYON_NUM_THREADS": "1"}
    results = {}
    for tag, fixture in variants.items():
        folder = directory / "reference" / tag
        inputs = folder / "inputs"
        inputs.mkdir(parents=True)
        for name, path in tables.items():
            (inputs / name).symlink_to(path)
        data_file(inputs / f"{fixture['id']}.data", fixture)
        config = {"tag": tag, "producer": tag, "accuracy": manifest["native_tolerance"],
                  "mode": "snapshot", "interval": 1, "dt": 0.005, "steps": 0}
        deck = folder / "native.in"
        deck.write_text(section(fixture, config, inputs), encoding="utf-8")
        with (folder / "native.stdout").open("x") as log:
            subprocess.run([str(lammps), "-in", deck.name, "-log", "native.log"], cwd=folder,
                           stdout=log, stderr=subprocess.STDOUT, check=True, timeout=120)
        native, = native_rows(directory, config, fixture)
        frame = folder / "frame.jsonl"
        frame.write_text(json.dumps(native["frame"], allow_nan=False) + "\n", encoding="utf-8")
        output = folder / "modena.jsonl"
        subprocess.run([str(modena), "--child", "matched-evaluate", str(epoch), fixture["id"],
                        "ewald-12", str(frame), str(output)], env=env, check=True, timeout=120)
        results[tag] = compare(native, single_row(output), fixture)
    write_json(directory / "summary.json", results)
    return int(not all(result["passed"] for result in results.values()))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("epoch", "lammps", "output"):
        parser.add_argument(name, type=Path)
    args = parser.parse_args()
    return run(args.epoch.resolve(strict=True), args.lammps.resolve(strict=True), args.output.resolve())


if __name__ == "__main__":
    raise SystemExit(main())
