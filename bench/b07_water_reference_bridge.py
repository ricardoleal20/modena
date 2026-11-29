"""Repeat the aligned neutral-water static comparison on three new geometries."""

import argparse
import hashlib
import json
import math
import os
from pathlib import Path
import random
import shutil
import subprocess

from b07_reference.native import N_TABLE, data_file, section
from b07_reference.records import finite, native_rows
from b07_water_energy_delta import short_range_deltas, single_row


CASES = ((731, 0.12), (732, 0.20), (733, 0.25))
LIMIT = 2e-6


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def translated_fixture(source, seed, amplitude):
    rng = random.Random(seed)
    shifts = [[rng.uniform(-amplitude, amplitude) for _ in range(3)] for _ in range(32)]
    positions = [[x + delta for x, delta in zip(row, shifts[i // 3], strict=True)]
                 for i, row in enumerate(source["positions"])]
    if seed == 733:
        box = [source["cell"][k][k] for k in range(3)]
        pairs = [(i, j) for i in range(0, 96, 3) for j in range(i + 3, 96, 3)]

        def separation(pair):
            i, j = pair
            raw = [b - a for a, b in zip(positions[i], positions[j], strict=True)]
            return [d - length * round(d / length) for d, length in zip(raw, box, strict=True)]

        nearest = min(pairs, key=lambda pair: math.hypot(*separation(pair)))
        delta = separation(nearest)
        distance = math.hypot(*delta)
        for atom in range(nearest[0], nearest[0] + 3):
            positions[atom] = [x + (1 - 2.30 / distance) * d
                               for x, d in zip(positions[atom], delta, strict=True)]
    return {**source, "id": f"water-{seed}", "positions": positions}


def normalized_error(observed, expected):
    return abs(observed - expected) / (1 + abs(expected))


def write_json(path, record):
    path.write_text(json.dumps(record, indent=2, allow_nan=False) + "\n", encoding="utf-8")


def run(epoch, lammps, directory):
    source = epoch / "inputs/interacting32.json"
    modena = epoch / "bin/stress_validation"
    protocol = epoch / "protocol.json"
    parent = json.loads(source.read_text())
    directory.mkdir()
    inputs = directory / "inputs"
    inputs.mkdir()
    table = inputs / "oo.table"
    shutil.copyfile(epoch / "reference/inputs/oo.table", table)
    energies = [float(fields[2]) for line in table.read_text().splitlines()
                if len(fields := line.split()) == 4 and fields[0].isdigit()]
    if len(energies) != N_TABLE:
        raise ValueError("wrong registered Lennard-Jones table length")
    fixtures = [translated_fixture(parent, seed, amplitude) for seed, amplitude in CASES]
    for fixture in fixtures:
        write_json(inputs / f"{fixture['id']}.json", fixture)
        data_file(inputs / f"{fixture['id']}.data", fixture)
    manifest = {"fixture_sha256": {f["id"]: sha(inputs / f"{f['id']}.json") for f in fixtures},
                "lammps_sha256": sha(lammps), "modena_sha256": sha(modena), "protocol_sha256": sha(protocol),
                "table_sha256": sha(table), "normalized_limit": LIMIT, "kspace_accuracy": "1e-11",
                "modena_kcut": 12.0, "seeds_and_translation_amplitudes": CASES}
    write_json(directory / "manifest.json", manifest)

    records = []
    for fixture in fixtures:
        tag = fixture["id"]
        config = {"tag": tag, "producer": tag, "accuracy": "1e-11", "mode": "static",
                  "interval": 1, "dt": 0.005, "steps": 0}
        work = directory / "reference" / tag
        work.mkdir(parents=True)
        deck = work / "native.in"
        deck.write_text(section(fixture, config, inputs), encoding="utf-8")
        with (work / "native.stdout").open("x") as log:
            subprocess.run([str(lammps), "-in", deck.name, "-log", "native.log"], cwd=work,
                           stdout=log, stderr=subprocess.STDOUT, check=True, timeout=120)
        native, = native_rows(directory, config, fixture)
        frame = work / "frame.jsonl"
        frame.write_text(json.dumps(native["frame"]) + "\n", encoding="utf-8")
        output = work / "modena.jsonl"
        env = {**os.environ, "B07_PROTOCOL_SHA256": manifest["protocol_sha256"], "RAYON_NUM_THREADS": "1"}
        subprocess.run([str(modena), "--child", "matched-evaluate", str(epoch), "interacting32",
                        "ewald-12", str(frame), str(output)], env=env, check=True, timeout=120)
        evaluated = single_row(output)
        if evaluated["frame"] != native["frame"]:
            raise ValueError(f"native and MODENA states differ for {tag}")
        if (evaluated["fixture"] != "interacting32" or evaluated["backend"] != "ewald-12"
                or evaluated["reciprocal_cutoff"] != manifest["modena_kcut"]):
            raise ValueError(f"MODENA force model differs for {tag}")
        coulomb, lj_table = short_range_deltas(native["frame"]["positions"], fixture, energies)
        corrected = native["potential_energy"] - coulomb - lj_table
        modena_energy, = finite([evaluated["potential_energy"]], 1)
        row = {"fixture": tag, "native_raw_energy": native["potential_energy"],
               "native_aligned_energy": corrected, "modena_energy": modena_energy,
               "coulomb_approximation": coulomb, "lj_table_approximation": lj_table,
               "unaligned_energy_error": normalized_error(modena_energy, native["potential_energy"]),
               "aligned_energy_error": normalized_error(modena_energy, corrected)}
        for key in ("forces", "conservative_tensor"):
            actual = finite(evaluated[key], len(native[key]))
            row[key + "_maximum_error"] = max(normalized_error(a, b) for a, b in
                                              zip(actual, native[key], strict=True))
        row["passed"] = max(row[k] for k in ("aligned_energy_error", "forces_maximum_error",
                                             "conservative_tensor_maximum_error")) <= LIMIT
        records.append(row)
    write_json(directory / "summary.json", records)
    return int(not all(row["passed"] for row in records))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("epoch", "lammps", "output"):
        parser.add_argument(name, type=Path)
    args = parser.parse_args()
    return run(args.epoch.resolve(strict=True), args.lammps.resolve(strict=True), args.output.resolve())


if __name__ == "__main__":
    raise SystemExit(main())
