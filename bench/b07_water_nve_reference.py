"""Compare B07's neutral-water NVE pressure windows after matching the force model."""

import argparse
from itertools import zip_longest
import json
import os
from pathlib import Path
import subprocess

from b07_pressure_reference import nve
from b07_reference.native import N_TABLE, data_file, section
from b07_reference.records import finite, native_rows, reciprocal_settings
from b07_water_energy_delta import short_range_deltas
from b07_water_reference_bridge import LIMIT, normalized_error, sha, write_json


FIXTURE = "interacting32"
RUNG_STEPS = (200, 400, 800, 1600)
ACCURACY = "1e-11"


def match_frames(native, evaluated, fixture, table_energies, backend="ewald"):
    maxima = {key: 0.0 for key in ("raw_energy", "aligned_energy", "forces", "conservative_tensor")}
    mesh = None
    for a, b in zip_longest(native, evaluated):
        if a is None or b is None or a["frame"] != b["frame"]:
            raise ValueError("native and MODENA snapshot states differ")
        if (b["fixture"] != FIXTURE or b["backend"] != backend
                or b["reciprocal_cutoff"] != fixture["reciprocal_cutoff"]):
            raise ValueError("MODENA snapshot uses a different force model")
        grid = b["spme_mesh"]
        if backend == "spme":
            if (not isinstance(grid, list) or len(grid) != 3 or any(type(n) is not int or n <= 0 for n in grid)
                    or (mesh is not None and grid != mesh)):
                raise ValueError("invalid mesh for the fixed SPME cell")
            mesh = grid
        elif grid is not None:
            raise ValueError("unexpected mesh in direct Ewald output")
        coulomb, lj_table = short_range_deltas(a["frame"]["positions"], fixture, table_energies)
        raw = a["potential_energy"]
        energy, = finite([b["potential_energy"]], 1)
        maxima["raw_energy"] = max(maxima["raw_energy"], normalized_error(energy, raw))
        aligned = normalized_error(energy, raw - coulomb - lj_table)
        maxima["aligned_energy"] = max(maxima["aligned_energy"], aligned)
        for key in ("forces", "conservative_tensor"):
            error = max(normalized_error(x, y) for x, y in zip(finite(b[key], len(a[key])), a[key], strict=True))
            maxima[key] = max(maxima[key], error)
    maxima["passed"] = all(maxima[key] <= LIMIT for key in ("aligned_energy", "forces", "conservative_tensor"))
    if mesh is not None:
        maxima["spme_mesh"] = mesh
    return maxima


def run(epoch, lammps, directory, backend):
    source = epoch / "inputs" / f"{FIXTURE}.json"
    fixture = json.loads(source.read_text(encoding="utf-8"))
    protocol = epoch / "protocol.json"
    registered = json.loads(protocol.read_text(encoding="utf-8"))["fixtures"]
    if [value for value in registered if value["id"] == FIXTURE] != [fixture]:
        raise ValueError("native fixture differs from the frozen MODENA protocol")
    protocol_hash = sha(protocol)
    modena = epoch / "bin/stress_validation"
    archive_roster = json.loads((epoch / "inputs/roster.json").read_text(encoding="utf-8"))
    roster = [r for r in archive_roster if not r["seed"] and r["backend"] == backend]
    if [(r["fixture"], r["steps"], r["dt"], r["interval"], r["burn_steps"]) for r in roster] != [
        (FIXTURE, steps, 2.0 / steps, 1, 0) for steps in RUNG_STEPS
    ]:
        raise ValueError("unexpected neutral-water NVE roster")
    inputs = directory / "inputs"
    inputs.mkdir(parents=True)
    table = epoch / "reference/inputs/oo.table"
    (inputs / table.name).symlink_to(table)
    table_energies = [float(row[2]) for line in table.read_text(encoding="utf-8").splitlines()
                      if len(row := line.split()) == 4 and row[0].isdigit()]
    finite(table_energies, N_TABLE)
    data_file(inputs / f"{FIXTURE}.data", fixture)
    sections = {}
    for row in roster:
        tag = row["id"].replace("spme-", "ewald-")
        sections[tag] = {**row, "tag": tag, "producer": tag, "mode": "nve", "accuracy": ACCURACY}
    write_json(directory / "manifest.json", {
        "protocol_sha256": protocol_hash, "fixture_sha256": sha(source), "lj_table_sha256": sha(table),
        "lammps_sha256": sha(lammps), "modena_sha256": sha(modena),
        "match_limit": LIMIT, "sections": sections, "backend": backend,
    })
    env = {**os.environ, "B07_PROTOCOL_SHA256": protocol_hash, "RAYON_NUM_THREADS": "1"}
    matches = {}
    for tag, config in sections.items():
        work = directory / "reference" / tag
        work.mkdir(parents=True)
        deck = work / "native.in"
        deck.write_text(section(fixture, config, inputs), encoding="utf-8")
        with (work / "native.stdout").open("x") as log:
            subprocess.run([str(lammps), "-in", deck.name, "-log", "native.log"], cwd=work,
                           stdout=log, stderr=subprocess.STDOUT, check=True, timeout=120)
        frame_file = work / "frames.jsonl"
        with frame_file.open("x", encoding="utf-8") as frames:
            for row in native_rows(directory, config, fixture):
                frames.write(json.dumps(row["frame"], allow_nan=False) + "\n")
        output = work / "modena-matched.jsonl"
        subprocess.run([str(modena), "--child", "matched-evaluate", str(epoch), FIXTURE,
                        backend, str(frame_file), str(output)], env=env, check=True, timeout=300)
        with output.open(encoding="utf-8") as rows:
            matches[tag] = match_frames(native_rows(directory, config, fixture), map(json.loads, rows),
                                        fixture, table_energies, backend)
        matches[tag]["native_reciprocal"] = reciprocal_settings(work / "native.log", tag)
        print(f"{tag}: snapshot {'passed' if matches[tag]['passed'] else 'failed'}", flush=True)
    write_json(directory / "matched.json", matches)
    if not all(row["passed"] for row in matches.values()):
        return 1

    for row in roster:
        tag = row["id"]
        output = directory / "reference" / f"trajectory-{tag}.jsonl"
        subprocess.run([str(modena), "--child", "matched-trajectory", str(epoch), tag, str(output)],
                       env=env, check=True, timeout=300)
    gates, detail = nve(directory, {"sections": sections}, {FIXTURE: fixture}, roster, backend)
    write_json(directory / "summary.json", {"gates": gates, "continuum": detail})
    return int(any(gate["status"] != "Passed" for gate in gates))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("epoch", "lammps", "output"):
        parser.add_argument(name, type=Path)
    parser.add_argument("--backend", choices=("ewald", "spme"), default="ewald")
    args = parser.parse_args()
    return run(args.epoch.resolve(strict=True), args.lammps.resolve(strict=True), args.output.resolve(),
               args.backend)


if __name__ == "__main__":
    raise SystemExit(main())
