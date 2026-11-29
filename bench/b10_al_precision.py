"""Isolate the basis and k-grid sensitivities on the three frozen FCC Al controls."""

import argparse
from concurrent.futures import ThreadPoolExecutor
from dataclasses import asdict
import json
from pathlib import Path

from b10_al_dataset import cases, geometry_hash
from b10_qe_reference import AL_PSEUDO_SHA256, SETTINGS, Settings, convergence, run_case, sha256


SWEEP = {
    "mesh_12": Settings(60, 480, 12, 1e-10),
    "basis_75": Settings(75, 600, 10, 1e-10),
}
MESH_REFINEMENT = {
    "mesh_14": Settings(60, 480, 14, 1e-10),
    "mesh_16": Settings(60, 480, 16, 1e-10),
}
MESH_CHECK = {"mesh_18": Settings(60, 480, 18, 1e-10)}
VALIDATION_SEEDS = {308, 401, 404}


def write_json(directory, filename, value):
    (directory / filename).write_text(json.dumps(value, indent=2, allow_nan=False) + "\n",
                                      encoding="utf-8")


def run(dataset, binary, pseudo, output, workers, finer_than=None):
    if sha256(pseudo) != AL_PSEUDO_SHA256:
        raise ValueError("pseudopotential does not match the frozen SSSP aluminium file")
    manifest_file = dataset / "manifest.json"
    dataset_manifest = json.loads(manifest_file.read_text(encoding="utf-8"))
    if sha256(binary) != dataset_manifest["pw_x_sha256"]:
        raise ValueError("PWscf binary differs from the original label campaign")
    labels_file = dataset / "labels.json"
    labels = json.loads(labels_file.read_text(encoding="utf-8"))
    controls = {case.identifier: case.geometry() for case in cases() if case.seed in VALIDATION_SEEDS}
    pinned = {row["id"]: row["geometry_sha256"] for row in dataset_manifest["pinned_snapshots"]}
    identities = {identifier: geometry_hash(geometry) for identifier, geometry in controls.items()}
    if set(controls) != set(dataset_manifest["checks"]) or any(
        pinned.get(identifier) != digest for identifier, digest in identities.items()
    ):
        raise ValueError("source dataset uses different precision-control geometries")
    existing = {}
    for identifier in controls:
        comparison = labels[identifier]["validation"]
        if "failure" in comparison or comparison["settings"] != asdict(SETTINGS["high"]):
            raise ValueError(f"missing completed 60/480 Ry 10-grid comparison for {identifier}")
        existing[identifier] = {"high": comparison}
    settings = SWEEP
    previous_hash = None
    new_reference = None
    comparison = "change one axis from 60/480 Ry, 10^3 k-points, 1e-10 Ry"
    if finer_than is not None:
        previous_manifest = json.loads((finer_than / "manifest.json").read_text(encoding="utf-8"))
        if (previous_manifest["controls"] != identities
                or previous_manifest["pw_x_sha256"] != sha256(binary)
                or previous_manifest["dataset_manifest_sha256"] != sha256(manifest_file)):
            raise ValueError("finer k-grid pass has different input provenance")
        previous_results = finer_than / "results.json"
        previous_hash = sha256(previous_results)
        previous = json.loads(previous_results.read_text(encoding="utf-8"))
        if previous_manifest["settings"] == {name: asdict(s) for name, s in SWEEP.items()}:
            old_grid, field, expected = "mesh_12", "mesh_12", SWEEP["mesh_12"]
            settings, new_reference = MESH_REFINEMENT, "mesh_16"
            comparison = "10^3, 12^3 and 14^3 compared to 16^3 k-points"
        elif previous_manifest["settings"] == {name: asdict(s) for name, s in MESH_REFINEMENT.items()}:
            old_grid, field, expected = "mesh_16", "high", MESH_REFINEMENT["mesh_16"]
            settings, new_reference = MESH_CHECK, "mesh_18"
            comparison = "10^3 and 16^3 compared to 18^3 k-points"
        else:
            raise ValueError("no registered follow-up for this mesh series")
        for identifier, rows in existing.items():
            preceding = previous[identifier][field]
            if "failure" in preceding or preceding["settings"] != asdict(expected):
                raise ValueError(f"{old_grid} comparison is missing or invalid for {identifier}")
            rows["mesh_10"] = rows.pop("high")
            rows[old_grid] = preceding
    output.mkdir()
    write_json(output, "manifest.json", {
        "dataset_manifest_sha256": sha256(manifest_file), "labels_sha256": sha256(labels_file),
        "pw_x_sha256": sha256(binary), "pseudo_sha256": sha256(pseudo),
        "controls": identities,
        "previous_results_sha256": previous_hash,
        "baseline": asdict(settings[new_reference] if new_reference else SETTINGS["high"]),
        "settings": {name: asdict(s) for name, s in settings.items()},
        "comparison": comparison,
    })

    def calculate(job):
        identifier, name, settings = job
        row = run_case(binary, pseudo, output, identifier, name, settings, 2400,
                       structure=controls[identifier])
        print(f"{identifier}/{name}: {'failed' if 'failure' in row[2] else 'finished'}", flush=True)
        return row

    jobs = [(identifier, name, config) for identifier in controls for name, config in settings.items()]
    with ThreadPoolExecutor(max_workers=workers) as pool:
        for identifier, name, result in pool.map(calculate, jobs):
            existing[identifier][name] = result
    if new_reference:
        for rows in existing.values():
            rows["high"] = rows.pop(new_reference)
    write_json(output, "results.json", existing)
    write_json(output, "sensitivity.json", convergence(existing))
    return int(any("failure" in row for group in existing.values() for row in group.values()))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("dataset", "pw_x", "pseudopotential", "output"):
        parser.add_argument(name, type=Path)
    parser.add_argument("--workers", type=int, default=2)
    parser.add_argument("--finer-than", type=Path)
    args = parser.parse_args()
    return run(args.dataset.resolve(strict=True), args.pw_x.resolve(strict=True),
               args.pseudopotential.resolve(strict=True), args.output.resolve(), args.workers,
               args.finer_than.resolve(strict=True) if args.finer_than else None)


if __name__ == "__main__":
    raise SystemExit(main())
