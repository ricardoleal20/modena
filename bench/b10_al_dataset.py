"""Label the fixed FCC aluminium train, calibration, test and shift cases."""

import argparse
from concurrent.futures import ThreadPoolExecutor
from dataclasses import asdict, dataclass
import hashlib
import json
from pathlib import Path
import random
from shutil import copy2

from b10_qe_derivatives import CANDIDATE
from b10_qe_reference import (
    AL_PSEUDO_SHA256, ATOMS, SETTINGS, Settings, convergence, input_deck, read_result,
    run_case, sha256,
)


VALIDATION_SEEDS = {308, 401, 404}
REFINED_LABEL = Settings(60, 480, 16, 1e-10)
REFINED_VALIDATION = Settings(60, 480, 18, 1e-10)


@dataclass(frozen=True)
class Case:
    split: str
    family: str
    seed: int
    xx: float
    yy: float
    zz: float
    xy: float
    amplitude: float

    @property
    def identifier(self):
        return f"{self.family}-{self.seed}"

    def geometry(self):
        dx, dy, dz = 1 + self.xx, 1 + self.yy, 1 + self.zz
        cell = ((4.05 * dx, 4.05 * self.xy, 0.0), (0.0, 4.05 * dy, 0.0), (0.0, 0.0, 4.05 * dz))
        rng = random.Random(self.seed)
        noise = [[rng.uniform(-self.amplitude, self.amplitude) for _ in range(3)] for _ in ATOMS]
        center = [sum(row[axis] for row in noise) / len(noise) for axis in range(3)]
        positions = tuple(
            (x * dx + jitter[0] - center[0],
             y * dy + x * self.xy + jitter[1] - center[1],
             z * dz + jitter[2] - center[2])
            for (x, y, z), jitter in zip(ATOMS, noise, strict=True)
        )
        return cell, positions


def cases():
    for i in range(8):
        magnitude = (i - 3.5) * 0.005
        yield Case("train", "hydrostatic" if i < 4 else "shear", 101 + i,
                   magnitude, magnitude, magnitude, (0.0 if i < 4 else magnitude), 0.045)
        yield Case("calibration", "orthorhombic", 201 + i,
                   magnitude, -magnitude, 0.002, 0.0, 0.055)
        yield Case("test", "mixed", 301 + i,
                   -magnitude, 0.003, magnitude, -0.011 + 0.003 * i, 0.05)
    yield Case("out_of_domain", "compression", 401, -0.06, -0.06, -0.06, 0.0, 0.11)
    yield Case("out_of_domain", "tension", 402, 0.055, 0.055, 0.055, 0.0, 0.10)
    yield Case("out_of_domain", "large_shear", 403, 0.0, 0.0, 0.0, 0.07, 0.11)
    yield Case("out_of_domain", "large_distortion", 404, -0.04, 0.03, -0.005, -0.06, 0.18)


def geometry_hash(geometry):
    payload = json.dumps(geometry, separators=(",", ":"), allow_nan=False).encode("utf-8")
    return hashlib.sha256(payload).hexdigest()


def load_controls(sources, geometries, binary_hash, pseudo):
    label_source, validation_source = sources
    identities = {identifier: geometry_hash(geometry) for identifier, geometry in geometries.items()}
    proof_files = [source / "manifest.json" for source in sources]
    manifests = [json.loads(path.read_text(encoding="utf-8")) for path in proof_files]
    for path, manifest in zip(proof_files, manifests, strict=True):
        if (manifest["pw_x_sha256"] != binary_hash or manifest["pseudo_sha256"] != AL_PSEUDO_SHA256
                or manifest["controls"] != identities):
            raise ValueError(f"precision campaign inputs differ at {path}")
    results_files = [source / "results.json" for source in sources]
    first, second = manifests
    if (any(first[key] != second[key] for key in ("dataset_manifest_sha256", "labels_sha256"))
            or second["previous_results_sha256"] != sha256(results_files[0])):
        raise ValueError("refined validation does not identify the supplied label sweep")
    label_results, validation_results = [json.loads(path.read_text(encoding="utf-8"))
                                         for path in results_files]
    validated = {}
    for identifier, geometry in geometries.items():
        entries = (
            ("label", label_results[identifier]["high"], label_source, REFINED_LABEL, "mesh_16"),
            ("validation", validation_results[identifier]["high"], validation_source,
             REFINED_VALIDATION, "mesh_18"),
        )
        for role, row, source, expected, grid in entries:
            artifact = source / identifier / grid
            deck, stdout = artifact / "input.in", artifact / "output.log"
            xml = artifact / "scratch" / "al.save" / "data-file-schema.xml"
            expected_deck = input_deck(identifier, expected, pseudo.name, structure=geometry)
            if ("failure" in row or row["settings"] != asdict(expected)
                    or deck.read_text(encoding="utf-8") != expected_deck
                    or sha256(deck) != row["input_sha256"] or sha256(xml) != row["xml_sha256"]
                    or sha256(stdout) != row["stdout_sha256"]
                    or "JOB DONE." not in stdout.read_text(encoding="utf-8")
                    or any(row[key] != value for key, value in
                           read_result(xml, expected, pseudo.name, geometry).items())):
                raise ValueError(f"incompatible archived precision control at {artifact}")
            validated[identifier, role] = (row, artifact)
    report = convergence({identifier: {"high": validated[identifier, "validation"][0],
                                       "label": validated[identifier, "label"][0]}
                          for identifier in geometries})
    if any(rows["label"]["outcome"] != "passed" for rows in report["comparisons"].values()):
        raise ValueError("refined precision controls did not pass all convergence limits")
    provenance = {role: {"manifest_sha256": sha256(manifest), "results_sha256": sha256(result)}
                  for role, manifest, result in zip(("label", "validation"), proof_files, results_files,
                                                    strict=True)}
    return validated, provenance


def copy_control(source, output, pseudo, row):
    schema = Path("scratch/al.save/data-file-schema.xml")
    (output / schema.parent).mkdir(parents=True)
    for relative_file in (Path("input.in"), Path("output.log"), Path("stderr.log"), schema):
        copy2(source / relative_file, output / relative_file)
    (output / pseudo.name).symlink_to(pseudo)
    (output / "result.json").write_text(json.dumps(row, indent=2, allow_nan=False), encoding="utf-8")


def launch(binary, pseudo, directory, precision_controls=None, workers=2):
    queue = list(cases())
    geometries = {case.identifier: case.geometry() for case in queue}
    checks = [case.identifier for case in queue if case.seed in VALIDATION_SEEDS]
    binary_hash = sha256(binary)
    cached, precision_provenance = {}, None
    main, validation = CANDIDATE, SETTINGS["high"]
    if precision_controls:
        cached, precision_provenance = load_controls(
            precision_controls, {identifier: geometries[identifier] for identifier in checks},
            binary_hash, pseudo,
        )
        main, validation = REFINED_LABEL, REFINED_VALIDATION
    jobs = [(case, "label", main) for case in queue]
    jobs.extend((case, "validation", validation) for case in queue if case.identifier in checks)
    manifest = {
        "pw_x_sha256": binary_hash, "pseudopotential_sha256": AL_PSEUDO_SHA256,
        "main_settings": asdict(main), "validation_settings": asdict(validation),
        "snapshot_count": len(queue), "checks": checks,
        "pinned_snapshots": [
            {
                **asdict(case), "id": case.identifier, "cell_angstrom": geometries[case.identifier][0],
                "positions_angstrom": geometries[case.identifier][1],
                "geometry_sha256": geometry_hash(geometries[case.identifier]),
            }
            for case in queue
        ],
    }
    if precision_provenance is not None:
        manifest["precision_control_sources"] = precision_provenance
    directory.mkdir()
    (directory / "manifest.json").write_text(json.dumps(manifest, indent=2, allow_nan=False))

    def label(job):
        case, role, settings = job
        _, _, result = run_case(binary, pseudo, directory, case.identifier, role, settings, 2400,
                                structure=geometries[case.identifier])
        print(f"{case.identifier}/{role}: {'failed' if 'failure' in result else 'finished'}", flush=True)
        return case.identifier, role, result

    records = {case.identifier: {} for case in queue}
    for (identifier, role), (row, artifact) in cached.items():
        relative = Path(identifier) / role
        result = {**row, "data_directory": str(relative)}
        copy_control(artifact, directory / relative, pseudo, result)
        records[identifier][role] = result
    pending = [job for job in jobs if (job[0].identifier, job[1]) not in cached]
    with ThreadPoolExecutor(max_workers=workers) as worker:
        for id_, role, result in worker.map(label, pending):
            records[id_][role] = result
    (directory / "labels.json").write_text(json.dumps(records, indent=2, allow_nan=False))
    validation = convergence({
        id_: {"high": rows["validation"], "label": rows["label"]}
        for id_, rows in records.items() if "validation" in rows
    })
    (directory / "convergence.json").write_text(json.dumps(validation, indent=2, allow_nan=False))
    return int(any("failure" in label for results in records.values() for label in results.values()))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("pw_x", "pseudopotential", "output_directory"):
        parser.add_argument(name, type=Path)
    parser.add_argument("--precision-controls", metavar=("LABEL_SWEEP", "VALIDATION_SWEEP"),
                        type=Path, nargs=2)
    parser.add_argument("--workers", type=int, default=2)
    args = parser.parse_args()
    if args.workers < 1:
        parser.error("--workers must be positive")
    binary = args.pw_x.resolve(strict=True)
    pseudo = args.pseudopotential.resolve(strict=True)
    if sha256(pseudo) != AL_PSEUDO_SHA256:
        raise ValueError("pseudopotential does not match the frozen SSSP aluminium file")
    return launch(binary, pseudo, args.output_directory.resolve(), args.precision_controls, args.workers)


if __name__ == "__main__":
    raise SystemExit(main())
