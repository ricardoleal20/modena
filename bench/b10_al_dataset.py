"""Label the fixed FCC aluminium train, calibration, test and shift cases."""

import argparse
from concurrent.futures import ThreadPoolExecutor
from dataclasses import asdict, dataclass
import hashlib
import json
from pathlib import Path
import random

from b10_qe_derivatives import CANDIDATE
from b10_qe_reference import AL_PSEUDO_SHA256, ATOMS, SETTINGS, convergence, run_case, sha256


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


def launch(binary, pseudo, directory):
    directory.mkdir()
    queue = list(cases())
    geometries = {case.identifier: case.geometry() for case in queue}
    jobs = [(case, "label", CANDIDATE) for case in queue]
    jobs.extend((case, "validation", SETTINGS["high"]) for case in queue if case.seed in {308, 401, 404})
    manifest = {
        "pw_x_sha256": sha256(binary), "pseudopotential_sha256": AL_PSEUDO_SHA256,
        "main_settings": asdict(CANDIDATE), "validation_settings": asdict(SETTINGS["high"]),
        "snapshot_count": len(queue), "checks": [case.identifier for case, role, _ in jobs if role == "validation"],
        "pinned_snapshots": [
            {
                **asdict(case), "id": case.identifier, "cell_angstrom": geometries[case.identifier][0],
                "positions_angstrom": geometries[case.identifier][1],
                "geometry_sha256": geometry_hash(geometries[case.identifier]),
            }
            for case in queue
        ],
    }
    (directory / "manifest.json").write_text(json.dumps(manifest, indent=2, allow_nan=False))

    def label(job):
        case, role, settings = job
        _, _, result = run_case(binary, pseudo, directory, case.identifier, role, settings, 1200,
                                structure=geometries[case.identifier])
        print(f"{case.identifier}/{role}: {'failed' if 'failure' in result else 'finished'}", flush=True)
        return case.identifier, role, result

    records = {case.identifier: {} for case in queue}
    with ThreadPoolExecutor(max_workers=2) as worker:
        for id_, role, result in worker.map(label, jobs):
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
    args = parser.parse_args()
    binary = args.pw_x.resolve(strict=True)
    pseudo = args.pseudopotential.resolve(strict=True)
    if sha256(pseudo) != AL_PSEUDO_SHA256:
        raise ValueError("pseudopotential does not match the frozen SSSP aluminium file")
    return launch(binary, pseudo, args.output_directory.resolve())


if __name__ == "__main__":
    raise SystemExit(main())
