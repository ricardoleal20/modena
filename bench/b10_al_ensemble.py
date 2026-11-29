"""Fit and calibrate a conservative FCC aluminium baseline from frozen QE labels."""

import argparse
from itertools import product
import json
import math
from pathlib import Path

import numpy as np

from b10_al_dataset import geometry_hash
from b10_qe_reference import EV_PER_ANGSTROM3_TO_GPA, convergence, sha256

CUTOFF = 5.8
CENTERS = np.linspace(2.2, 5.6, 18)
WIDTH = 0.22
RIDGE = 1e-4
BOOTSTRAP_SEED = 913
MEMBERS = 16
NOMINAL_COVERAGE = 0.8
STRESS_COMPONENTS = ((0, 0), (1, 1), (2, 2), (0, 1), (1, 2), (0, 2))
SCALES = np.array([0.005, *([0.04] * 12), *([0.25] * 6)])


def descriptors(cell, positions):
    """Features for the per-atom free energy, 12 forces and six stresses."""
    cell = np.asarray(cell, dtype=np.float64)
    positions = np.asarray(positions, dtype=np.float64)
    if cell.shape != (3, 3) or positions.shape != (4, 3):
        raise ValueError("the B10 baseline requires a 3D cell and exactly four atoms")
    if not np.all(np.isfinite(positions)) or not np.all(np.isfinite(cell)):
        raise ValueError("nonfinite geometry")
    volume = np.linalg.det(cell)
    if not math.isfinite(volume) or volume <= 0:
        raise ValueError("cell must be right-handed and nondegenerate")
    inverse = np.linalg.inv(cell)
    fractions = (positions @ inverse) % 1.0
    extents = np.ceil(CUTOFF * np.linalg.norm(inverse, axis=0)) + 1
    if not np.all(np.isfinite(extents)) or np.any(extents > 4):
        raise ValueError("cell outside the periodic enumeration domain")
    images = np.array(list(product(*(range(-extent, extent + 1) for extent in extents.astype(int)))))
    delta = (
        fractions[None, None, :, :] - fractions[None, :, None, :] + images[:, None, None, :]
    ) @ cell
    radii = np.linalg.norm(delta, axis=3)
    mask = (radii > 1e-10) & (radii < CUTOFF)
    _, src, dst = np.nonzero(mask)
    d, r = delta[mask], radii[mask]
    width_distance = (r[:, None] - CENTERS) / WIDTH
    radial = np.exp(-0.5 * width_distance**2)
    angle = math.pi * r / CUTOFF
    taper = (1.0 + np.cos(angle)) / 2.0
    derivative = radial * (
        -width_distance * taper[:, None] / WIDTH
        - (0.5 * math.pi / CUTOFF) * np.sin(angle)[:, None]
    )
    force_per_pair = (0.5 * d / r[:, None])[:, :, None] * derivative[:, None, :]
    forces = np.zeros((4, 3, len(CENTERS)))
    np.add.at(forces, src, force_per_pair)
    np.add.at(forces, dst, -force_per_pair)
    stress = (
        np.einsum("mc,mp->cp", d[:, [x for x, _ in STRESS_COMPONENTS]] *
                  d[:, [y for _, y in STRESS_COMPONENTS]] / r[:, None], derivative)
        * (0.5 * EV_PER_ANGSTROM3_TO_GPA / volume)
    )
    energy = np.sum(radial * taper[:, None], axis=0) / 8
    output = np.zeros((19, len(CENTERS) + 1))
    output[0, 0] = 1.0
    output[0, 1:] = energy
    output[1:13, 1:] = forces.reshape(12, -1)
    output[13:, 1:] = stress
    return output


def target(record):
    return np.array([
        record["free_energy_ev"] / 4.0,
        *np.asarray(record["forces_ev_per_angstrom"]).reshape(-1),
        *[record["stress_gpa_tensile_positive"][i][j] for i, j in STRESS_COMPONENTS],
    ])


def fit(train):
    rng = np.random.default_rng(BOOTSTRAP_SEED)
    offset = float(np.mean([row["target"][0] for row in train]))
    coefficients = []
    for _ in range(MEMBERS):
        samples = rng.integers(0, len(train), len(train))
        design = np.concatenate([train[i]["features"] / SCALES[:, None] for i in samples])
        shifted = [train[i]["target"].copy() for i in samples]
        for row in shifted:
            row[0] -= offset
        responses = np.concatenate([row / SCALES for row in shifted])
        penalty = np.eye(design.shape[1]) * math.sqrt(RIDGE)
        penalty[0, 0] = 0.0
        coefficients.append(np.linalg.lstsq(
            np.vstack((design, penalty)), np.concatenate((responses, np.zeros(len(penalty)))),
            rcond=None,
        )[0])
    return offset, np.asarray(coefficients)


def predict(model, features):
    offset, coefficients = model
    members = coefficients @ features.T
    members[:, 0] += offset
    return members.mean(axis=0), np.maximum(members.std(axis=0, ddof=1), 0.02 * SCALES)


def calibrate(model, groups):
    scores = []
    for row in groups:
        mean, width = predict(model, row["features"])
        scores.append(float(np.max(np.abs(row["target"] - mean) / width)))
    rank = math.ceil((len(scores) + 1) * NOMINAL_COVERAGE)
    if rank > len(scores):
        raise ValueError("insufficient independent calibration structures for the registered coverage")
    return sorted(scores)[rank - 1], scores


def assess(model, multiplier, groups):
    details = []
    for row in groups:
        mean, width = predict(model, row["features"])
        errors = np.abs(mean - row["target"])
        details.append({
            "id": row["id"], "family": row["family"],
            "covered": bool(np.all(errors <= multiplier * width)),
            "uncertainty_budget_ratio": float(np.max(multiplier * width / SCALES)),
            "max_abs_energy_ev_per_atom": float(errors[0]),
            "max_abs_force_ev_per_angstrom": float(np.max(errors[1:13])),
            "max_abs_stress_gpa": float(np.max(errors[13:])),
        })
    return {
        "structure_count": len(details),
        "structure_coverage": sum(row["covered"] for row in details) / len(details),
        "per_structure": details,
    }


def load_groups(dataset):
    labels = json.loads((dataset / "labels.json").read_text(encoding="utf-8"))
    manifest = json.loads((dataset / "manifest.json").read_text(encoding="utf-8"))
    groups = {name: [] for name in ("train", "calibration", "test", "out_of_domain")}
    used = set()
    for row in manifest["pinned_snapshots"]:
        geom = (row["cell_angstrom"], row["positions_angstrom"])
        digest = geometry_hash(geom)
        if digest != row["geometry_sha256"] or digest in used:
            raise ValueError(f"geometry identity mismatch or duplicate: {row['id']}")
        used.add(digest)
        label = labels[row["id"]]["label"]
        if "failure" in label or label["settings"] != manifest["main_settings"]:
            raise ValueError(f"missing or inconsistent DFT label: {row['id']}")
        groups[row["split"]].append({
            "id": row["id"], "family": row["family"], "features": descriptors(*geom),
            "target": target(label),
        })
    if [len(rows) for rows in groups.values()] != [8, 8, 8, 4]:
        raise ValueError("dataset split sizes differ from the registered plan")
    if not all(np.all(np.isfinite(row["target"])) for rows in groups.values() for row in rows):
        raise ValueError("nonfinite DFT labels")
    return groups


def reference_passed(manifest, labels, validation):
    required = manifest["checks"]
    if not required or len(required) != len(set(required)):
        return False
    controls = {}
    for identifier in required:
        rows = labels.get(identifier, {})
        pair = {}
        for field, name, setting in (("label", "label", "main_settings"),
                                     ("validation", "high", "validation_settings")):
            row = rows.get(field, {})
            if "failure" in row or row.get("settings") != manifest[setting]:
                return False
            stress = np.asarray(row["stress_gpa_tensile_positive"])
            forces = np.asarray(row["forces_ev_per_angstrom"])
            if (stress.shape != (3, 3) or forces.shape != (4, 3)
                    or not np.all(np.isfinite(stress)) or not np.all(np.isfinite(forces))
                    or not math.isfinite(row["free_energy_ev"])):
                return False
            pair[name] = row
        controls[identifier] = pair
    computed = convergence(controls)
    return computed == validation and all(
        rows["label"]["outcome"] == "passed" for rows in computed["comparisons"].values()
    )


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("dataset", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    groups = load_groups(args.dataset)
    model = fit(groups["train"])
    multiplier, calibration_scores = calibrate(model, groups["calibration"])
    validation_file = args.dataset / "convergence.json"
    validation = json.loads(validation_file.read_text(encoding="utf-8"))
    labels_file = args.dataset / "labels.json"
    labels = json.loads(labels_file.read_text(encoding="utf-8"))
    manifest_file = args.dataset / "manifest.json"
    manifest = json.loads(manifest_file.read_text(encoding="utf-8"))
    args.output.mkdir()
    report = {
        "dataset_sha256": sha256(manifest_file),
        "labels_sha256": sha256(labels_file),
        "high_setting_validation_sha256": sha256(validation_file),
        "high_setting_validation": validation,
        "dft_reference_passed": reference_passed(manifest, labels, validation),
        "cutoff_angstrom": CUTOFF, "centers_angstrom": CENTERS.tolist(), "width_angstrom": WIDTH,
        "ridge": RIDGE, "bootstrap_seed": BOOTSTRAP_SEED, "members": model[1].tolist(),
        "observable_scales": SCALES.tolist(),
        "training_energy_offset_ev_per_atom": model[0],
        "nominal_structure_coverage": NOMINAL_COVERAGE,
        "calibration_multiplier": multiplier, "calibration_scores": calibration_scores,
        "result": {name: assess(model, multiplier, groups[name]) for name in ("calibration", "test", "out_of_domain")},
    }
    (args.output / "evaluation.json").write_text(json.dumps(report, indent=2, allow_nan=False))


if __name__ == "__main__":
    main()
