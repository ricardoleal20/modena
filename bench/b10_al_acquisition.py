"""Exercise one uncertainty-triggered QE acquisition without using test labels for selection."""

import argparse
from dataclasses import asdict
import json
from pathlib import Path

import numpy as np

from b10_al_dataset import Case, geometry_hash
from b10_al_ensemble import SCALES, assess, calibrate, descriptors, fit, load_groups, predict, target
from b10_qe_derivatives import CANDIDATE
from b10_qe_reference import AL_PSEUDO_SHA256, SETTINGS, convergence, run_case, sha256

POOL = (
    Case("acquisition", "compression_shift", 511, -0.048, -0.048, -0.048, 0.0, 0.14),
    Case("acquisition", "volume_shift", 512, 0.065, 0.065, 0.065, 0.0, 0.12),
    Case("acquisition", "skew_shift", 513, 0.025, -0.03, 0.012, 0.075, 0.15),
    Case("acquisition", "atomic_shift", 514, -0.017, 0.018, -0.022, -0.043, 0.22),
)


def write_record(path, data):
    path.write_text(json.dumps(data, indent=2, allow_nan=False), encoding="utf-8")


def run(dataset, model_path, binary, pseudo, directory):
    original = json.loads(model_path.read_text(encoding="utf-8"))
    if (original["dataset_sha256"] != sha256(dataset / "manifest.json")
            or original["labels_sha256"] != sha256(dataset / "labels.json")):
        raise ValueError("baseline model and label identities differ")
    model = original["training_energy_offset_ev_per_atom"], np.asarray(original["members"])
    factor = original["calibration_multiplier"]
    candidates = []
    for case in POOL:
        geometry = case.geometry()
        features = descriptors(*geometry)
        _, width = predict(model, features)
        candidates.append((case, geometry, features, float(np.max(factor * width / SCALES))))
    chosen, geometry, features, score = max(candidates, key=lambda row: row[3])
    directory.mkdir()
    selection = {
        "baseline_model_sha256": sha256(model_path),
        "selection_rule": "largest calibrated width in units of the observable budget",
        "pause_threshold": 1.0,
        "candidates": [
            {
                "case": asdict(case), "id": case.identifier, "geometry_sha256": geometry_hash(geometry),
                "uncertainty_budget_ratio": score,
            }
            for case, geometry, _, score in candidates
        ],
        "paused": score > 1.0, "selected": chosen.identifier if score > 1.0 else None,
    }
    write_record(directory / "selection.json", selection)
    if score <= 1.0:
        return 0

    _, _, measured = run_case(binary, pseudo, directory, chosen.identifier, "label",
                              CANDIDATE, 1200, structure=geometry)
    _, _, high = run_case(binary, pseudo, directory, chosen.identifier, "validation",
                          SETTINGS["high"], 1200, structure=geometry)
    check = convergence({chosen.identifier: {"high": high, "label": measured}})
    write_record(directory / "label_check.json", check)
    if check["comparisons"][chosen.identifier]["label"]["outcome"] != "passed":
        write_record(directory / "retrain.json", {"status": "paused_for_dft_convergence"})
        return 1
    groups = load_groups(dataset)
    groups["train"].append({
        "id": chosen.identifier, "family": chosen.family, "target": target(measured),
        "features": features,
    })
    updated = fit(groups["train"])
    scale, calibration_scores = calibrate(updated, groups["calibration"])
    _, updated_width = predict(updated, features)
    updated_score = float(np.max(scale * updated_width / SCALES))
    write_record(directory / "retrain.json", {
        "status": "selected_snapshot_inside_budget" if updated_score <= 1 else "paused_for_uncertainty",
        "selected": chosen.identifier,
        "prior_uncertainty_budget_ratio": score, "new_uncertainty_budget_ratio": updated_score,
        "calibration_multiplier": scale, "calibration_scores": calibration_scores,
        "members": updated[1].tolist(), "training_energy_offset_ev_per_atom": updated[0],
        "evaluation": {name: assess(updated, scale, groups[name]) for name in ("test", "out_of_domain")},
    })
    return 0


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("dataset", "model", "pw_x", "pseudopotential", "output"):
        parser.add_argument(name, type=Path)
    args = parser.parse_args()
    pseudo = args.pseudopotential.resolve(strict=True)
    if sha256(pseudo) != AL_PSEUDO_SHA256:
        raise ValueError("pseudopotential does not match the frozen SSSP aluminium file")
    return run(args.dataset, args.model, args.pw_x.resolve(strict=True), pseudo, args.output.resolve())


if __name__ == "__main__":
    raise SystemExit(main())
