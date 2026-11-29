"""Fixed short direct-Ewald/OpenMM pilot for the B08 liquid workflow."""

import argparse
from dataclasses import dataclass
import json
import math
import os
from pathlib import Path
import subprocess
import time

from b08_openmm_water import build_reference, reference_context

WATERS = 64
TEMPERATURE = 298.15
FRICTION_PER_PS = 5.0
CUTOFF = 5.5
KAPPA = 0.65
MASS_DENSITY_NUMERATOR = WATERS * (15.9994 + 2 * 1.008) * 1.66053906660


@dataclass(frozen=True)
class Protocol:
    dt_ps: float = 0.0005
    seed: int = 601
    steps: int = 200
    move_every: int = 20
    sample_every: int = 20
    kspace_cutoff: float = 7.0
    native_timeout_seconds: int = 1800
    openmm_platform: str = "Reference"


def maximum_bond_error(positions, edge_angstrom):
    import numpy as np

    water = np.asarray(positions).reshape(WATERS, 3, 3)
    if not math.isfinite(edge_angstrom) or edge_angstrom <= 0.0 or not np.all(np.isfinite(water)):
        raise ValueError("bond check requires finite atom coordinates and a positive finite box edge")
    delta = water[:, [1, 2, 2]] - water[:, [0, 0, 1]]
    delta -= edge_angstrom * np.rint(delta / edge_angstrom)
    expected = [1.0, 1.0, 2.0 * math.sin(math.radians(109.47) / 2.0)]
    return float(np.max(np.abs(np.linalg.norm(delta, axis=2) - expected)))


def run_native(cli, directory, cfg):
    deck = directory / "input.toml"
    deck.write_text(f'''units = "real"
[structure]
type = "water"
n_waters = {WATERS}
density = 0.997
[model]
type = "lennard_jones"
cutoff = {CUTOFF}
[[model.types]]
sigma = 3.166
epsilon = 0.1554
[[model.types]]
sigma = 3.166
epsilon = 0.0
[electrostatics]
method = "ewald"
kappa = {KAPPA}
real_cutoff = {CUTOFF}
kspace_cutoff = {cfg.kspace_cutoff}
[integrator]
type = "langevin_baoab"
dt = {cfg.dt_ps}
target_temperature = {TEMPERATURE}
gamma = {FRICTION_PER_PS}
seed = {cfg.seed + 1000}
[barostat]
type = "molecular_monte_carlo"
target_pressure = 1.0
target_temperature = {TEMPERATURE}
max_log_volume = 0.018
interval = {cfg.move_every}
seed = {cfg.seed + 2000}
[run]
steps = {cfg.steps}
seed = {cfg.seed}
initial_temperature = {TEMPERATURE}
log_every = {cfg.sample_every}
trajectory_every = {cfg.sample_every}
pressure_jsonl = "pressure.jsonl"
trajectory_file = "positions.xyz"
''', encoding="utf-8")
    started = time.perf_counter()
    with (directory / "native.log").open("xb") as log:
        subprocess.run(
            [str(cli), "run", "-i", str(deck)], check=True, timeout=cfg.native_timeout_seconds,
            stdout=log, stderr=subprocess.STDOUT, env={**os.environ, "RAYON_NUM_THREADS": "1"},
        )
    elapsed = time.perf_counter() - started
    records = [
        json.loads(line)
        for line in (directory / "pressure.jsonl").read_text(encoding="utf-8").splitlines()
    ]
    volumes = {row["step"]: row["endpoint"]["volume"] for row in records}
    xyz = (directory / "positions.xyz").read_text(encoding="utf-8").splitlines()
    atoms = 3 * WATERS
    steps = list(range(0, cfg.steps + 1, cfg.sample_every))
    if list(volumes) != steps or len(xyz) != len(steps) * (atoms + 2):
        raise ValueError("missing or misaligned native samples")
    frames, max_error = [], 0.0
    for step, offset in zip(steps, range(0, len(xyz), atoms + 2), strict=True):
        if int(xyz[offset]) != atoms or xyz[offset + 1].split()[0] != f"step={step}":
            raise ValueError("misaligned native XYZ frame")
        frame = [[float(v) for v in line.split()[1:]] for line in xyz[offset + 2:offset + 2 + atoms]]
        frames.append(frame)
        max_error = max(max_error, maximum_bond_error(frame, math.cbrt(volumes[step])))
    return frames, volumes, elapsed, max_error


def run_openmm(positions, volume_angstrom, cfg):
    import numpy as np
    import openmm as mm
    from openmm import unit

    edge_angstrom = math.cbrt(volume_angstrom)
    system = build_reference([edge_angstrom] * 3, WATERS, CUTOFF, KAPPA, [80] * 3)
    integrator = mm.LangevinMiddleIntegrator(TEMPERATURE, FRICTION_PER_PS, cfg.dt_ps)
    integrator.setRandomNumberSeed(cfg.seed + 3000)
    integrator.setConstraintTolerance(1e-10)
    context = reference_context(system, integrator, cfg.openmm_platform)
    nm = 0.1 * np.asarray(positions).reshape(WATERS, 3, 3)
    edge = edge_angstrom * 0.1
    offsets = nm - nm[:, :1, :]
    offsets -= edge * np.rint(offsets / edge)
    whole = nm[:, :1, :] + offsets
    context.setPositions(whole.reshape(-1, 3))
    context.applyConstraints(1e-10)
    context.setVelocitiesToTemperature(TEMPERATURE, cfg.seed + 4000)
    context.applyVelocityConstraints(1e-10)
    rng = np.random.default_rng(cfg.seed + 5000)
    beta = 1.0 / (0.00831446261815324 * TEMPERATURE)
    # 1 atm in kJ/mol/nm^3 using the exact atmosphere and Avogadro constant.
    pressure = 101325 * 1e-27 * 6.02214076e23 / 1000
    energy = unit.kilojoule_per_mole
    original_volume = edge ** 3
    volumes = [volume_angstrom]
    oxygen_positions = [whole[:, 0, :].tolist()]
    max_error = maximum_bond_error(10 * whole, 10 * edge)
    for step in range(cfg.move_every, cfg.steps + 1, cfg.move_every):
        integrator.step(cfg.move_every)
        state = context.getState(getPositions=True, getEnergy=True)
        current = state.getPositions(asNumpy=True).value_in_unit(unit.nanometer).reshape(WATERS, 3, 3)
        volume = edge ** 3
        proposal = volume + rng.uniform(-0.018, 0.018) * original_volume
        trial_edge = math.cbrt(proposal)
        if trial_edge > 0.2 * CUTOFF:
            delta = current - current[:, :1, :]
            delta -= edge * np.rint(delta / edge)
            molecule = current[:, :1, :] + delta
            # An unweighted centroid also transforms each translation once.
            centroid = molecule.mean(axis=1, keepdims=True)
            trial = molecule + (trial_edge / edge - 1.0) * centroid
            context.setPeriodicBoxVectors(*np.diag([trial_edge] * 3))
            context.setPositions(trial.reshape(-1, 3))
            trial_energy = context.getState(getEnergy=True).getPotentialEnergy().value_in_unit(energy)
            delta_energy = trial_energy - state.getPotentialEnergy().value_in_unit(energy)
            ratio = -beta * (delta_energy + pressure * (proposal - volume))
            ratio += WATERS * math.log(proposal / volume)
            if math.log1p(-rng.random()) < ratio:
                edge, current = trial_edge, trial
            else:
                context.setPeriodicBoxVectors(*np.diag([edge] * 3))
                context.setPositions(current.reshape(-1, 3))
        if step % cfg.sample_every == 0:
            volumes.append((10 * edge) ** 3)
            oxygen_positions.append(current[:, 0, :].tolist())
            max_error = max(max_error, maximum_bond_error(10 * current, 10 * edge))
    return volumes, oxygen_positions, max_error


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("modena", type=Path)
    parser.add_argument("output_directory", type=Path)
    args = parser.parse_args()
    directory = args.output_directory.resolve()
    directory.mkdir()
    cfg = Protocol()
    frames, native, native_wall, native_bonds = run_native(args.modena.resolve(strict=True), directory, cfg)
    started = time.perf_counter()
    reference, oxygens, reference_bonds = run_openmm(frames[0], native[0], cfg)
    result = {
        "scope": "200 steps and one seed, workflow preflight",
        "native_wall_seconds": native_wall,
        "openmm_wall_seconds": time.perf_counter() - started,
        "native_volume_angstrom3_by_step": native,
        "openmm_volume_angstrom3": reference,
        "openmm_oxygen_positions_nm": oxygens,
        "native_density_g_cm3": [MASS_DENSITY_NUMERATOR / v for v in native.values()],
        "openmm_density_g_cm3": [MASS_DENSITY_NUMERATOR / v for v in reference],
        "maximum_bond_error_angstrom": {"modena": native_bonds, "openmm": reference_bonds},
    }
    (directory / "pilot.json").write_text(json.dumps(result, indent=2, allow_nan=False), encoding="utf-8")
    return int(max(native_bonds, reference_bonds) > 1e-6)


if __name__ == "__main__":
    raise SystemExit(main())
