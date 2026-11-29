"""Independent OpenMM evaluator for MODENA's shifted-force SPC/E Hamiltonian."""

import argparse
import json
import math
from pathlib import Path


def build_reference(cell_angstrom, n_waters, cutoff_angstrom, kappa_inv_angstrom, mesh):
    """Build the rigid system in O, H, H order with explicit PME parameters."""
    import openmm as mm

    if not math.isfinite(cutoff_angstrom) or cutoff_angstrom <= 0:
        raise ValueError("cutoff must be finite and positive")
    if len(cell_angstrom) != 3 or any(
        not math.isfinite(edge) or edge <= 2 * cutoff_angstrom for edge in cell_angstrom
    ):
        raise ValueError("each orthorhombic box edge must exceed twice the cutoff")
    if type(n_waters) is not int or n_waters < 1:
        raise ValueError("expected at least one water")
    if (not math.isfinite(kappa_inv_angstrom) or kappa_inv_angstrom <= 0
            or len(mesh) != 3 or any(type(size) is not int or size < 6 for size in mesh)):
        raise ValueError("PME requires a positive kappa and three integer mesh sizes of at least six")

    cell = [0.1 * edge for edge in cell_angstrom]
    cutoff = 0.1 * cutoff_angstrom
    sigma = 0.3166
    epsilon = 0.1554 * 4.184
    power = (sigma / cutoff) ** 6
    cutoff_energy = 4 * epsilon * (power * power - power)
    cutoff_force = 24 * epsilon * (2 * power * power - power) / cutoff

    system = mm.System()
    system.setDefaultPeriodicBoxVectors(
        mm.Vec3(cell[0], 0, 0), mm.Vec3(0, cell[1], 0), mm.Vec3(0, 0, cell[2]),
    )
    coulomb = mm.NonbondedForce()
    coulomb.setForceGroup(0)
    coulomb.setNonbondedMethod(mm.NonbondedForce.PME)
    coulomb.setCutoffDistance(cutoff)
    coulomb.setPMEParameters(10 * kappa_inv_angstrom, *mesh)
    coulomb.setExceptionsUsePeriodicBoundaryConditions(True)
    coulomb.setUseDispersionCorrection(False)
    lj = mm.CustomNonbondedForce(
        "oxygen1*oxygen2*(4*epsilon*(s6*s6-s6)-uc+(r-rc)*fc); s6=(sigma/r)^6"
    )
    lj.setForceGroup(1)
    lj.setNonbondedMethod(mm.CustomNonbondedForce.CutoffPeriodic)
    lj.setCutoffDistance(cutoff)
    lj.addPerParticleParameter("oxygen")
    for name, value in (
        ("epsilon", epsilon), ("sigma", sigma), ("uc", cutoff_energy),
        ("rc", cutoff), ("fc", cutoff_force),
    ):
        lj.addGlobalParameter(name, value)

    oh = 0.1
    hh = 2 * oh * math.sin(math.radians(109.47) / 2)
    for water in range(n_waters):
        for mass, charge, oxygen in ((15.9994, -0.8476, 1), (1.008, 0.4238, 0), (1.008, 0.4238, 0)):
            system.addParticle(mass)
            coulomb.addParticle(charge, sigma, 0.0)
            lj.addParticle([oxygen])
        o = 3 * water
        for i, j, distance in ((o, o + 1, oh), (o, o + 2, oh), (o + 1, o + 2, hh)):
            system.addConstraint(i, j, distance)
            coulomb.addException(i, j, 0.0, sigma, 0.0)
            lj.addExclusion(i, j)
    system.addForce(coulomb)
    system.addForce(lj)
    return system


def reference_context(system, integrator, platform_name):
    import openmm as mm

    platform = mm.Platform.getPlatformByName(platform_name)
    properties = {"Threads": "1", "DeterministicForces": "true"} if platform_name == "CPU" else {}
    return mm.Context(system, integrator, platform, properties)


def evaluate_snapshot(cell_angstrom, positions_angstrom, cutoff_angstrom, kappa_inv_angstrom, mesh,
                      platform_name="Reference"):
    """Evaluate raw potential energy and forces in kcal/mol and kcal/mol/Å."""
    import openmm as mm
    from openmm import unit

    if len(positions_angstrom) % 3 or any(
        len(position) != 3 or any(not math.isfinite(value) for value in position)
        for position in positions_angstrom
    ):
        raise ValueError("positions must contain finite Cartesian triples in O, H, H order")
    system = build_reference(
        cell_angstrom, len(positions_angstrom) // 3, cutoff_angstrom, kappa_inv_angstrom, mesh,
    )
    integrator = mm.VerletIntegrator(0.001)
    context = reference_context(system, integrator, platform_name)
    context.setPositions(unit.Quantity(positions_angstrom, unit.angstrom))
    energy_unit = unit.kilocalorie_per_mole
    force_unit = energy_unit / unit.angstrom
    terms = {}
    for name, group in (("coulomb", 0), ("lj", 1)):
        state = context.getState(getEnergy=True, getForces=True, groups={group})
        terms[name] = {
            "energy_kcal_mol": state.getPotentialEnergy().value_in_unit(energy_unit),
            "forces_kcal_mol_angstrom": [
                list(force) for force in state.getForces().value_in_unit(force_unit)
            ],
        }
    return {
        "openmm_version": mm.Platform.getOpenMMVersion(),
        "platform": context.getPlatform().getName(),
        "cell_angstrom": cell_angstrom,
        "cutoff_angstrom": cutoff_angstrom,
        "kappa_inv_angstrom": kappa_inv_angstrom,
        "mesh": mesh,
        "terms": terms,
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("snapshot", type=Path, help="JSON arguments to evaluate_snapshot")
    args = parser.parse_args()
    snapshot = json.loads(args.snapshot.read_text(encoding="utf-8"))
    print(json.dumps(evaluate_snapshot(**snapshot), allow_nan=False))


if __name__ == "__main__":
    main()
