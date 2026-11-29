import math
import sys
import unittest
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from b08_openmm_water import build_reference
from b08_liquid_pilot import WATERS, maximum_bond_error

try:
    import openmm as mm
    from openmm import unit
except ModuleNotFoundError:
    mm = None


@unittest.skipIf(mm is None, "requires the optional B08 OpenMM reference environment")
class ReferenceHamiltonian(unittest.TestCase):
    def test_bond_check_rejects_nonfinite_hydrogen(self):
        positions = [[0.0, 0.0, 0.0] for _ in range(3 * WATERS)]
        positions[1][2] = math.nan
        with self.assertRaisesRegex(ValueError, "finite atom coordinates"):
            maximum_bond_error(positions, 12.0)

    def test_real_openmm_shifted_force_and_rigid_exclusions(self):
        angle = math.radians(109.47)
        separation = 4.0
        positions = [[x + dx, 2.0 + dy, 2.0] for x in (2.0, 2.0 + separation)
                     for dx, dy in ((0.0, 0.0), (1.0, 0.0), (math.cos(angle), math.sin(angle)))]
        cutoff = 5.5
        system = build_reference([14.0, 16.0, 18.0], 2, cutoff, 0.65, [32, 32, 32])
        integrator = mm.VerletIntegrator(0.001)
        context = mm.Context(system, integrator, mm.Platform.getPlatformByName("Reference"))
        context.setPositions(unit.Quantity(positions, unit.angstrom))
        state = context.getState(getEnergy=True, getForces=True, groups={1})
        energy_unit = unit.kilocalorie_per_mole
        quantities = state.getForces().value_in_unit(energy_unit / unit.angstrom)

        def raw(radius):
            power = (3.166 / radius) ** 6
            return 4.0 * 0.1554 * (power * power - power), 24.0 * 0.1554 * (2.0 * power * power - power) / radius

        e, f = raw(separation)
        e_cutoff, f_cutoff = raw(cutoff)
        self.assertAlmostEqual(state.getPotentialEnergy().value_in_unit(energy_unit),
                               e - e_cutoff + (separation - cutoff) * f_cutoff, places=12)
        self.assertAlmostEqual(quantities[0][0], -(f - f_cutoff), places=12)
        self.assertAlmostEqual(quantities[3][0], f - f_cutoff, places=12)
        for atom in (1, 2, 4, 5):
            self.assertEqual(tuple(quantities[atom]), (0.0, 0.0, 0.0))
        self.assertEqual(system.getNumConstraints(), 6)
        self.assertEqual(system.getForce(0).getNumExceptions(), 6)
        self.assertEqual(system.getForce(1).getNumExclusions(), 6)
